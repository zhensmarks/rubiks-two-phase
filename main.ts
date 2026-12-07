// A Rubik's Cube solver entry: a Kociemba two-phase search written from scratch on the kit's cubie model
// (cube.mjs, MIT, cubejs). Phase 1 drives the cube into the <U, D, R2, F2, L2, B2> subgroup with twist+slice and
// flip+slice pruning tables; every phase-1 leaf then runs a phase 2 bounded by corner-permutation+slice+parity and
// edge-permutation+slice+parity pruning. Phase-1 leaves are enumerated in increasing depth and each phase 2 is
// capped by the best total found so far, so the answer is the shortest solution within the node budget. The search
// counts nodes, never the clock, so two runs on one set answer the same bytes.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { BASIC, Cube, moveName } from './cube.mjs';

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';

// ---------------------------------------------------------------- coordinates
const N_TWIST = 2187; // corner orientation, 3^7
const N_FLIP = 2048; // edge orientation, 2^11
const N_SLICE = 495; // which four slots hold the FR, FL, BL, BR edges, C(12,4)
const N_CORN_PERM = 40320; // the 8 corners' permutation
const N_EDGE_PERM = 40320; // the 8 non-slice edges' permutation (phase 2 keeps the slice edges in the slice)

const Cnk = (n, k) => {
  if (n < k) return 0;
  if (k > n / 2) k = n - k;
  let s = 1;
  for (let i = n, j = 1; i !== n - k; i--, j++) {
    s *= i;
    s /= j;
  }
  return s;
};
const fact = [1, 1, 2, 6, 24, 120, 720, 5040, 40320];

const twistOf = (c) => {
  let v = 0;
  for (let i = 0; i < 7; i++) v = 3 * v + c.co[i];
  return v;
};
const twistSet = (c, v) => {
  let p = 0;
  for (let i = 6; i >= 0; i--) {
    const o = v % 3;
    v = (v / 3) | 0;
    c.co[i] = o;
    p += o;
  }
  c.co[7] = (3 - (p % 3)) % 3;
  return c;
};
const flipOf = (c) => {
  let v = 0;
  for (let i = 0; i < 11; i++) v = 2 * v + c.eo[i];
  return v;
};
const flipSet = (c, v) => {
  let p = 0;
  for (let i = 10; i >= 0; i--) {
    const o = v % 2;
    v = (v / 2) | 0;
    c.eo[i] = o;
    p += o;
  }
  c.eo[11] = (2 - (p % 2)) % 2;
  return c;
};

/**
 * The rank of the cubies start..end among maxAll+1 slots (cubejs's permutationIndex). `fromEnd` ranks a slot by the
 * number of free slots after it instead of before it, which is what the four slice edges need.
 */
const permOf = (a, start, end, maxAll, fromEnd = false) => {
  const n = end - start;
  const our = new Array(n + 1);
  let x = 0;
  let idx = 0;
  if (fromEnd) {
    for (let j = maxAll; j >= 0; j--) {
      if (a[j] >= start && a[j] <= end) {
        idx += Cnk(maxAll - j, x + 1);
        our[n - x] = a[j];
        x++;
      }
    }
  } else {
    for (let j = 0; j <= maxAll; j++) {
      if (a[j] >= start && a[j] <= end) {
        idx += Cnk(j, x + 1);
        our[x] = a[j];
        x++;
      }
    }
  }
  // the cubies start..end are the first n+1 values our holds, whatever a's other slots say
  for (let j = 0; j <= n; j++) if (our[j] === undefined || our[j] < start || our[j] > end) our[j] = start + j;
  let b = 0;
  for (let j = n; j >= 0; j--) {
    let k = 0;
    let guard = 0;
    while (our[j] !== start + j) {
      if (++guard > 8) break;
      const t = our[0];
      for (let i = 0; i < j; i++) our[i] = our[i + 1];
      our[j] = t;
      k++;
    }
    b = (j + 1) * b + k;
  }
  return idx * fact[n + 1] + b;
};
const permSet = (a, start, end, maxAll, index, fromEnd = false) => {
  const n = end - start;
  const maxB = fact[n + 1];
  const our = new Array(n + 1);
  for (let i = 0; i <= n; i++) our[i] = i + start;
  let b = index % maxB;
  let idx = (index / maxB) | 0;
  for (let j = 1; j <= n; j++) {
    let k = b % (j + 1);
    b = (b / (j + 1)) | 0;
    while (k > 0) {
      const t = our[j];
      for (let i = j; i > 0; i--) our[i] = our[i - 1];
      our[0] = t;
      k--;
    }
  }
  for (let j = 0; j <= maxAll; j++) a[j] = -1;
  let x = n;
  if (fromEnd) {
    for (let j = 0; j <= maxAll; j++) {
      const c = Cnk(maxAll - j, x + 1);
      if (idx - c >= 0) {
        a[j] = our[n - x];
        idx -= c;
        x--;
      }
    }
  } else {
    for (let j = maxAll; j >= 0; j--) {
      const c = Cnk(j, x + 1);
      if (idx - c >= 0) {
        a[j] = our[x];
        idx -= c;
        x--;
      }
    }
  }
  // whatever the index did not place gets the cubies left over, in order, so the model stays a valid permutation
  const used = new Set();
  for (let j = 0; j <= maxAll; j++) if (a[j] !== -1) used.add(a[j]);
  let nextFree = 0;
  for (let j = 0; j <= maxAll; j++) {
    if (a[j] !== -1) continue;
    while (used.has(nextFree)) nextFree++;
    a[j] = nextFree;
    used.add(nextFree);
  }
  return a;
};
const frtbOf = (c) => permOf(c.ep, 8, 11, 11, true); // the slice edges' slots and order, 0..11879
const cornerPermOf = (c) => permOf(c.cp, 0, 7, 7);
const edgePermOf = (c) => {
  // the 8 non-slice edges' permutation among their slots; a slice edge sitting in one of them (only outside phase 2)
  // takes the lowest slot, so the rank stays defined
  const fixed = c.ep.slice();
  for (let j = 0; j < 8; j++) if (fixed[j] >= 8) fixed[j] = j;
  return permOf(fixed, 0, 7, 7);
};
const edgeSet = (c, i) => {
  // a phase-2 state: the 8 non-slice edges in slots 0..7 and the slice edges in 8..11
  permSet(c.ep, 0, 7, 7, i);
  for (let j = 8; j < 12; j++) c.ep[j] = j;
  return c;
};
const parityOf = (c) => {
  let s = 0;
  for (let i = 7; i >= 1; i--) for (let j = i - 1; j >= 0; j--) if (c.cp[j] > c.cp[i]) s++;
  return s % 2;
};

// ---------------------------------------------------------------- move tables
const piece = new Cube();
const buildMove = (size, set, get) => {
  const t = new Uint16Array(size * 18);
  for (let i = 0; i < size; i++) {
    set(piece, i);
    for (let f = 0; f < 6; f++) {
      for (let p = 0; p < 3; p++) {
        piece.cornerMultiply(BASIC[f]).edgeMultiply(BASIC[f]);
        t[i * 18 + f * 3 + p] = get(piece);
      }
      // a fourth turn returns the shared piece to the state this face started from, for the next face
      piece.cornerMultiply(BASIC[f]).edgeMultiply(BASIC[f]);
    }
  }
  return t;
};

const M = {
  twist: buildMove(N_TWIST, twistSet, twistOf),
  flip: buildMove(N_FLIP, flipSet, flipOf),
  frtb: buildMove(11880, (c, i) => permSet(c.ep, 8, 11, 11, i, true), frtbOf),
  cperm: buildMove(N_CORN_PERM, (c, i) => permSet(c.cp, 0, 7, 7, i), cornerPermOf),
  eperm: buildMove(N_EDGE_PERM, edgeSet, edgePermOf),
};

// move numbers: face x 3 + power (0 quarter, 1 half, 2 counter-quarter); the phase-2 moves are U, U2, U',
// D, D2, D', R2, F2, L2, B2
const MOVES2 = [0, 1, 2, 4, 7, 9, 10, 11, 13, 16];
const isMove2 = new Uint8Array(18);
for (const m of MOVES2) isMove2[m] = 1;
const NEXT1 = [];
const NEXT2 = [];
for (let last = 0; last < 7; last++) {
  const a = [];
  const b = [];
  for (let m = 0; m < 18; m++) {
    const f = (m / 3) | 0;
    if (last !== 6 && (f === last || f === last - 3)) continue; // no turn of the same face twice, no A B A
    a.push(m);
    if (isMove2[m]) b.push(m);
  }
  NEXT1.push(Int8Array.from(a));
  NEXT2.push(Int8Array.from(b));
}
const PARITY_MOVE = [new Uint8Array(18), new Uint8Array(18)];
for (let m = 0; m < 18; m++) {
  const flips = m % 3 === 1 ? 0 : 1; // a half turn keeps the permutation's parity, a quarter turn flips it
  PARITY_MOVE[0][m] = flips;
  PARITY_MOVE[1][m] = 1 - flips;
}

// ---------------------------------------------------------------- pruning tables
const prune = (size, moves, next) => {
  const t = new Uint8Array(size).fill(255);
  const frontier = [0];
  t[0] = 0;
  let d = 0;
  while (frontier.length > 0) {
    const nextFrontier = [];
    for (let fi = 0; fi < frontier.length; fi++) {
      const i = frontier[fi];
      for (let k = 0; k < moves.length; k++) {
        const j = next(i, moves[k]);
        if (t[j] === 255) {
          t[j] = d + 1;
          nextFrontier.push(j);
        }
      }
    }
    frontier.length = 0;
    for (let k = 0; k < nextFrontier.length; k++) frontier.push(nextFrontier[k]);
    d++;
  }
  return t;
};
const allMoves = Int8Array.from(Array.from({ length: 18 }, (_, m) => m));
const P = {};
P.twistSlice = prune(N_SLICE * N_TWIST, allMoves, (i, m) => {
  const s = i % N_SLICE;
  const w = (i / N_SLICE) | 0;
  return M.twist[w * 18 + m] * N_SLICE + ((M.frtb[s * 24 * 18 + m] / 24) | 0);
});
P.flipSlice = prune(N_SLICE * N_FLIP, allMoves, (i, m) => {
  const s = i % N_SLICE;
  const f = (i / N_SLICE) | 0;
  return M.flip[f * 18 + m] * N_SLICE + ((M.frtb[s * 24 * 18 + m] / 24) | 0);
});
P.cpermSlice = prune(24 * N_CORN_PERM, MOVES2, (i, m) => {
  const s = i % 24;
  const c = (i / 24) | 0;
  return M.cperm[c * 18 + m] * 24 + (M.frtb[s * 18 + m] % 24);
});
P.epermSlice = prune(24 * N_EDGE_PERM, MOVES2, (i, m) => {
  const s = i % 24;
  const e = (i / 24) | 0;
  return M.eperm[e * 18 + m] * 24 + (M.frtb[s * 18 + m] % 24);
});

// ---------------------------------------------------------------- the search
const path = new Int8Array(64);

/** Solves one cube within a node budget; the shortest solution found, or null. */
const solve = (cube, nodes) => {
  const f0 = flipOf(cube);
  const t0 = twistOf(cube);
  const b0 = frtbOf(cube);
  const s0 = (b0 / 24) | 0;
  const p0 = parityOf(cube);
  const c0 = cornerPermOf(cube);
  const e0 = edgePermOf(cube);
  let spent = 0;
  let best = null;
  let bestLen = 25;

  const h1 = (f, t, s) => Math.max(P.flipSlice[f * N_SLICE + s], P.twistSlice[t * N_SLICE + s]);
  const h2 = (e, c, b) => Math.max(P.epermSlice[24 * e + (b % 24)], P.cpermSlice[24 * c + (b % 24)]);

  const phase2 = (depth, togo, e, c, b, p, last) => {
    if (togo === 0) return e === 0 && c === 0 && b === 0 && p === 0;
    if (h2(e, c, b) > togo) return false;
    const nx = NEXT2[last];
    for (let k = 0; k < nx.length; k++) {
      const m = nx[k];
      path[depth] = m;
      if (phase2(depth + 1, togo - 1, M.eperm[e * 18 + m], M.cperm[c * 18 + m], M.frtb[b * 18 + m], PARITY_MOVE[p][m], (m / 3) | 0)) return true;
    }
    return false;
  };

  const startPhase2 = (d1) => {
    // the cube reached by the phase-1 path, so each phase-2 coordinate is read from a state that is really in G1
    const at = cube.clone().apply(Array.from(path.subarray(0, d1)));
    const c = cornerPermOf(at);
    const b = frtbOf(at);
    const p = parityOf(at);
    const e = edgePermOf(at);
    const last = d1 === 0 ? 6 : (path[d1 - 1] / 3) | 0;
    const b24 = b % 24;
    const lo = Math.max(P.epermSlice[24 * e + b24], P.cpermSlice[24 * c + b24]);
    // only totals shorter than the best so far can improve it
    for (let d2 = lo; d1 + d2 < bestLen; d2++) {
      if (phase2(d1, d2, e, c, b, p, last)) {
        best = Array.from(path.subarray(0, d1 + d2));
        bestLen = d1 + d2;
        return;
      }
    }
  };

  const phase1 = (depth, togo, f, t, s, last) => {
    spent++;
    if (togo === 0) {
      if (h1(f, t, s) === 0 && (depth === 0 || !isMove2[path[depth - 1]])) startPhase2(depth);
      return;
    }
    if (h1(f, t, s) > togo) return;
    if (depth + 1 >= bestLen) return;
    const nx = NEXT1[last];
    for (let k = 0; k < nx.length; k++) {
      const m = nx[k];
      path[depth] = m;
      phase1(depth + 1, togo - 1, M.flip[f * 18 + m], M.twist[t * 18 + m], (M.frtb[s * 24 * 18 + m] / 24) | 0, (m / 3) | 0);
    }
  };

  for (let d1 = 0; d1 < bestLen && spent <= nodes; d1++) {
    if (process.env.DBG) console.error('d1', d1, 'spent', spent);
    phase1(0, d1, f0, t0, s0, 6);
  }
  return best;
};

// ---------------------------------------------------------------- the set
const NODES = 14000000;
for (const id of readdirSync(I).sort()) {
  const cube = Cube.fromFacelets(readFileSync(join(I, id, 'cube.txt'), 'utf8').trim());
  if (cube === null) throw new Error(`${id}/cube.txt names no cube`);
  const moves = solve(cube, NODES);
  mkdirSync(join(O, id), { recursive: true });
  writeFileSync(join(O, id, 'solution.txt'), (moves ?? []).map(moveName).join(' ') + '\n');
}
