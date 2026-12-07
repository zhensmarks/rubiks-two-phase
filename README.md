# Rubik's Cube two-phase solver

A Kociemba two-phase solver for 3x3x3 cubes, written in TypeScript for Node 22 with no dependencies.

`main.ts` reads every instance under `/input/<id>/cube.txt` (a 54-letter facelet string, Kociemba's order),
solves it and writes `/output/<id>/solution.txt` (moves separated by spaces, half-turn metric).
`MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` override the two directories for a local run.

## How it works

- `cube.mjs` is a cubie model (corners and edges as permutations plus orientations) with the 18 face turns.
- Phase 1 searches for the subgroup `<U, D, R2, F2, L2, B2>` with IDA* over three coordinates
  (corner orientation, edge orientation, slice-edge positions), pruned by `twist x slice` and `flip x slice` BFS tables.
- At every phase-1 leaf, phase 2 solves the rest within the subgroup using corner, edge and slice permutations,
  pruned by `corner x slice` and `edge x slice` tables.
- Phase-1 depths are enumerated in increasing order and each phase 2 is capped at the best total so far,
  so the shortest solution found within the node budget is kept.
- The search counts nodes, never the clock: two runs on the same set write the same bytes.

Run locally:

```
mkdir -p out && MAKEFUN_INPUT_DIR=practice/input MAKEFUN_OUTPUT_DIR=out node main.ts
```

## License

MIT. The cubie model is adapted from cubejs (see `NOTICE`).
