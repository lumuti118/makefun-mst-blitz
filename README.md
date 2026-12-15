# Minimum Spanning Tree Blitz — Fastest Solver

[![make.fun · u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)
[![rank](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/lumuti118/makefun-mst-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/leaderboard)
[![reward](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/lumuti118/makefun-mst-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)

Exact minimum-spanning-tree solver for the make.fun competition
`u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa`.
Among entries that pass every hidden test, the least CPU time wins,
so this entry is built around constant factors as much as asymptotics.

## Contract

- Entrypoint: `main.py` at the repository root, Python 3.13,
  standard library only, no network.
- Input: the single graph file in the input directory
  (`MAKEFUN_INPUT_DIR`, default `/input`), named `<id>.in`.
  First line `n m`, then `m` lines `u v w` with 0-based endpoints
  and `0 <= w < 2^62`. Limits: `1 <= n <= 50000`, `0 <= m <= 100000`.
  Loops and repeated edges may occur.
- Output: `<id>.out` in the output directory
  (`MAKEFUN_OUTPUT_DIR`, default `/output`) holding one line: the
  exact MST total weight (which can pass `2^63`), or `-1` when the
  graph is not connected. A single vertex answers `0`.

## How it is fast

- **Parsing.** Separators are translated to commas, turning the file
  into a JSON array literal that the C scanner behind `json.loads`
  parses with `parse_int=int` — exact arbitrary-precision weights,
  no float anywhere. Importing `_json` directly avoids paying the
  `json` package import cost on every timed run.
- **Packed Kruskal (default path).** Each edge becomes one int,
  `(w << 32) | (u << 16) | v`, built with C-level `map`/`operator`
  chains. Sorting packed ints orders by weight exactly and beats
  sorting `(w, u, v)` tuples. Union-find stores the negated
  component size at roots (one list for parent and size) with path
  halving, so long chains stay near-constant per find.
- **Dense graphs** (few vertices, very many edges) use matrix Prim:
  repeated edges keep their lightest copy, relaxation is a list
  comprehension per vertex taken, and the edge list is never sorted.
- **Tiny weight ranges** (short input lines, exact range at most 4)
  are bucketed by weight with comprehension passes instead of a sort.
- **Isolated-vertex early exit** for moderately dense inputs with
  heavy edges: a C-level set union can prove disconnectedness
  before any sorting happens.

Every shortcut is exact, is chosen from `n`, `m` and the input size
alone, and falls back to packed Kruskal when its precondition does
not hold.

## Verification

Checked against all public examples from the competition kit
(including the 17,600-vertex practice test), against an independent
heap-Prim oracle on hundreds of random small graphs (loops,
multi-edges, equal weights, zero and near-`2^62` weights,
disconnected graphs, single vertex), and against a plain
split-and-tuple-sort Kruskal baseline on synthetic replicas of the
published hidden-test shapes (dense, repeated weights, chain, star,
loops/repeated edges, zeros and giants, and both disconnected
shapes), where it runs about twice as fast in total CPU time.

## License

MIT — see `LICENSE`.
