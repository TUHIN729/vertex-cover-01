# Minimum Vertex Cover — Fast Exact Solver

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/TUHIN729/vertex-cover-01/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/TUHIN729/vertex-cover-01/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of up to 64 small graphs
(1 ≤ N ≤ 40 vertices each), in pure Python 3 standard library — no
dependencies, no network, deterministic.

## Algorithm

Minimum vertex cover size equals N minus the maximum independent set
size, so each connected component is solved as a maximum independent set
problem:

- **Bitmask branch-and-bound (Tomita MCQ style, on the complement).**
  A greedy colouring of the complement graph partitions the candidate
  vertices into cliques of the original graph. An independent set can
  contain at most one vertex from each clique, so the number of colour
  classes is a strong upper bound that prunes the search. With vertices
  stored as bits of a Python integer, each colour class is extracted by
  repeatedly intersecting the available set with a neighbourhood mask —
  a handful of big-integer operations per vertex.
- **Greedy incumbents.** Two greedy independent sets (reverse colour
  order, and lowest-degree-first) seed the incumbent before branching,
  so many components are proved optimal by the root colouring bound
  alone, with no branching at all.
- **Bipartite shortcut.** Sparse components are tested for
  bipartiteness with bitmask frontier expansion; when bipartite,
  König's theorem reduces the cover to a maximum matching (Kuhn's
  augmenting-path algorithm), which is exact and essentially instant —
  this covers forests and sparse bipartite graphs.
- **Component splitting.** Disconnected graphs are split into connected
  graphs are split into connected components (isolated vertices need no cover) and solved independently.

Duplicate edges, in either order, are naturally absorbed by the bitmask
adjacency rows.

## Input / output

Grading contract: the program reads the only file `/input/<id>.in` and
writes `/output/<id>.out` (same stem), one integer per line — the exact
minimum vertex cover size of each graph, in input order.

Input format: the first line is `T`, the number of graphs. Each graph
starts with a line `N M`, followed by `M` lines `u v` giving undirected
edges over vertices `0..N-1` (edges may repeat; `M` may be 0).

When `/input` is absent, the program falls back to reading stdin and
writing stdout, which is handy for local checking:

```sh
python3 -P -s main.py < sample.in
```

Example input:

```text
3
5 5
0 1
1 2
2 3
3 4
4 0
4 6
0 1
0 2
0 3
1 2
1 3
2 3
4 3
0 1
1 2
2 3
```

Output:

```text
3
3
2
```

## Files

- `main.py` — the whole solver (entry point).
- `LICENSE` — MIT.
