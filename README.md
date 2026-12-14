# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Kikuk00/makefun-u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Kikuk00/makefun-u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of graphs with up to 40 vertices,
in pure Python 3.13 (standard library only). The answer per graph is
`N - alpha`, where `alpha` is the size of a maximum independent set.

Algorithm:

- Adjacency is stored as integer bitmasks, so duplicate and reversed
  edge lines collapse naturally; large batches are parsed through a
  table from edge-line bytes to endpoint bits.
- Each graph is split into connected components (bitmask BFS that also
  two-colours each component). Bipartite components are solved exactly
  by Koenig's theorem via a maximum matching (greedy matching plus
  augmenting paths), path/cycle components by a direct formula, and
  components with leaves are shrunk by a leaf reduction (some maximum
  independent set contains every leaf whose neighbour is not a leaf).
  A component with one dominant hub vertex is branched on that vertex.
- Other components are solved by a Tomita-style branch and bound for
  maximum independent set, i.e. maximum clique on the complement graph:
  a greedy partition of the remaining vertices into cliques of the
  original graph gives the colouring bound, and vertices are branched
  on in reverse colour order, all with bitmask operations. A greedy
  independent set (several degree orderings) seeds the lower bound, and
  sparse components with varied degrees are relabelled so the colouring
  prefers high-degree vertices of the complement.

Reads the single batch file from `MAKEFUN_INPUT_DIR` (fallback `/input`)
and writes the corresponding `.out` file to `MAKEFUN_OUTPUT_DIR`
(fallback `/output`), one integer per graph in input order.
