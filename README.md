[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/seviragrup45/minimum-vertex-cover-kernel/rank.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/seviragrup45/minimum-vertex-cover-kernel/reward.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover sizes for a batch of up to 64 undirected graphs
of up to 40 vertices each, in pure Python (standard library only, no
network). Entry for the make.fun bounty
<https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd>.

## Algorithm

Vertices are held as Python-int bitmasks. Isolated vertices never belong to
a cover, so they are dropped, and each connected component is solved on its
own:

- A bipartite component is answered directly by König's theorem: the
  minimum vertex cover equals a maximum matching, found with Kuhn's
  augmenting-path algorithm.
- Any other component is solved as a maximum independent set (the cover is
  the complement) with a bitmask branch-and-bound. Isolated vertices and
  leaves are taken immediately — a leaf belongs to some maximum independent
  set, and leaves with distinct neighbours are taken in one batch —
  otherwise the search branches on a vertex of maximum degree (exclude it
  first, then include it). A greedy minimum-degree independent set seeds the
  incumbent, and branches are pruned by the trivial remaining-vertices
  bound plus, when the branch is close to the incumbent, a greedy
  clique-cover bound: an independent set takes at most one vertex from each
  clique of the cover.

Duplicate and reversed edges collapse into the bitmasks, so they need no
special handling. The program is deterministic: two runs on the same input
write identical bytes.

## Run

Grading mode: if a `.in` file exists in `/input`, the batch is read from it
and the answers are written to `/output/<id>.out`, one integer per line.

```sh
python3 main.py
```

Sample mode: with no `/input` file, the batch is read from stdin and the
answers are written to stdout.

```sh
python3 main.py < sample.txt
```

Input format: line 1 is `T`, the number of graphs. Each graph starts with
`N M` (vertices `0..N-1`, `M` edge lines), followed by `M` lines `u v`.
For the sample (a 5-cycle, K4, and a 4-path) the output is:

```text
3
3
2
```

## License

MIT — see [LICENSE](LICENSE).
