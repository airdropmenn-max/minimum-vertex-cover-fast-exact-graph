# Minimum Vertex Cover: Fast Exact Graph Kernel

![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/airdropmenn-max/minimum-vertex-cover-fast-exact-graph/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/airdropmenn-max/minimum-vertex-cover-fast-exact-graph/reward.svg)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
(N ≤ 40), in pure Python 3.13 (standard library only, no network).
Entry for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd):
least CPU wins among entries that pass every hidden test.

## How it works

`main.py` reads one `<id>.in` batch from `MAKEFUN_INPUT_DIR` (fallback
`/input`) and writes one exact cover size per line to `<id>.out` in
`MAKEFUN_OUTPUT_DIR` (fallback `/output`). Adjacency is stored as Python
integer bitmasks; parsing is a single `map(int, data.split())` pass, and
duplicate edges collapse into the masks for free.

Per graph, connected components are extracted and two-coloured in one
bitmask BFS:

- **Bipartite components** (forests included) are solved exactly by
  Koenig's theorem: cover size = maximum matching size, computed with
  Hopcroft-Karp layering.
- **Sparse non-bipartite components** (average degree ≤ 4.2) use
  branch-and-reduce maximum independent set: degree ≤ 1 vertices are
  taken, degree-2 vertices are taken when their neighbours are adjacent
  and folded otherwise, branching on a maximum-degree vertex.
- **Denser components** use Tomita-style MCQ branch-and-bound on the
  complement graph: a greedy clique cover of the graph bounds the
  independent set still reachable, and vertices expand in reverse cover
  order so the bound prunes whole suffixes.

Cover size is `component size − alpha` for the independent-set solvers,
seeded with a dynamic lowest-degree greedy incumbent. Everything is
deterministic: two runs produce byte-identical output.

## Verification

- `grade-local --driver process` (kit CLI, Python 3.13): **3/3 examples
  passed, 100/100 points** (`ex1-brief`, `ex2-edges`, `p1-practice`).
- Practice case (38 random-regular N=40 graphs) wall time locally,
  interpreter start-up included: **min 52.7 ms, median 54.8 ms** over
  5 runs (cap 1900 ms).
- 3000 random small graphs (N ≤ 14, densities 0–1) checked against
  brute-force enumeration: all exact.
- Edge cases: empty graph (0), N=1 (0), clique K40 (39), star K1,39 (1),
  20 disjoint edges (20), two K20 components (38), and a K40 given as
  1560 duplicate edge lines (39); repeated runs byte-identical.
- Synthetic N=40 benchmarks (local, per graph): random regular degree
  3–13 ≈ 0.39–1.13 ms; G(40, p) for p = 0.08–0.9 ≈ 0.06–0.56 ms;
  bipartite 20+20, forests, planted independent sets, Paley(37),
  Kneser/Petersen/circulant graphs all ≤ 0.35 ms.
