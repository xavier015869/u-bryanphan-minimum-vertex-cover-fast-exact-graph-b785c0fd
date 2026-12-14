# Minimum Vertex Cover: Fast Exact Graph Kernel

[![competition](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/xavier015869/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/xavier015869/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the make.fun bounty
[u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
(referral: https://make.fun/r/9d3wsaqp).

## Problem

The input batch `/input/<id>.in` starts with `T` (up to 64 graphs). Each
graph gives `N M` (N up to 40) followed by `M` undirected edges `u v`;
duplicate edges may appear. For every graph the program writes the exact
minimum vertex cover size, one integer per line, to `/output/<id>.out`.
Least CPU time wins among entries that are exact on every test.

## Algorithm

A minimum vertex cover has size `N - alpha`, where `alpha` is the size of
a maximum independent set, and an independent set of `G` is a clique of the
complement graph. The core solver is therefore a Tomita-style
maximum-clique branch and bound on the complement, with adjacency stored
as Python integer bitmasks and a greedy coloring of the candidate set
providing the pruning bound at every node. A greedy independent set seeds
the lower bound, and when the root coloring bound already matches it the
search is skipped entirely.

Around that core, cheap structure is exploited first:

- Sparse graphs go through exact reductions (isolated vertices are
  dropped; for a leaf, some minimum cover contains its neighbor, so the
  neighbor is taken and both are removed) and are split into connected
  components with bitmask frontier expansion.
- A clique component contributes `k - 1`; a bipartite component is
  finished with a maximum matching, which equals the minimum cover size
  by Koenig's theorem; only the remaining components reach the
  branch and bound, each on its own vertex mask.
- Graphs with a wide degree spread are relabelled by ascending degree
  before the search, which makes the greedy coloring of the complement
  much tighter on sparse, irregular instances.

Parsing is a single pass over the raw bytes (digit bytes translated to
their values, whitespace to a separator), and only the `os` module is
imported, so startup and I/O overhead stay minimal.
The program is deterministic: identical input bytes always produce
identical output bytes.

## Usage

```sh
python3 -P -s main.py   # reads /input/<id>.in, writes /output/<id>.out
```

Python 3.13, standard library only, no network.
