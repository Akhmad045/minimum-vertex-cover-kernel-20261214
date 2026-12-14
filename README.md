# Minimum Vertex Cover: Fast Exact Graph Kernel

[![Bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![Rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Akhmad045/minimum-vertex-cover-kernel-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![Reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Akhmad045/minimum-vertex-cover-kernel-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the make.fun bounty [Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd):
the exact minimum vertex cover size of every graph in the batch, least CPU wins.

`main.py` (Python 3.13, standard library only) reads the batch from the only
file in `/input` and writes one answer per graph to `/output/<id>.out`.
The kernel works on bitmask adjacency with component decomposition and
degree-0/1 reductions. Sparse components use a decision branch-and-bound on a
maximum-degree vertex (take it, or take all its neighbours) pruned by a
maximal-matching lower bound; denser components flip to maximum independent
set via a Tomita-style colouring branch-and-bound on the complement graph,
where the independent set is the small side. Verified against the kit
examples and brute force on small graphs; the practice batch solves in
about 0.05 s locally.

Referral code: `4g7knchf`
