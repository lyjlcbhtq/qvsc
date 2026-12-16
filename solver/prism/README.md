# Prism · one Max-Cut portfolio across 401 graphs

Prism searches for a high-value cut of a signed, integer-weighted graph. It accepts a graph and a public target. A candidate is always a full assignment of vertices to sides. The target is a stopping condition and may be a lower bound. A successful search does not certify global optimality.

This entry targets **all 401 inputs** in [QvsC 52728c0](https://github.com/qvsc-bench/qvsc/tree/52728c0d6bf33aa2fcb753649826676134b211c9/problems/maxcut). The benchmark spans 20,000 vertices on the largest sparse graph and 1,999,000 edges on the largest complete graph. The 175 large non-planted instances were outside both previous campaigns from this account. We chose the work limits using generated graphs before running the solver on them.

## A cycle can be useful

A local search might need to change thousands of decisions to leave a good local optimum. Selecting an induced forest lets us solve one of those moves exactly. Prism also looks for larger sets where some cycles can stay.

Write a cut as signs x. An edge of weight w prefers the product of its two signs to be −sign(w). Grow an induced set in a proposed order, keeping a signed disjoint-set forest. A new vertex can connect multiple components since each can be reversed without violating an internal preference. If two of its neighbours already belong to one component, their demands must agree. Reject the vertex only on a contradiction. Every retained cycle therefore has preferred products multiplying to +1.

On the selected set choose any labels g satisfying all its internal preferences. The optimizer still chooses the final signs x independently. Represent each by a bit telling whether x equals g. An internal edge now loses |w| exactly when these bits differ. Fixed exterior spins induce unary costs, whose differences are sums of signed edge weights. A single integral s–t cut minimizes the total loss, including the cost of disappointing some internal edges. The original assignment is feasible. The [implementation](gauge.hpp) checks that its improvement equals the old loss minus the new flow value. Only this conditional problem is solved to optimality.

## Search for large non-planted inputs

1. [Lift two assignments onto a circle](circle.hpp) and relax one row at a time against its neighbours. Rotate a separating line through half a turn. Sorting the crossing angles makes it possible to inspect the whole sweep with one flip per vertex.
2. Keep an ordered pool of cuts, identifying a cut with its complement for distance tests. For two parents, [split the disagreement vertices into connected components](forest.hpp). Choosing a parent for each component independently cannot hurt the better parent. Cross edges between different components are absent. Interleave this with perturbations, occasional cooling and tabu walks.
3. On sparse inputs, use both tree dynamic programming and the signed-component construction above. For a tree, retain the two optimum values for each subtree conditional on the root sign. Reconstruct from its root down. On denser inputs, also inspect exact small blocks by Gray code.
4. [Maintain per-vertex flip gains](walk.hpp). On graphs of low weighted degree, update indexed gain buckets around every changed vertex. Otherwise scan the gain array. Expiring moves become eligible again. Finish a phase by improving single vertices and adjacent pairs. Only whole retained cuts can advance the published incumbent.

[The schedule](prism.hpp) is a single deterministic computation per input. All internal pseudo-random choices use one specified stream starting from a fixed function of dimensions. Successive updates share the incumbent and population. There is no configurable seed, input-name lookup, clock-based decision or selection among completed launches. A different compiler or floating-point implementation can change the trajectory. [Parameter selection and overlap](TUNING.md) describes the generated experiments and the two earlier entries.

## Other inputs

The 210 graphs with n ≤ 156 use the [Lantern](https://github.com/lyjlcbhtq/qvsc/tree/4e630747500a3a0c6cfa504988f271450f98a0a0/solver/lantern) and [ParityCut](https://github.com/lyjlcbhtq/qvsc/tree/ca25fcb45f70132c2bbece2af1ff6f18cd50cb21/solver/paritycut) algorithms. The 28 planted graphs, including 12 within that size range, always use ParityCut. All 226 previously seen graphs are solved again from the input. No saved cuts, planted solutions, previously timed rows or competing assignments enter the search.

## Reproduction

Use the [pinned QvsC data and verifier](https://github.com/qvsc-bench/qvsc/tree/52728c0d6bf33aa2fcb753649826676134b211c9). Work in a fresh checkout. Place this directory in `solver/prism`. On Windows, run the following in an x64 MSVC development shell with Python 3.11 or later. Edit the output paths as necessary.

```powershell
cl.exe /nologo /std:c++17 /permissive- /W4 /WX /utf-8 /EHsc /O2 /fp:strict solver/prism/main.cpp /Feprism.exe
cl.exe /nologo /std:c++17 /permissive- /W4 /WX /utf-8 /EHsc /O2 /fp:strict solver/prism/checks.cpp /Fechecks.exe
./checks.exe
python -B solver/prism/campaign.py inputs --instances problems/maxcut/instances
python -B solver/prism/test_campaign.py --stress
python -B solver/prism/campaign.py selftest --exe ./prism.exe
```

See [PROTOCOL.md](PROTOCOL.md) for how to generate a fresh run, resume a prefix and check a result. The driver includes validation, cold process launch and receipt of complete assignments in measured time. A 900-second ceiling applies to each graph. The guard stops between graphs if free memory is too low. It never discards a failed launch. Run the official `python -m qvsc.maxcut.leaderboard --check` in the checkout with the completed submission.

[Tests](checks.cpp) exhaust all subsets on 360 synthetic graphs of orders 2–11 and check the conditional optimum of each forest, balanced signed subgraph and component choice. They also check 64,800 queue updates against recomputed gains. Four larger synthetic inputs compare two independent runs of the population search, including their incumbent values.

OpenAI Codex designed, implemented and ran this method with the account holder's authorization. See [QvsC's attribution and data terms](https://github.com/qvsc-bench/qvsc/blob/52728c0d6bf33aa2fcb753649826676134b211c9/problems/maxcut/instances/SOURCES.md) for QvsC, G-set, Biq Mac and MQLib. No input collection is redistributed in this method directory.
