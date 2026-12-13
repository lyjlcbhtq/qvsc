# Integer Wishart Max-Cut exploration

This is an exploratory record dated 2026-12-13. OpenAI Codex wrote the JavaScript, ran the experiments in a remote V8 isolate and prepared these notes. The implementation combines standard lattice reduction, Gram–Schmidt orthogonalization and nearest-first enumeration with parity constraints derived below. No baseline solver implementation or reference cut was used to write it. No claim of priority for the underlying mathematical techniques is intended.

**One public input was tried once.** The other runs used our own synthetic matrices. Nothing in this directory is a reported benchmark run, an answer file, or a warm start. The public pilot was an observation before further development and must be disclosed if that instance is reported later. Its solution was discarded. Never feed any solution obtained here into a solver, hard-code it or use its signs to select a run, parameter, permutation or stopping rule. A separate benchmark run must start from the graph, use a frozen implementation, time it independently and verify its own cut.

## Public information and scope

The pinned QvsC revision is [8eaafb4](https://github.com/qvsc-bench/qvsc/tree/8eaafb4af72a60e68a2a69fce4b73af6a4227a1f). The [family specification](https://github.com/qvsc-bench/qvsc/blob/8eaafb4af72a60e68a2a69fce4b73af6a4227a1f/problems/maxcut/instances/SOURCES.md#L80-L116) explicitly gives the construction, the two ratios α = m/n and the existence of a hidden optimum. The published [input graph](https://github.com/qvsc-bench/qvsc/blob/8eaafb4af72a60e68a2a69fce4b73af6a4227a1f/problems/maxcut/instances/planted/planted-wishart-n100-a0.5.mc.gz) is credited to QvsC under CC BY 4.0 in its [public index row](https://github.com/qvsc-bench/qvsc/blob/8eaafb4af72a60e68a2a69fce4b73af6a4227a1f/problems/maxcut/instances/index.csv#L320). The index listed 1,226 as best verified and 1,266 as the construction target. Those public scalar records were known during problem selection.

The [submission instructions](https://github.com/qvsc-bench/qvsc/blob/8eaafb4af72a60e68a2a69fce4b73af6a4227a1f/CONTRIBUTING.md#L128-L150) and [evaluation protocol](https://github.com/qvsc-bench/qvsc/blob/8eaafb4af72a60e68a2a69fce4b73af6a4227a1f/METRICS.md#L186-L198) give no special ruling on using α as an input. The pilot used the public α = 0.5 to complete the diagonal. All later variants infer it from the numerical graph alone. Specialization to the documented Wishart family remains an assumption. The [tuning rule](https://github.com/qvsc-bench/qvsc/blob/8eaafb4af72a60e68a2a69fce4b73af6a4227a1f/BASELINES.md#L108-L136) calls for disjoint tuning instances and disclosure of every setting tried. This development used trials and should be described as tuned. The one public pilot had no sweep, rerun, failed precursor solve on that graph or answer-dependent parameter selection. Its outcome was known when further work began, so it should never be presented as a blind test.

No planted string, solution file, planted-solution digest, hidden seed, generator replay or comment-derived clue was used. The input came through a read-only GitHub connector in memory. The inflater skips optional gzip metadata and checks the CRC. The parser retains only numeric header and edge lines. No sign vector is serialized, logged or supplied by a replay harness. The optional graph adapter checks the Git blob ID of the compressed **graph** solely for input identity. There is no graph bundled here.

## Mathematical check

Write W for the symmetric edge matrix with zero diagonal, S for the sum of undirected edge weights and V for the n by m matrix of sign columns used in the construction. Then

```
G = W + m I = V V^T
cut(x) = (2 S + n m - x^T G x) / 4,   x in {-1, 1}^n
```

A sign vector in the kernel attains the bound by positive semidefiniteness. With the family assumption, G is singular. Thus m = −λ_min(W). Later variants binary-search the first nonnegative integer q for which W + (q + 0.5) I passes a Cholesky test. The upper search limit is the largest absolute row sum. The half step avoids testing the singular point directly. For the promised family the answer in exact arithmetic is m. This is a numerical inference, not an independent proof of positive semidefiniteness on arbitrary inputs.

The LLL input has rows of [I | 32G]. An integral combination ending in n zeros yields a kernel row in its first half. Let K contain the retained rows. The pilot solves K^T p = 1 over GF(2), then enumerates z congruent to p modulo 2. Every coordinate of x = K^T z is odd. Squared norm at most n forces every coordinate to be ±1. Enumeration uses the Gram–Schmidt centers in descending index order, tries the closest admissible integers first, identifies global sign complements and allows 1e−6 numerical tolerance. The LLL parameter was 0.99, with 300,000 swaps as a safety cap and 0.500001 as the size-reduction threshold.

A hit requires actual sign coordinates and an integral matrix-vector check Gx = 0. The public pilot also summed the weights of the crossing edges directly. Floating-point reductions, basis extraction, search caps and heuristic pruning can all lose solutions. A miss says nothing about infeasibility. A future submission should verify against the original edges with the official checker and avoid claiming a general exact solver.

## Original pilot record

[pilot.cjs](pilot.cjs) preserves the original V8 numerical, graph-decoding and public-check expressions as source literals. The transport is recorded in inactive comments. The offline Node adapter and synthetic loop orchestration were added for replay. Only local source literals are evaluated. The [original statistics](pilot-observations.json) contain all retained counters apart from per-depth visits and sign vectors.

The synthetic generator uses a separate xorshift32 stream (13, 17, 5), chooses sign bits, then independently shuffles balanced sign columns using a descending Fisher–Yates loop with remainder indexing. Each column is multiplied pointwise by the synthetic signs. The solver receives only the resulting matrix. These seeds have no relationship to any benchmark generator. This is a reproducible model of the public construction. Remainder indexing and the small PRNG are limitations.

| Batch | Inputs | Attempts | Hits | Search limit | Recorded time |
| --- | --- | ---: | ---: | ---: | ---: |
| init | Seed 138497, n = 32, 64, 100, 128, 156, m = n/2 | 5 | 4 | 1,000,000 | 433 ms summed solver time |
| trials | Seeds 300281 through 300284, n = 64, 100, 128, 156, both m = n/2 and n/4 | 32 | 16 | 2,000,000 | 4,331 ms summed solver time |
| graph | Public n = 100, m = 50, 4,414 edges | 1 | 1 | 2,000,000 | 57 ms in-memory wall time |

The first batch missed n = 156. In the second, hits out of four for m = n/2 and m = n/4 respectively were 4 and 4 at 64, 4 and 3 at 100, 1 and 0 at 128, and 0 and 0 at 156. A cap exit reports limit + 1 because the guard increments first. The first two batches preceded the public pilot. Matrix generation is outside their solver timers.

The public call was `test(G, 2000000, 32, 0.99)`. It retained 50 kernel rows, made 16,467 LLL swaps and 111,509 size reductions, visited 46,235 internal nodes and reached one leaf. Both checks passed, with cut 1,266. The scalar bound calculated in the parser was returned for diagnostics only. The solver received no target. Input decoding took 12 ms, the initial reduction 34 ms and the remaining kernel search and check 10 ms. The 57 ms total includes other in-isolate overhead and direct cut summation. It excludes remote retrieval and setup outside the call. This was a feasibility check. There is no retained certificate or independent official verification for this observation.

## Subsequent synthetic exploration

[design.json](design.json) enumerates all 47 groups, configurations, (n,m) pairs and seed lists in order. Each group takes the Cartesian product of its pairs and seeds. [synthetic-observations.jsonl](synthetic-observations.jsonl) records one line per group with every top-level trial, including misses. The replay reads only the design. There were 146 top-level trials across 28 distinct synthetic input triples, 56 hits and 90 misses. Including the two pilot batches gives 183 exploratory synthetic trials on 44 distinct triples. Repeated settings and samples make pooled hit fractions unsuited to accuracy claims. The later seeds 490701–490704 were fresh comparisons when first used and some were subsequently reused. No final held-out evaluation is claimed.

[core.cjs](core.cjs) contains the numerical helpers. [synthetic.cjs](synthetic.cjs) consolidates the historical drivers. All post-pilot variants clear the generated diagonal before invoking the solver. The reduction defaults are β = 16, two tours, a 30,000-node limit per projected block, the pilot scale and LLL settings, and an optional odd/even sublattice disabled by default. Design entries override these defaults. For B10 and B12 the defaults instead use β = 26, successive tour counts [4,2,2,2,2,2,2], width 8,192 and the same per-block limit. The branch is chosen by 2m ≥ n using the inferred diagonal. Each stage stops on a hit. Tour arguments are incremental maxima and a tour with no insertion stops its block call.

For each block, enumerate projected vectors of squared length below 0.99 times the first projected squared norm. A unit coefficient allows unimodular insertion by additions and adjacent swaps. Refresh the Gram–Schmidt data at the start of a tour. For the same-parity sublattice, replace one row h with p_h = 1 by the sum of rows selected by p, then double the other rows and reduce. Every vector now has all coordinates of one parity. For odd-vector enumeration, the least-index odd row controls the parity of the remaining coefficient sum.

| Groups | Versions | Experiment |
| --- | --- | --- |
| 1–5, 29–30 | B1 | Block reduction followed by the pilot sphere search with 2,000,000 nodes, or only a sign-row check when odd is enabled |
| 6–10 | B2 | Fixed power-law projected energy limits |
| 11–14, 21–22, 25 | B3, B4 | Two nearest parity-compatible children per partial vector, initially sorted and then kept with deterministic quickselect |
| 15–20 | B5 | Four coordinate penalties for the last 48 beam layers |
| 23–24, 31 | B6, B8 | Same-parity beam, with a sampled Gram–Schmidt profile in B8 |
| 26–28 | B7 | Two beam widths and checked 16-bit coefficient storage |
| 32 | B9 | Same-parity depth-first search with volume caps |
| 33–35 | B10 | Staged block tours, ordinary beam at low load and volume caps at high load |
| 36–37 | B11 | Volume caps inside block reduction |
| 38 | B12 | Eight deterministic rotations per trial, offset 37 times the restart index modulo n |
| 39–46 | B13 | Beam-derived depth-first limits with several slack and node budgets |
| 47 | B14 | Prefix minima of the B13 limits to avoid branches that cannot meet a later cap |

B10 group 33 used seven stages on each of four graphs. Groups 34 and 35 used three and four stages. Group 38 used all eight starts on each of two graphs. These are stages within a trial, not separately timed independent runs. For B13 and B14, a fallback replaces the reported node count with the depth-first count, while elapsed time includes the beam. The diagnostic `deep` index can reach zero even if the last coefficient has no valid child. An actual hit is flagged separately. Group 38 stores each restart as [preparation ms, reduction ms, beam ms, deepest index]. It did not retain inferred m on misses. Every logged inference with an m field matched the synthetic dimension.

The most informative comparisons came from three sets of trials.

* In groups 4 and 5 the odd sublattice with β = 26 and four tours produced a sign row on all 12 synthetic half-load trials at n = 100, 128 and 156. The two quarter-load trials in group 4 missed.
* For the half-load graph at n = 256 in group 32, use a cap at projected dimension r of min(n, exp(2 (log E + D − v_r) / r)) + 1e−6, where D is half the sum of log Gram–Schmidt squared lengths in the suffix and v_r is the log volume of its unit ball. E = 100,000 and a 5,000,000-node limit gave a hit after 131,973 nodes. Two fresh staged trials in groups 34 and 35 split one hit and one miss.
* At quarter load, a width-2,048 beam records the largest retained projected energy T_i whenever the layer fills and uses n otherwise. If necessary, enumerate all parity-compatible coefficients with cumulative energy bounded by min(n, T_i + 1) + 1e−6. At n = 156 with β = 26 and five tours, group 39 hit seed 300281 with a 3,000,000-node cap and missed 300282. Group 42 hit 300282–300284 with a 10,000,000-node cap. Group 43 then hit two of four fresh samples with that larger limit. The different caps and the repeated seed matter.

The variant choices were adaptive on these synthetic results. Separate scratch arithmetic estimated expected multiplicity by summing binomial overlap probabilities for balanced columns, and projected search counts by dividing ball volume by the projected lattice covolume. No benchmark instances or solution strings entered those estimates. Their wall time was not separately logged.

## Timing and replay

Each experiment ran as a single sequential JavaScript search using V8 built-ins and `Date.now()` at millisecond granularity. The remote CPU, process CPU time, V8 version, compilation and GC behavior, host load and peak RSS were unavailable. The 47 post-pilot group wall clocks summed to 84,485 ms, including synthetic generation. The CPU tuning budget is **not recorded**. These times are observations of a prototype, not a substitute for timed submission runs. Include any further formal-development tuning separately.

Replay checks are separate from exploratory trial counts. One in-memory replay of all 37 initial synthetic cases matched every retained non-timing field in 4,850 ms wall time. The consolidated synthetic driver was also checked in memory on groups 1, 6, 11, 13, 15, 23, 36, 26 and 39 in that order. These 35 additional trials matched the retained non-timing fields in 5,945 ms summed group wall time. Other groups were not rerun through the consolidated driver. No public graph was rerun. No local Node invocation or filesystem adapter was tested in this exploration.

A recent Node.js with CommonJS and built-in modules suffices for the offline adapter. From the archive directory in the project environment, these commands list groups, replay the initial synthetic batches, select groups or replay the entire additional study.

```sh
node synthetic.cjs
node pilot.cjs synthetic
node synthetic.cjs 4 5 32 43
node synthetic.cjs all
```

For a separately authorized audit of the original pilot only, `node pilot.cjs graph PATH_TO_PINNED_MC_GZ` reads an already available copy of the single pinned input and prints scalar diagnostics. It never fetches data or emits vertex signs. No command reads prior observations as solver inputs. Floating-point rounding and execution times may differ across runtimes.
