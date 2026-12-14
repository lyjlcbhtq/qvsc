# Inherited ParityCut development budget and disclosures

The following record is from [ParityCut](https://github.com/lyjlcbhtq/qvsc/blob/ca25fcb45f70132c2bbece2af1ff6f18cd50cb21/solver/paritycut/TUNING.md). It concerns
the planted components only. See [README](README.md) for the Lantern campaign.

This is a tuned, deterministic method for the planted track. A declared public feasibility observation predates all the C++ work. The development sets are generated independently from the weighted benchmark. The formal run takes the full list, including that one previously seen input and all misses.

## Earlier feasibility work

The [JavaScript record](https://github.com/lyjlcbhtq/qvsc/blob/ca25fcb45f70132c2bbece2af1ff6f18cd50cb21/solver/paritycut/exploration/README.md) gives the original code, budgets, inputs and settings, [pilot diagnostics](https://github.com/lyjlcbhtq/qvsc/blob/ca25fcb45f70132c2bbece2af1ff6f18cd50cb21/solver/paritycut/exploration/pilot-observations.json) and [subsequent runs](https://github.com/lyjlcbhtq/qvsc/blob/ca25fcb45f70132c2bbece2af1ff6f18cd50cb21/solver/paritycut/exploration/synthetic-observations.jsonl).

* One public feasibility call on `planted-wishart-n100-a0.5` attained 1266. It used the documented load to complete the diagonal. There was no parameter search on that input. No sign vector was saved or supplied to the new solver. This input is **not blind**.
* There were 183 follow-up trials on 44 distinct synthetic inputs and 72 verification calls, using V8. CPU time for that exploratory work was not recorded. Only the independent trials were used for comparing settings. The formal binary infers the diagonal numerically for every input.

## C++ development

[Raw log](https://github.com/lyjlcbhtq/qvsc/blob/ca25fcb45f70132c2bbece2af1ff6f18cd50cb21/solver/paritycut/exploration/cpp-development.txt) for 307 calls covering synthetic loops, small graphs and Gram matrices. The sum of measured wall times for the solver subprocesses is approximately 231.275 seconds, including startup. Timing excludes synthetic construction, brute-force reference enumeration, compilation, linting and development time. All input seeds in that log refer to [synthetic.py](https://github.com/lyjlcbhtq/qvsc/blob/ca25fcb45f70132c2bbece2af1ff6f18cd50cb21/solver/paritycut/synthetic.py). A case uses the listed starting seed plus the zero-based suite index. The program under test never receives the seed, the sign vector, the name of the specific instance or the construction trace.

* `tiny` uses 4–13 vertices, signed even weights and exhaustive search over cuts modulo complementation. These test the parity assumption made by the sparse reduction. The test seed 20000 covered 125 graphs.
* `loops` starts with the **unweighted** topologies from QvsC and synthesizes independent signs, non-backtracking walks and frustrated cycles. Only cycles respecting the coupling cap of three are accepted. The table in the script fixes all 14 shapes and densities.
* `dense` forms a fresh random sign vector and independently shuffled balanced columns in its gauge. At each size 32, 64, 100, 128, 156, 256 and 512 the two trials use one quarter and one half as many columns as vertices. Indices 0–13 enumerate these pairs in that order.

### Sparse variants

| Log prefix | Change | Observations |
|---|---|---|
| reduce | Exact degree and domination rules, then lift the all-plus core | 3/14 on base seed 145931 |
| block1 | Damped field starts, 12 passes of up to 32 block updates with eight width-six schedules | 10/14 on the same cases |
| mergeA | 64 passes, nine width-six schedules, 10 updates followed by two fusions with four updates each, exact enumeration at up to 19 core vertices | 14/14, then 55/56 on 215393, 391125, 402858 and 432819 |
| mergeB | 144 passes, widths seven and eight at passes 64 and 104, five schedules for each new width, archive starts on one pass in four after pass 63 | Miss on 432819 index 13, then 55/56 on 232645, 334556, 431766 and 728192 |
| ballA, ballB | Add disagreement-region sweeps at passes 15, 63 and 143, radii 2–4, cap 192 vertices, exact enumeration through 12 vertices on the reduced region | Rechecked the two gap-two cases only, 432819 index 13 and 728192 index 5. Both hit. |

All passes above are zero-based. Damped starts use 116 sweeps. The final implementation additionally offers an empty cut first and uses 64-bit products in the domination test.

### Dense variants

All C++ lattice variants use a Lovász coefficient of 0.99, initial graph-tail scale 32, initial parity-coset volume 5,000 with a 250,000-node cap, and a per-reduction-block cap of 30,000. The initial order is the supplied order.

* `lat1` and `lat1big` used one scale. Block size 26 except 30 for large half-load graphs. At most 6 or 14 tours for the half-load lattice (cutoff 180), five for quarter-load. Subsequent ball volume 50,000, cap two million nodes. Quarter-load beam width 8,192 below 200 vertices and 4,096 otherwise. Ten of ten small and one of four larger cases attained the bound. The largest half-load trial hit a numerical guard.
* `guard1` through `guard5` isolate the 512-vertex half-load case on that same synthetic suite. They include another run with a basic integer guard, logging the failing operation, a wider scratch row, increasing the embedding scale by a factor of eight for up to four stages, then unsigned modular scratch arithmetic and a wide coefficient guard. The result progressed from an overflow check or a missing basis to extracting 256 verified integer kernel rows. This did not solve that case. `adaptiveA` rechecked indices 8 and 9 under the revised schedule.
* In the revised schedule, the half-load path searches an equal-parity lattice for up to 6 or 18 tours. Its follow-up ball uses volume 80,000 and a 3.5 million-node cap before tour 10, then 250,000 and 12 million. Quarter-load uses up to 8 or 14 tours. Its beam keeps 2,048 paths for large early searches and 8,192 otherwise. The observed depth profile plus one gives a second set of pruning radii, capped at the squared target norm. This search uses 6 million visits before tour seven and 12 million thereafter. Block size is 26 through 180 vertices, then 27 for five tours and 31 afterwards. Stop on the public bound or exhausted work.
* `profile1` adds up to two alternate deterministic row orders through 256 vertices, reports orthogonal norms and applies [the fallback walk](https://github.com/lyjlcbhtq/qvsc/blob/ca25fcb45f70132c2bbece2af1ff6f18cd50cb21/solver/paritycut/improve.hpp) to a missed bound. The measured gaps on indices 10–13 were 72, 0, 336 and 1736. The walk makes 160 deterministic starts of up to 64n iterations, varying tenure from 5% through 14% of n with a minimum of two. The archive has 24 slots. After 10n consecutive moves without a record, a short window is flipped. Final guards also classify nonfinite or singular numerical reductions as failures of that stage.

The public evaluation will use the same algorithm on every graph of a given family and size. The branch between the two dense methods depends on the inferred diagonal. No reference cuts, hidden initialization material or per-instance parameter files are used.

## Subsequent checks and final settings

The [extension checks](https://github.com/lyjlcbhtq/qvsc/blob/ca25fcb45f70132c2bbece2af1ff6f18cd50cb21/solver/paritycut/exploration/cpp-extension.txt) added 205 calls (185.034 seconds on the same clock). The build exposed the event stream, strengthened integer and numerical guards and removed profile printing. It hit all 125 tiny optima from seed 429150, all 42 loop optima from 741165, 853196 and 331200, and 33 of 38 dense optima. Dense seeds 622193 and 626010 used indices 0–11. Seed 810934 used all 14. One 256-vertex half-load case needed the third row order. At 256 quarter-load the misses were 72, 80 and 76. The two 512-vertex misses were 320 and 1788.

For the final candidate I kept the sparse method and all lattice block settings. I raised the number of allowed row orders from three to nine through 180 vertices and at half load through 256. Other sizes keep three through 256 and one above that. I kept 160 one-flip walks, corrected archive updating during perturbations and added 128 two-flip walks. A pair move holds one endpoint, takes the best admissible second endpoint and optimizes the first again. It uses the simultaneous flip gain and the same total spin-flip budget as a one-flip walk. The solver has no PRNG.

The [final checks](https://github.com/lyjlcbhtq/qvsc/blob/ca25fcb45f70132c2bbece2af1ff6f18cd50cb21/solver/paritycut/exploration/cpp-final.txt) cover the four large development inputs and a fresh full dense suite (seed 929440). Twelve of eighteen calls attained the optimum in 246.877 seconds combined. The three remaining types of misses were 256 quarter-load and both 512 loads. Both the previous and final builds ran the driver self-test with two solver calls apiece on each of tiny seed 91042 and 32-vertex half-load seed 91043. Those eight checks of event timing, replay and tamper rejection were outside the timed suite logs.

Across the three logs the total was 530 measured calls and approximately 663.186 seconds of wall time. These observations are development costs, not estimates of out-of-sample accuracy.

## Independent side investigation

A separate remote V8 study considered other ways to use the Gram matrix. No method, factor or solution from that study is used in the solver. I include the budget for transparency. The study had 221 completed synthetic calls in 27 batches (57.269 seconds aggregate wall time) and one aborted call with an undefined pruning variable. No new benchmark graph or solution was accessed.

It used independently shuffled balanced columns with a synthetic gauge, xorshift32 seed 3901571 for (n,m) of (128,32), (156,39), (256,64), (256,128), (512,128), (512,256), and 3901572–3901578 for the (256,64) case. The following are exploratory settings, without a performance claim.

| Approach | Calls | Settings |
|---|---:|---|
| Reflection and projection | 5 | 3,000 steps, unit relaxation, factor two |
| Regularized Gram beam | 143 | Width 256–4,096, coefficients 0.001–10, nine pivot rules, coordinate and fourth-moment penalties, up to four million depth-first visits, deterministic pivot perturbation |
| Weighted lattice | 10 | Coefficients 0.05–20, widths 512 and 1,024, LLL or two block tours at width 24 |
| Gram factors | 20 | Scale 32, LLL at 0.99, optional three block tours at width 22, residual rank-one extraction |
| Pair tabu with eight candidate vertices | 12 | 3,000 moves, tenures 2, 8 or 20, residual penalties −2, 0, 4 or 12 |
| Biased beam | 31 | Widths 384 and 512, 4–6 passes, anchor weights 0.1–0.9, optional Hamming penalties |

The side study also made first-moment and basis-shape estimates. The study used no evaluation data or per-instance seed information.
