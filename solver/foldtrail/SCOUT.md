# LABS feasibility study in JavaScript

On 13 December 2026 OpenAI Codex ran a small, exploratory search in a remote V8
isolate. The question was whether a skew-symmetric search could reach ordinary
LABS targets on a single thread. The study supplied no formal C++ runs,
official scores, timing claims or certificates.

## Scope and prior information

I compared the public [target energies](https://github.com/qvsc-bench/qvsc/blob/8eaafb4af72a60e68a2a69fce4b73af6a4227a1f/problems/labs/instances/index.csv)
and the [baseline results](https://github.com/qvsc-bench/qvsc/blob/8eaafb4af72a60e68a2a69fce4b73af6a4227a1f/problems/labs/LEADERBOARD.md#per-instance-results)
before choosing lengths. I picked the four smallest odd lengths above 66
whose ordinary and skew targets agreed. No published solution string was
consulted or used to initialize the search. The sample deliberately favors
the restriction. Its success rate cannot estimate performance on all lengths.
The ordinary targets were 241, 275, 358 and 377 for N = 67, 71, 77 and 83.

## What ran

All three batches used the same search code and the four lengths in ascending
order. The loop over seeds was inside the loop over lengths.

| Batch | Seeds per length, inclusive | Maximum steps per call | Calls | Hits at N = 67, 71, 77, 83 | Total steps |
| --- | --- | ---: | ---: | --- | ---: |
| Smoke | 230341 | 120,000 | 4 | 1, 1, 0, 0 | 292,669 |
| A | 230341–230345 | 140,000 | 20 | 5, 4, 0, 0 | 1,871,645 |
| B | 230346–230350 | 140,000 | 20 | 5, 2, 1, 1 | 1,864,634 |

After inspecting the smoke test I increased the cap to 140,000. After seeing
batch A I added five seeds per length. There was no sweep of the move,
tenure, restart or perturbation settings. Sample size and budget were
exploratory. The smoke seed was repeated in A, so these are 44 calls and
40 distinct length/seed pairs. At the common 140,000-step cap, 18 of 40
calls reached target and 22 exhausted the budget. The per-length counts
were **10/10, 6/10, 1/10 and 1/10**. No other lengths or settings were run
in this JavaScript study.

Each entry below gives best energy / first step with that energy / elapsed
milliseconds for the entire call. A miss always consumed the full cap.
On a hit the first best step was also the last step.

| Batch or seed | N = 67 | N = 71 | N = 77 | N = 83 |
| --- | --- | --- | --- | --- |
| Smoke, 230341 | 241 / 1923 / 10 | 275 / 50746 / 200 | 366 / 4503 / 534 | 417 / 105133 / 603 |
| 230341 | 241 / 1923 / 10 | 275 / 50746 / 190 | 366 / 4503 / 627 | 417 / 105133 / 730 |
| 230342 | 241 / 14076 / 54 | 339 / 9850 / 528 | 366 / 46241 / 624 | 473 / 94008 / 730 |
| 230343 | 241 / 3063 / 11 | 275 / 60241 / 224 | 398 / 10737 / 635 | 465 / 41415 / 723 |
| 230344 | 241 / 12603 / 44 | 275 / 55581 / 210 | 398 / 24627 / 635 | 441 / 44059 / 742 |
| 230345 | 241 / 2108 / 6 | 275 / 131304 / 487 | 398 / 36070 / 652 | 417 / 46720 / 742 |
| 230346 | 241 / 24475 / 77 | 315 / 50865 / 545 | 398 / 4398 / 640 | 473 / 1072 / 742 |
| 230347 | 241 / 42389 / 151 | 275 / 27619 / 107 | 358 / 61267 / 284 | 417 / 92893 / 733 |
| 230348 | 241 / 1740 / 6 | 275 / 13345 / 52 | 422 / 30472 / 657 | 465 / 1606 / 738 |
| 230349 | 241 / 21977 / 75 | 315 / 26818 / 548 | 398 / 53082 / 652 | 417 / 70982 / 747 |
| 230350 | 241 / 68471 / 233 | 315 / 10620 / 534 | 398 / 97380 / 639 | 377 / 63351 / 352 |

## Search and verification

For N = 2m − 1, store the center and its left half as x[0..m−1]. The sign
at offset +i equals (−1)^i x[i], and the sign at −i equals x[i].
Odd lags vanish. For each even lag 2k, start the correlation at (−1)^k.
For every i > k, set j = 2k − i. Add twice the term
(−1)^max(j,0) x[i] x[|j|] to the correlation, and add the term once to
each endpoint's accumulator A. Flipping variable i changes that lag's
correlation C by −4A[i], so its energy change is 8A[i](2A[i] − C).

- Each call starts a xorshift32 stream with shifts 13, 17 and 5. The code
  uses the low bit for random signs and unsigned remainders for choices.
- A restart starts from fresh signs and runs for m times a draw from
  {4, 5, 6, 7}, truncated to the remaining step budget. One step scores the
  current state and computes all m one-variable deltas. It counts neither
  individual neighbor evaluations nor full direct correlation checks.
- Choose a minimum-delta admissible flip with reservoir tie breaking.
  A tabu move is admissible if it strictly improves the restart best.
  For zero-based step s, the next allowed step for a flipped variable is
  `s + 2 + floor(m/16) + rng() % (2 + floor(m/8))`.
- After more than 2m steps without improving the restart best, restore
  that best and flip four indices sampled with replacement. Clear the tabu
  state. A newly scored run best at or below target ends the call.
- A second, direct summation over all aperiodic lags agreed with every
  returned best energy. The official QvsC checker was not run on these probes.

## Timing, replay and reporting limits

The 44 per-call `Date.now()` readings sum to 18.463 seconds, including
1.347 seconds for the smoke test. The enclosing timers for A and B read
8.606 and 8.515 seconds. The call timer includes final direct energy
verification and ends before formatting the string. It does not timestamp
the first target hit. CPU model, exact V8 build, CPU time, peak memory,
runtime compilation effects and host load were not recorded and cannot
be recovered from these readings.

[scout.js](scout.js) retains the original search expression. The new Node
driver reconstructs the three loops and prints one summary row per call.
Run `node scout.js` with no dependencies in a standalone checkout.
The driver was added after the study and has not been run. The final sign
strings and improvement histories for A and B were available in the
session. They are omitted here. Smoke-test return objects were not retained
in full. A replay can regenerate the deterministic trajectories but cannot
recover the original execution environment or timings.

These four lengths have already informed the feasibility assessment.
Disclose that exposure when describing a later campaign. Freeze the formal
protocol before collecting new results, keep all runs including misses,
and use separate declared instances for any further parameter selection
under the [QvsC tuning rule](https://github.com/qvsc-bench/qvsc/blob/8eaafb4af72a60e68a2a69fce4b73af6a4227a1f/BASELINES.md#tuning-fields).
