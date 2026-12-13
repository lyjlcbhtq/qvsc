# Foldtrail v1

This directory fixes the method, seeds and reporting procedure **before** collecting the C++ benchmark results. It accompanies the [QvsC LABS track](https://github.com/qvsc-bench/qvsc/tree/8eaafb4af72a60e68a2a69fce4b73af6a4227a1f/problems/labs) and uses the target energies in its index. The solver takes no sequences as inputs. OpenAI Codex assisted with design, implementation, execution and documentation.

## What is being tested

For a binary sequence of signs, let C(k) be its aperiodic correlation at lag k. Minimize the sum of squared C(k) over positive lags. On odd lengths we can try centered sequences satisfying x(−i) = (−1)^i x(i). This makes all odd correlations zero and reduces the search space. It can also exclude the best unrestricted sequence. Foldtrail alternates three walks in this subspace with one unrestricted walk on ordinary odd instances. The first unrestricted walk in each block of four unrestricted walks starts at the best sequence of this run. Even lengths always search the full space. Skew instances use the restricted walk throughout.

* In a full walk, flipping position i changes C(k) by −2A where A = x(i)[x(i−k)+x(i+k)] and an out-of-bounds spin is zero. The energy difference is 4 times the sum of A[A−C(k)].
* In a folded walk, fix the central spin to +1 and flip both spins at distance i. For lag 2k set A = x(i)[x(i−2k)+x(i+2k)] − [i=k](−1)^i. Subtracting the shared edge matters because both endpoints flip. C(2k) changes by −4A. The energy difference is 8 times the sum of A[2A−C(2k)].
* The AVX2 loop evaluates 32 candidates per block. The scalar build implements the same neighborhood. `--check` compares every move with direct summation on 16 pseudorandom states at each supported size and symmetry, including after applying moves.

## Fixed settings

Let d be the number of free signs. Walks last at most 4d to 8d moves, with a uniform integer multiplier. The tabu tenure is 2 + floor(d/16) plus an integer sampled from 0 through 1 + floor(d/8). A direct-mapped table holds 1,024 recent hashes. An improvement over the walk's best overrides these restrictions. After 2d non-improving moves, perturb the local best with four draws with replacement.

The two spaces have separate archives of up to 48 symmetry-normalized survivors each. Parent and replacement selection use four-way tournaments. Starts are random until six entries are available. After that, 30% are random, 40% exchange a random interval, and 30% start from one parent. Nonrandom draws receive 1 to 1 + floor(d/10) mutation draws with replacement. The explicit release from the incumbent bypasses parent selection. No search state crosses process boundaries.

These settings were chosen by hand without testing parameter choices. An earlier [JavaScript feasibility study](SCOUT.md) ran 44 calls, including repeats, at N = 67, 71, 77 and 83. It informed the decision to explore symmetry and is disclosed because those lengths overlap this benchmark. Its solver, seed schedules, timing and results are separate. No answer strings or search state are carried over. No published reference sequences are used. For context on skew-symmetric search see [Bošković, Brglez and Brest](https://arxiv.org/abs/1406.5301).

## Frozen campaign

Run ten fresh processes per length, in this order.

1. Ordinary lengths 3 through 128 in ascending order.
2. Skew odd lengths 3 through 127 in ascending order.

Trial j = 1…10 uses SplitMix64 with seed 20261213 + 200000 × skew + 1000 × N + j. Keep all 1,890 outcomes and one certificate for each, including misses. The solver stops at the first target hit or a 23.5 second internal deadline, leaving half a second within a 24 second wall limit. This deadline is checked between walks and every 128 steps. The host supplies one idle-priority worker. Wall time runs from before process creation until after an independent XOR/popcount check and certificate write. Thus the time of a hit includes the cost of returning a verified answer. Process startup dominates small cases. The one-time generic executable build is recorded in [build.json](build.json) separately. No instance requires compilation, parameter selection or preprocessing.

Count one energy evaluation per initialized or perturbed state and one per candidate scored, including all d candidates at each neighborhood scan. A step means one such scan. Updating the selected state and checking a returned answer do not add search evaluations. A fresh run can have a different evaluation count near the wall cutoff. Use the recorded count to replay a trajectory exactly, including a miss.

## Reproduce

Use CPython 3.12, C++17 and a checkout of QvsC at `8eaafb4af72a60e68a2a69fce4b73af6a4227a1f` with LF line endings. Put its `problems/labs/instances/index.csv` beside the script. From a Visual Studio x64 tools prompt, run

```text
cl /nologo /O2 /EHsc /std:c++17 /W4 /WX /permissive- /utf-8 /arch:AVX2 foldtrail.cpp /Fefoldtrail.exe
foldtrail.exe --check
python -B -u campaign.py run index.csv output --exe foldtrail.exe --journal campaign.jsonl
python -B campaign.py check index.csv output
python -B campaign.py check index.csv output --exe foldtrail.exe --replay-rows 0 187 498 643 907 1259 1260 1551 1805 1889
```

For scalar verification replace `/arch:AVX2` with `/DFOLDTRAIL_SCALAR`. For a GNU build use `g++ -std=c++17 -O3 -mavx2 foldtrail.cpp -o foldtrail` or replace `-mavx2` with `-DFOLDTRAIL_SCALAR`. Omit `--replay-rows` with `--exe` to replay every row. The driver can resume after a completed trial. An incomplete journal entry stops automatic resumption for inspection. Use an empty output directory and a new journal for an independent replication. No third-party Python packages are required.
