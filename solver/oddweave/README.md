# OddWeave

A single-threaded C++ heuristic for multi-dimensional binary subset
sum. It searches for `A x = b` and reports a full bit vector even when
it only reduces the integer L1 residual. It cannot certify infeasibility.

This directory is the **pre-run code reference** for the QvsC Market Split
hidden track. Development and calibration used generated matrices on a
local computer. The driver pins the ordered public list of 72 identifiers
and file hashes from qvsc-bench/qvsc at `8eaafb4`. No benchmark matrix,
witness, planted hash, lookup result or downloaded solver enters this code.

## Try a four-variable example

The executable reads two integers `m n`, followed by one row per constraint.
Each row contains its `n` nonnegative coefficients, then the right-hand
side. It writes a line `residual bits` for each strict improvement. A
diagnostic line on stderr counts the work. For this example, the last
line should report zero and `1001`.

```text
2 4
1 2 3 4 5
2 1 1 2 4
```

The campaign uses MSVC 19.50.35728.0 x64, /std:c++20 and strict floating point.
The helper tests below target C++17. From this directory in a 64-bit Visual
Studio developer PowerShell, run these commands.

```powershell
cl /nologo /std:c++20 /O2 /fp:strict /EHsc /permissive- /utf-8 /W4 /WX main.cpp /Fe:solve.exe
"2 4`n1 2 3 4 5`n2 1 1 2 4" | ./solve.exe 0
cl /nologo /std:c++17 /O2 /fp:strict /EHsc /permissive- /utf-8 /W4 /WX test_kernels.cpp /Fe:check.exe
./check.exe
cl /nologo /std:c++17 /O2 /fp:strict /EHsc /permissive- /utf-8 /W4 /WX test_slice.cpp /Fe:restore.exe
./restore.exe
$env:ODDWEAVE_TEST_EXE = (Resolve-Path ./solve.exe).Path
python -B -m unittest -v test_campaign
```

Python 3.11+ uses only the standard library. On Linux use e.g.
`g++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off main.cpp -o solve`.
The recorded configuration uses MSVC x64 with strict floating point.
Keep the default nearest-even rounding mode. The search uses floating-point
projections but verifies improvements with integer arithmetic. Compiler,
instruction set and math library changes can alter the path. Determinism
applies with the same binary, input and floating-point environment.

### Predeclared evaluation

Use an untouched checkout of the benchmark at the pinned revision. Point
`$idx` at its `problems/marketsplit/instances/index.csv` and use a fresh
directory for the results. The driver reads only the **hidden** track.
Per-run wall time starts before integrity checking and decompression and
includes parsing, process startup, all preprocessing and search, integer
validation and solution output. The target time is conservative. It is
taken after the process exits and the zero has been independently verified.
The generic executable is built once before the campaign. No instance
requires compilation or a preprocessing cache.

```powershell
$idx = "../../problems/marketsplit/instances/index.csv"
python -B campaign.py run $idx results --journal log.jsonl --exe ./solve.exe --effort 3 --limit 480
python -B campaign.py check $idx results --journal log.jsonl --exe ./solve.exe --effort 3 --limit 480
```

The second command rechecks the inputs, outputs and accounting. To replay
a deterministic computation after the run, append `--replay 0 9 20`
(zero-based indices). Replays check a saved stream. They never overwrite
a score. The binary sees precisely the numeric matrix and RHS. The driver
discards comments first. No QOBLIB file is opened. The wall cap is an
external guard. The solver uses a fixed work schedule and no clock.
The append-only journal refuses to resume a partially written attempt.
An optional memory reserve pauses only between instances.

## Search

- **Signed sums.** A small local search explores flips against the Gram
  matrix. Each coordinate of the signed residual is twice the original
  residual. Group joins store one orientation and evaluate both relative
  signs, restoring the better global complement under the original RHS.
  Lists are pruned, so they provide candidates with no completeness guarantee.
- **Affine search.** Integer reduction on `[I | s A^T]` exposes a kernel
  and a lift of the RHS. The implementation checks both. For a binary
  witness, the squared distance from the half-vector is exactly `n/4`.
  Every nonbinary integer point is strictly farther. Each stage alternates
  primal and reversed-dual projected enumeration with LLL and periodic
  searches in the translated kernel. Nearest-plane centering removes
  a lattice vector and accounts for the component outside its span.
- **Slicing.** A central-limit estimate of witness density sets the number
  of variables fixed before reduction. The remaining columns whiten the
  conditional RHS. Short prefixes can be optimized by a Gray walk. Wider
  ones use sign moves. Unrestricted attempts remain in the schedule.
- **Residual refinement.** An auxiliary lattice uses rows of
  `[u I | A^T]` near `(u/2, ..., u/2, b)`. For integral `x`, its squared
  distance equals `n u²/4 + u² sum(x_j(x_j-1)) + ||A x - b||²`.
  The allowance can admit nonbinary points. Every coordinate is tested
  before acceptance. For a binary point, `m * allowance <= (best-1)²`
  guarantees improvement by Cauchy-Schwarz. Smaller scales and different
  prefix lengths trade search dimension against witness density.
- **Pruning.** A continuous two-coordinate volume model prices nodes
  against their expected continuations. It uses the measured
  Gram-Schmidt lengths. Nearly axial binary suffixes receive separate
  lower bounds. Observed node counts can trigger wider bounds, always
  inside the same deterministic cap. Overflow or an unreliable projected
  basis discards that branch. A common output gate checks the complete
  original equations and every bit.

### Scope and cost

For large dense matrices (n ≥ 120 and at least ten estimated spare
bits), after the first two attempts the number of fixed variables varies
around the density estimate plus a dimension correction. Every eleventh
attempt in this regime is unrestricted. Hard configurations can receive
up to three extra residual passes per batch. Some of these deliberately
widen the squared residual allowance to 118%, 140% or 155% of the
sufficient improvement threshold. Beyond that threshold a binary point
need not improve the incumbent, so every candidate goes through the same
integer test. No tolerance is applied to the final L1 score.

Use level 0 for smoke tests and 3 for this track. The main caps at level 3
are up to 18 affine attempts, 12 frontier passes with lists of 196,608,
and 5 batches of residual search. The shared enumeration maximum is
16.6 billion nodes when the estimated effective rank is at most 98 and
9.15 billion above it. Full primal and dual stages go through width 65,
with occasional extensions to 69. Exact solutions stop the work early.
Code comments and `make_plan` give the precise counters and order.

[Calibration](CALIBRATION.md) lists the development settings, synthetic
data families, binary identifiers and aggregate time.
Across 33 matched calibration cases, revisions 6 and 7 both reached exact
equality eight times. Revision 7 reduced the residual on 13, tied 18 and
increased it on two. Its mean normalized gap was 0.027972% against
0.032478% for revision 6. The last 15 of those 33 used a fresh synthetic
seed. Both reached six exact equalities there. Revision 7 was selected
before any run on the benchmark.

The chosen binary has SHA-256
`50aaa18ff5cc806aa0e320225bd62ee30b9e6aed694f4ca817e5316d71ace571`.
A fresh build can have a different binary digest because the compiler and
linker embed local build information.

The recorded residual is the cost of one feasible bit vector.
A small positive residual is a near miss. The method is classical and heuristic.
OpenAI Codex assisted with the implementation and evaluation scripts. No result is represented as a hardware-independent runtime.
