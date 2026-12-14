# Lantern · Max-Cut at gate scale

Lantern takes one weighted graph at a time and emits every incumbent as a complete cut.
This release targets all 210 gate-scale graphs in QvsC revision
[`8eaafb4`](https://github.com/qvsc-bench/qvsc/tree/8eaafb4af72a60e68a2a69fce4b73af6a4227a1f/problems/maxcut).
The value to reach is public. No cut assignments, planted secrets or external solution files
are inputs. There is no claim of optimality when the public target is a lower bound.

## Search

For the 198 non-planted instances we combine three ways to select which spins to move.

1. **Geometry.** [Vector sweeps](vector.md) relax spins to unit vectors. Rotating a
   separating hyperplane produces a sequence of cuts with cheap exact incremental scores.
   Each round works at ranks four and eight, with one perturbed pass. The order alternates.
2. **Disagreements.** Polish each start by steepest single flips and improving pairs.
   If no single improves, a non-edge pair cannot improve either. Keep up to 20 distinct
   basins modulo global reversal. Walk from one basin toward another by the least costly
   flip that reduces their Hamming distance. Keep the strongest interior state on this path.
   Tabu walks then have 16n steps, rotating tie breaks, variable tenures and aspiration
   whenever a move beats the global incumbent.
3. **Exact local repair.** Choose a weak pivot. Bias the neighborhood toward uncertain
   spins, strong interactions or elite disagreements. On up to 16 vertices enumerate
   every extension with the boundary held fixed. A reflected Gray code changes one spin
   per step. Retain all external fields in the initial gains and touch only internal
   couplings thereafter. For example, an internal edge of weight w contributes
   w x_i x_j to both single gains and zero to the joint flip. This is why the joint
   score subtracts twice that term. The repair cannot worsen a cut.

Run up to 128 rounds with eight walks and four repairs per round after an initial
single/pair climb. At n ≤ 16 the repair covers the whole graph. Stop at target.
The ordered rotations use a built-in SplitMix64 sequence derived from dimension and
round. There is no variable run seed, no entropy source and no choice between launches.
Results are deterministic on a fixed build. Different floating-point libraries can
alter the order of close candidates.

For the 12 planted inputs the public family label selects the earlier
[ParityCut kernels](https://github.com/lyjlcbhtq/qvsc/tree/ca25fcb45f70132c2bbece2af1ff6f18cd50cb21/solver/paritycut)
unchanged. These use parity and region elimination for the two loop graphs and
lattice reduction on a completed Gram matrix for ten Wishart graphs. Each is
solved from scratch. This family overlaps the earlier planted submission and
its outcomes have been seen. A JavaScript feasibility test on the 100-vertex
half-load input also predates that campaign. See [the development record](TUNING.md).

## Protocol

General-search constants were selected by hand before evaluation. Development
checks use synthetic data only. The submission declares tuning for the inherited
planted components. Run one single-threaded search per graph in index order.
Allow 300 wall seconds each. The limit is a watchdog, never an input to the
algorithm. Stop on a public target or exhaustion of the work schedule.

The driver times graph reading, hashing, process startup, witness transmission,
validation and output. Time to best stops on receipt of the full witness. Total
time includes flushing the solution and trajectory to disk. Build a generic
binary once before the campaign and report that time separately. The driver
keeps a durable start/end pair per graph, binary and metadata digests, and
every improving witness. A partial launch is flagged, never automatically retried.
If a launch fails, preserve the failure and report it. Do not delete it or
select a subset of attempts.

## Reproduce

Use Python 3.11+ and a C++17 compiler. From this checkout's root in an
x64 MSVC developer shell, build and run the synthetic tests.

```powershell
cl /nologo /std:c++17 /permissive- /W4 /WX /utf-8 /EHsc /O2 /fp:strict solver/lantern/main.cpp /Felantern.exe
cl /nologo /std:c++17 /permissive- /W4 /WX /utf-8 /EHsc /O2 /fp:strict solver/lantern/checks.cpp /Fechecks.exe
cl /nologo /std:c++17 /permissive- /W4 /WX /utf-8 /EHsc /O2 /fp:strict solver/lantern/vector_check.cpp /Fevector_check.exe
./checks.exe
./vector_check.exe
python -B solver/lantern/test_campaign.py
python -B solver/lantern/campaign.py selftest --exe ./lantern.exe
```

For a fresh reproduction put a copy of the submitted `submission.toml` in
an empty directory named `reproduction`. Use a new journal path. The driver
requires the exact published index and the 210 compressed input graphs.

```powershell
python -B solver/lantern/campaign.py run --exe ./lantern.exe --out reproduction --journal reproduction.jsonl
python -B solver/lantern/campaign.py check --out reproduction --journal reproduction.jsonl
```

Replaying a synthetic or archived execution is a separate repeatability test.
It does not update any results. Run the QvsC checker from a checkout containing
the submission under `problems/maxcut/submissions/`.

```powershell
python -B -m qvsc.maxcut.leaderboard --check
```

To exercise the generic kernel directly, pipe ASCII input into
`lantern.exe general --events`. First line is `n m target`, followed by
m sorted triples `u v w` with 1-based endpoints u < v and signed nonzero
integer weights. Supported n is 2–156 and the sum of absolute weights must
be at most 200 million. The two specialized modes require the corresponding
planted family construction.

Developed with OpenAI Codex.
