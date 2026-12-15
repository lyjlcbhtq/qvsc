# How QvsC evaluates and presents results

Every track of every problem (MIS, Max-Cut, K-SAT, LABS, Market Split) opens with the **same main table**: same
columns, same definitions, same order. Below it come the tables that are also the same for every problem
(robustness over the runs, time breakdown, protocol of the quantum rows), then what makes sense for one
problem only, in a table titled "Specific to ...". The code is in [`qvsc/table.py`](qvsc/table.py) (tables,
statistics) and [`qvsc/protocol.py`](qvsc/protocol.py) (what a submission must declare), shared by the five
leaderboards (`LEADERBOARD.md` of each problem, the web page, `docs/data/*.json`).

The evaluation protocol (runs, statistics, times, sources, what a submission must contain) is in the
second half of this page: [The evaluation protocol](#the-evaluation-protocol).

## The target of an instance

Each instance has a **target**, the value a method is asked to reach. How it is set depends on the
problem, and each problem's README explains it in detail:

| Problem | Target | Direction |
|:--|:--|:--|
| MIS | best-known independent-set size (proven optimal for most instances) | maximise |
| Max-Cut | larger of the best cut verified in QvsC and the best value in the literature; for planted instances, the optimum known by construction | maximise |
| K-SAT | proven optimum (unsatisfied clauses) if known; otherwise 0 unsatisfied clauses, on the instances known to be satisfiable | minimise |
| LABS | best-known energy (proven optimal for N ≤ 66, and for skew-symmetric N ≤ 119) | minimise |
| Market Split | A x = b exactly (every instance is feasible), i.e. residual Σ\|b − A x\| = 0 | minimise the residual |

The target is the best value *known*, not always the proven optimum, and it moves when a submission
finds a better solution. On K-SAT an instance that nobody has satisfied (and whose optimum is not
proven) has no known target: it may be unsatisfiable.

## The main table

| Column | Meaning |
|:--|:--|
| **Method**, **Paradigm** | as declared in `submission.toml` (paradigm: classical, quantum or hybrid); `quantum (simulator)` or `hybrid (simulator)` when the quantum part ran on a classical simulator ([Simulated quantum rows](#simulated-quantum-rows)) |
| **Source** | one of four levels, see [Sources](#sources-four-levels) |
| **At target** | X / Y: X instances where the best of the R runs reaches the target (verified solution), out of the Y instances of the track that have a known target (for MIS, Max-Cut and LABS, Y is the number of instances of the track) |
| **Attempted** | instances with a solution from this method / instances of the track |
| **Runs** | R, the runs per instance (`1 (deterministic)` for a deterministic method). Published rows: the shots or runs their best value was taken from (`best of 4,000 shots`, `best of 10 runs`), or `best reported` when the paper gives one value without saying from how many |
| **Mean gap [95% CI]** | mean, over the attempted instances with a known target, of \|value − target\| / scale of the best run, in %, with a 95% bootstrap interval |
| **Median time to target (s) [95% CI]** | median, over the instances at target, of the per-instance time to target, with a 95% bootstrap interval. *Italics*: declared by the submitter or the paper; upright: measured by QvsC on its own runs |
| **Budget** | time limit per run, or the budget stated by the authors (steps, iterations, shots) |
| **Hardware** | as declared by the submitter |

Rows are ranked by instances at target, then mean gap, then median time to target.

### The mean gap

The gap of one instance is the distance between the value found and the target, divided by a scale:

| Problem | Gap of an instance | Scale |
|:--|:--|:--|
| MIS | (target − size) / target | target |
| Max-Cut | (target − cut) / target | target |
| LABS | (E − E_target) / E_target | target |
| Market Split | Σ_i \|b_i − (Ax)_i\| / Σ_i b_i | Σ_i b_i (the target residual is 0, so it cannot be the scale) |
| K-SAT | (unsatisfied clauses − target) / M | number of clauses M (the target is usually 0, so it cannot be the scale) |

So the gap is never negative, it is 0 exactly at the target, and **lower is better** whether the
problem is a maximisation or a minimisation. A mean gap of 0% means the method reached the target on
every instance it attempted.

Examples. MIS: target 50, a set of size 49: gap 2%. Max-Cut: target 2,408 on G39, a cut of 2,390:
gap 0.75% (Max-Cut papers often quote the ratio cut / target = 99.25%; mean gap = 100% − mean ratio).
LABS: target energy 100, a sequence with energy 108: gap 8%. K-SAT: 3 clauses left unsatisfied out of
M = 1,000 on a satisfiable formula: gap 0.3%.

Two caveats:

1. **Gaps of different problems are not comparable.** 1% of a cut and 1% of an energy are different
   things: compare gaps only within one table.
2. **Read it together with "At target" and "Attempted".** The mean is over the instances a method
   attempted, which are not the same for every method: a method that only attempts the easy
   instances can have a small gap.

### The median time to target

For each instance at target, the time at which each run that reached the target first reached it, and the
median over those runs; then the median over the instances. Times of QvsC's own runs are measured by
QvsC (upright); all other times are declared by the submitter or the paper (*italics*). The hardware differs
between rows. The median is taken over the instances each method reaches, which differ between
methods: compare times only together with "At target". `< 0.001` means a median of 0, below the
resolution of the submitted times (QvsC baselines round times to 0.1 ms or 1 ms). `–` means no time
was submitted, or a simulated quantum row (no time, see [Simulated quantum rows](#simulated-quantum-rows)).
Where the times come from:

| Problem | Source of the time to target of one run |
|:--|:--|
| MIS | `time_to_best_s` of `results.csv`, when the run's verified solution is the one at target |
| Max-Cut | first point at or above the target in the run's trajectory (`trajectories/<instance>.traj` or `trajectories/<instance>/run-<k>.traj`), else `time_to_best_s` |
| K-SAT | run time to the first satisfying (or optimal) assignment, as reported |
| LABS | `time_to_target_s` of the run in `results.csv` |
| Market Split | time to the first x with A x = b, as reported (`results.csv`, or the QOBLIB summary files) |

QvsC does not use a looser threshold such as "time to 99% of the target": on these instances it does
not discriminate between methods (on Max-Cut simulated annealing reaches 99% of the target on 391 of
401 instances with the best of its 10 runs, and on 368 with its first run alone, in about 0.01 s).

## Tables below the main one, common to every problem

| Table | Shown when | Content |
|:--|:--|:--|
| Robustness over the runs | a row has more than one run per instance | instances at target for the best run, the median run (at least half of the runs) and every run, with Wilson 95% intervals; mean over the attempted instances of p = runs at target / R; TTS99 for samplers ([below](#tts99-samplers-only)); interquartile range of the times to target of the successful runs |
| Time breakdown | a row reports device time or classical pre/post-processing separately | medians of QPU time, pre-processing, post-processing and total time, as declared |
| Protocol of the quantum and hybrid rows | the track has quantum or hybrid rows | platform (hardware or simulator), device, shots per run, schedule (annealing time or circuit depth), error mitigation, parameter training, classical pre- and post-processing |

## What is specific to each problem

Shown below the common tables of each track:

| Problem | Specific tables |
|:--|:--|
| MIS | how many targets of the track are proven optima; the sources of the proofs |
| Max-Cut | none: the mean gap already contains the usual cut / target ratio |
| K-SAT | the metrics of the RandCSPBench paper: score S (solved / known satisfiable among the attempted instances), residual energy (unsatisfied clauses / M on the instances *not* solved), score S by N; the shots of the QAOA hardware runs; on the QAOA hardware track, each hardware run against the noiseless simulation of the same circuit (approximation ratio and optimal shots, per device and depth p) |
| LABS | merit ratio F / F_best; scaling exponent b of the time to solution (fit TTS ∝ b^N); published scaling exponents; on the proven-optimum track, the published noiseless QAOA probabilities of an optimal shot (Shaydulin et al. 2024, N = 10–40) |
| Market Split | instances at target per range of m; for the misses, violated rows and Σ r² (the QUBO objective); runs with A x = b out of all runs; QPU time |

## Scaling with N

How the cost of reaching the target grows with the size N of the instances. One computation serves every
track: [`qvsc/scaling.py`](qvsc/scaling.py). LABS, MIS, K-SAT (the instances of Pelofske et al. 2023, the only
ones with quantum shots) and Market Split use it; for Market Split the size is the number of rows m. Max-Cut
has no curve yet.

**One curve = one family, one unit.** N grows at fixed structure: the LABS lengths, the King's graphs of
Ebadi et al., one gadget of the MIS `evil` family. Different families are never pooled in one curve, and
seconds, energy evaluations and shots are never put on the same axis or compared as numbers.

**Cost of one instance**, by the kind of data available:

| Data | Cost of the instance | Unit |
|:--|:--|:--|
| R runs of a solver | median over the runs of the cost to target; a run that missed the target counts as infinite, so the median is defined only if more than half of the runs reached it | seconds, or energy evaluations where the run logs them |
| a sampler (a quantum device, a simulated circuit): `hits` shots at target out of `shots` | S99 = ln(0.01) / ln(1 − p), p = hits / shots: the shots needed to see the target at least once with probability 0.99 (1 when p ≥ 0.99, infinite when p = 0) | shots |
| one exact value per instance (an exact probability, a published number) | the value itself | as published |

**Curve.** At each N, the median over the instances of that N, with the inclusive quartiles.

**Fit window.** The fit takes the N of a window declared in advance, in increasing order, and stops at the
first N where the median is not usable: for runs, where the median over the instances is infinite; for
samplers, where half of the instances or more have fewer than 5 shots at target (with fewer, the bootstrap
keeps drawing zero hits there). Skipping that N and fitting the larger ones would bias the exponent
downwards, so the fit stops and the table reports where (*Stopped at*). For times of classical solvers, a track can
also start the window at the first N after which every median is above a floor, because below it the clock
measures start-up and timer resolution, not search: `classical_floor` in `qvsc/scaling.py`, 10 ms and 10 times
the solver's smallest median (MIS, K-SAT, Market Split), and in Market Split also 10 times the timer resolution
that a row states (`time_resolution`: 1 s for times reported in whole seconds, 50 ms for a runner that checks
the solver every 50 ms).

**Fit.** Least squares on the points of the window, at least 5 of them:

    ln C(N) = a + N ln b        (exponential: b is the headline)
    ln C(N) = a' + k ln N       (power law: k is a check of the form)

**Intervals.** Two-level percentile bootstrap, 10,000 resamples, fixed seed (20261209): inside each N the
instances are resampled with replacement, then the runs of each instance, or its shots (the hits redrawn
from Binomial(shots, hits / shots), which is what resampling the shots gives). Exact values have no
interval. A resample in which the median of some N of the window is no longer defined is left out and
counted; when more than 5% are left out the interval is marked *unstable*, because the resamples that
remain are the lucky ones.

**Binomial check (samplers).** A maximum-likelihood logistic fit of every shot of every instance of the
window, the instances without any shot at target included: logit p(N) = a − N ln b_bin. b_bin is the
factor per unit of N by which the odds of a shot at target fall, close to the factor of S99 when p is small.
It also uses the N beyond the point where the median fit stops, so the two can differ; the tables show both.

**How to read an exponent.** It describes a finite window of N and the protocol as it was run, not an
asymptotic law: the window can move b by 0.1 (LABS: noiseless QAOA at p = 12 gives 1.36 on N = 10–26 and
1.46 on N = 28–40). A quantum protocol with a fixed annealing time or circuit depth can look flatter at
small N than its true scaling (Rønnow et al., *Defining and detecting quantum speedup*, Science (2014), doi:10.1126/science.1252319,
Sec. IV A), so such curves are
labelled *fixed protocol*. An exponent in shots and one in seconds differ by the polynomial cost of a shot
or a step, which weighs at small N.

**Where to find them.** Each LEADERBOARD.md with curves has a section "Scaling of the cost to target" (one
row per curve and window); the same curves are in `docs/data/<track>.json` (key `curves`), from which
[`scripts/make_scaling_figures.py`](scripts/make_scaling_figures.py) draws `docs/figures/<track>-scaling.svg`
(one panel per family and unit; colour = paradigm). [`notebooks/scaling.ipynb`](notebooks/scaling.ipynb)
redoes the computation by hand and checks it against `qvsc/scaling.py`. Today: LABS, MIS, K-SAT and Market
Split.

# The evaluation protocol

Decided on 2026-12-09 (QvsC v0.3). It applies to every problem and to every new submission; how the rows
already in the repository were brought under it is in [Rows that predate the protocol](#rows-that-predate-the-protocol).

## Runs per instance

A stochastic method is run R times per instance, with different declared seeds, and every run is kept:

| Kind of method | R | Notes |
|:--|--:|:--|
| Exact or deterministic (`deterministic = true`) | 1 | a multi-threaded solver such as CP-SAT is not deterministic, even when it is exact |
| Stochastic, new submission | at least 10 | fewer runs are accepted, with a warning, and the Runs column shows them |
| QvsC's own cheap stochastic baselines | 10 | |
| QvsC's own expensive stochastic baselines | 1 | KaMIS OnlineMIS (62 CPU-hours per pass), Market Split SA-QUBO and CP-SAT (about 200 each); shown as `1` |
| Quantum samplers | number of independent jobs or batches | one job of 40,000 shots is 1 run; the shots go in the budget |

A run may stop as soon as it reaches the target ("run to target or budget"), if `submission.toml` says
so: it lowers the cost and changes none of the metrics.

## Per instance, and in the main table

Over the R runs of an instance:

* **reached**: some run reaches the target (*best of R*);
* **p** = runs that reach the target / R, where R counts the runs of that instance listed in `results.csv`
  (every run is listed, failed ones included: see Failures and time-outs);
* **time to target** = median of the times to target of the runs that reach it.

The main table uses the best of the R runs: an instance is at target when some run reaches it, and its gap
is the gap of the best run. This is the convention of the published quantum results (best of the shots), so
classical and quantum rows are counted the same way. Best of R grows with R, so read the Runs column before
comparing two rows: the robustness table below the main one shows the same rows with the median run (p ≥ 0.5).

## Failures and time-outs

A run that does not reach the target within its budget is a failure: it is neither dropped nor repeated. It
counts in R and lowers p; its time is not a time to target. A crash or an out-of-memory run is a failure too.
An instance on which no run produced a solution counts as attempted and not at target, with unknown gap.
A row with an attempted instance of unknown gap shows no mean gap at all (–): a mean over the other instances
would favour the row. Such rows today: Ebadi et al. Fig. 4 (MIS) and the QvsC reruns of solvediophant and
Schroeppel–Shamir (Market Split), which give no solution on the instances they do not finish.

## TTS99 (samplers only)

A *sampler* is a method whose runs all last the same time t, declared as `sampler_run_s` (an annealing job,
a fixed number of sweeps or of circuit executions). For such a row the robustness table adds TTS99, the time
to reach the target with probability 0.99 by repeating independent runs: per instance
t · ln(0.01) / ln(1 − p), t itself when p ≥ 0.99, ∞ when p = 0, and the median over the attempted instances.
It is not shown for methods that record a time to target inside each run (local searches, exact solvers):
their time is the median time to target of the main table. No row declares `sampler_run_s` today: QvsC's
stochastic baselines record the time to target inside each run, and the published quantum rows are imported
without a time per run, so the column appears only once a submission declares it.

## Simulated quantum rows

A quantum or hybrid row states where its quantum part ran, in `platform` (`[submission.quantum]`, or the
track's `reference/quantum_protocol.toml` for published rows):

| `platform` | Meaning | Paradigm column | Time to target |
|:--|:--|:--|:--|
| `hardware` | samples or anneals from a quantum device | `quantum` / `hybrid` | as for every row |
| `simulator` | the circuit or anneal was simulated on a classical computer (state vector, MPS, ...), with or without a noise model | `quantum (simulator)` / `hybrid (simulator)` | `–` |

A simulated row is a quantum algorithm, not a quantum device: it says what the algorithm reaches on an
instance in the absence of the device's noise (or with the noise model it declares), and it is shown so
that every track has a quantum reference point, also where no device has run the instances yet. Its time
is dropped from the main table, the robustness table and the time breakdown, because it measures the
classical computer that simulates, not a quantum device: the comparable cost of a simulated row is the
number of shots, shown in the problem's own tables. The website never counts a simulated row as the best
quantum entry of a track. Everything else is the same as for any row: its certificates are checked, its
runs counted, its protocol fields shown.

Simulated rows that publish `quantum.csv` (the exact output distribution of each circuit, before sampling)
get a second table in the problem's own section, "Simulated quantum rows: probability of a shot at the
target": the probability p that one shot is at the target (median and range over the attempted instances),
the gain over a uniformly random bit string, the shots for a 99% chance of one shot at the target,
ln(0.01) / ln(1 − p), and the instances with p ≥ 0.001. These are exact values, not estimates from the runs.

**QvsC's own simulated rows.** Every track has noiseless QAOA rows run by the maintainers on the instances
with at most 26 qubits (`*-sim_qvsc-baselines` folders; code `qvsc/quantum/campaign.py`, analysis
[notebooks/quantum-sim.ipynb](notebooks/quantum-sim.ipynb)): depth 1 with angles optimised per instance,
transferred or published; the linear ramp LR-QAOA at depth 10, untrained; the published depths for LABS
(p = 12, fixed parameters of Shaydulin et al.) and Max-Cut (p = 10, published angles). Each has 10 runs of
1,000 shots per instance, drawn from the exact distribution with seed `[k, crc32(instance)]` for run k, and
each run keeps its best shot (MIS: shots that are not independent sets are discarded, not repaired;
Market Split: the smallest residual ‖A x − b‖₁, as in the QOBLIB hardware rows). On K-SAT, every
hardware run of Pelofske et al. (2023) also has a noiseless twin: the same circuit, sampled with the same
number of shots; like the hardware row it mirrors, the twin counts the best shot of all its runs. These rows
are an upper bound for the same circuits on a device, not a hardware result.

## Confidence intervals

* Mean gap and median time to target: percentile bootstrap over the instances, 10,000 resamples, fixed seed
  (20261209), so every rebuild gives the same intervals. The instances are resampled because the question is
  how the method does on instances of this kind; the variability between runs of one instance is in p.
  Above 2,000 instances (only the K-SAT rows of the RandCSPBench paper) the bootstrap is replaced by its
  large-sample limit: mean ± 1.96 sd / √k, and the order-statistic interval of the median.
* Fractions of instances at target (robustness table): Wilson score interval at 95%.
* Interquartile range of the times to target: inclusive quartiles (linear interpolation between the observed
  times, as in numpy), so it never extends beyond the fastest and slowest successful run.
* An interval needs at least two values: a row with one instance at target has none.

## Budget

`time_limit_s` is the wall-clock limit **per run**; with `runs_per_instance` it gives the total. A submission
whose limit differs between tracks states it with `time_limit_s_by_track` (for example `{ open = 600 }`,
LABS only so far); the Budget column of each track shows its own limit. Quantum and
hybrid submissions also declare the shots per run and the schedule (annealing time or circuit depth).

## Times

`results.csv` has one row per run. The time columns are the same for every problem (the columns already in
use stay valid):

| Column | Meaning | Required |
|:--|:--|:--|
| `time_to_target_s` (MIS and Max-Cut: `time_to_best_s`) | wall-clock from the start on the instance to the first solution at the target; queue excluded, everything else included | when the target is reached |
| `total_time_s` | wall-clock of the whole run | yes |
| `qpu_time_s` | time on the device (annealing and readout, or circuit execution) | quantum |
| `pre_time_s` | embedding, compilation or transpilation, parameter training on this instance | quantum and hybrid |
| `post_time_s` | repair, local search, classical decoding of the samples | if any |
| `queue_time_s` | waiting in the device queue: shown nowhere, excluded from every time | optional |

Rules:

* The main table shows only end-to-end times. A row that reports only device time has "–" there; its
  device time is in the time breakdown table.
* Parameters trained once on other instances and transferred: say so (`parameter_training = "transferred"`);
  the training time is not in `pre_time_s` but is described in `submission.toml`.
* Every time is either **measured by QvsC** (QvsC ran the code; upright) or **declared** (by the submitter or
  the paper; italics). Times measured by QvsC still come from different machines (column `cpu` of
  `results.csv` where there are several): they are not comparable between rows with different hardware.

## Machine and software of each run

Times depend on the machine, the compiler and the libraries. Since Phase B (December 2026), the rule for QvsC's
own runs of compiled baselines is the following. No published run has used the container yet: the image came
after the last campaign of compiled baselines, and the noiseless QAOA simulations of Phase C ran outside it
(Python 3.12 and numpy 2.5.5, the version of the lock, on GitHub-hosted runners; their machines are recorded on
the branch `quantum-sim-results`, see [REPRODUCE.md](REPRODUCE.md#the-container-image)).

* **The container.** The runs execute inside the image built from the [`Dockerfile`](Dockerfile): Ubuntu
  24.04 fixed by digest; compilers, cmake, GMP and Python in the Ubuntu versions of the day the image was
  built (the image lists every installed version in `/opt/qvsc/apt-packages.txt`, and the published image,
  named by digest, keeps them); every Python package fixed by version and hash ([`docker/requirements.lock`](docker/requirements.lock)). The image is published
  as `ghcr.io/qvsc-bench/qvsc`; a run names it by digest by setting `QVSC_IMAGE=name@sha256:...` before
  `python -m qvsc.env`.
* **The build.** The image contains no compiled solver. They are compiled inside the container on the
  machine that runs them ([`scripts/build_all.sh`](scripts/build_all.sh)), with the flags of the earlier
  runs. KaMIS, the LABS heuristics and two Market Split baselines use `-march=native` (solvediophant
  `-march=skylake`), so those binaries are tuned to their CPU. `build/compilers.txt` lists the compiler and
  flags of each binary.
* **`environment/<job>.json`** in the submission folder, one per job, written by `python -m qvsc.env`:
  CPU model, cores, threads per core, maximum frequency, caches, AVX flags, hypervisor, RAM, kernel,
  distribution, gcc, cmake, Python, the versions of the Python packages, the repository commit, the
  container image (if `QVSC_IMAGE` is set) and the GitHub Actions run. An optional column `env` of
  `results.csv` names, per run, the file of its job (a bare file name). CI checks that each file is a JSON
  object with the fields `schema`, `recorded_at`, `cpu`, `memory_gb`, `os`, `toolchain` and `repository`,
  and a non-empty CPU model; it does not check the other values.

What stays out of control: the CPU of a GitHub-hosted runner is assigned by GitHub (so far AMD EPYC 7763,
9V45, 9V74 and Intel Xeon 8370C, 8573C, 6975P-C), and other virtual machines may share the host. Times
measured on different CPUs are therefore not comparable to the last digit. Runs made before Phase B are
not rerun; their processor is in `submission.toml` (`hardware`, `[submission.environment] cpu`) and, where
present, in the column `cpu` of `results.csv`.

External submissions may add the same files (`python -m qvsc.env --out environment/<job>.json` on the
machine that ran them); they are optional.

## Sources: four levels

| Level | Source | Meaning |
|--:|:--|:--|
| 1 | `verified, re-run` | QvsC ran the code: values recomputed from the solutions, times measured by QvsC. Only on QvsC's own runs (`rerun_by_qvsc = true`) |
| 2 | `verified` | values recomputed from the submitted solutions; times declared |
| 3 | `published solutions, rechecked` / `published samples, rechecked` | solutions or shots published by the authors, rechecked by QvsC; times declared |
| 4 | `reported (paper)` / `reported (QOBLIB)` | values taken as published, no solution to check |

Rows of levels 3 and 4 never move a best-known value or a target.

## What a submission must contain

* **A certificate for every run.** `solutions/<instance>.sol` when R = 1, `solutions/<instance>/run-<k>.sol`
  when R > 1 (gzipped files `.sol.gz` are accepted). Values are always recomputed from these files.
* **Optimality claims** (upper bounds): as before, `exact = true` and a review by a maintainer.
* **`submission.toml`**, checked by CI ([`qvsc/protocol.py`](qvsc/protocol.py)):
  * `[submission]`: `method`, `authors`, `paradigm`, `date`, `hardware`, `time_limit_s`,
    `runs_per_instance`, `deterministic`, `code` (URL, with commit or version); optional `sampler_run_s`
    (samplers only, see TTS99); `tuning` (`none`, `literature` or `tuned`), `tuning_budget` and `parameters`,
    required on QvsC's own submissions and checked on external ones when present
    ([BASELINES.md, Tuning fields](BASELINES.md#tuning-fields));
  * `[submission.environment]`: `cpu` or `gpu` (at least one), `threads`; optional `ram_gb`, `os`, `compiler`,
    `container` (image reference with digest);
  * optional `environment/*.json` (one per job, `python -m qvsc.env`) and a column `env` in `results.csv`
    with bare file names (see "Machine and software of each run");
  * `[submission.quantum]`, for quantum and hybrid methods: `platform` (`hardware` or `simulator`, see
    [Simulated quantum rows](#simulated-quantum-rows)), `device`, `shots_per_run`, `schedule`,
    `error_mitigation`, `parameter_training` (`per-instance`, `transferred` or `none`),
    `classical_preprocessing`, `classical_postprocessing`; optional `calibration_date`, `qubits_used`, `embedding`.

[CONTRIBUTING.md](CONTRIBUTING.md) has a complete example. Published quantum and hybrid rows (folders
`reference/`) get the same quantum fields, transcribed by hand from the paper or the QOBLIB submission README
into one file per track, `problems/<track>/reference/quantum_protocol.toml` (MIS, K-SAT, Market Split), with
the `source` of each row (paper, section, README); the table "Protocol of the quantum and hybrid rows" shows it
in its last column. "not stated" means the source was read and does not say. The fields are kept apart from
the `meta.toml` files because some of those are written by import scripts. The leaderboard refuses a
published quantum or hybrid row without these fields. QvsC never fills them with its own estimates.

## Rows that predate the protocol

* No run was redone. Every run already in the repository is run 1 (seed 1) of its series.
* Exact solvers were not rerun: KaMIS branch-and-reduce, the K-SAT exhaustive search, the Max-Cut exhaustive
  enumeration, solvediophant, Schroeppel–Shamir.
* Nine more runs (seeds 2–10) were added to the cheap stochastic baselines: MIS ARW ILS and KaMIS ReduMIS,
  Max-Cut simulated annealing, tabu search and Burer–Monteiro, LABS steepest descent (seeds 5–10; seeds 1–4
  existed). Workflow: [`.github/workflows/protocol-runs.yml`](https://github.com/qvsc-bench/qvsc/blob/protocol-runs/.github/workflows/protocol-runs.yml) on the service branch `protocol-runs`; raw outputs on `protocol-results`.
* LABS memetic tabu search keeps its 4–16 runs per length. QvsC's LABS runs keep only the best sequence of each
  length: the other runs' energies and times are as logged in `results.csv`.
* KaMIS OnlineMIS and the Market Split SA-QUBO and CP-SAT baselines keep one run (see Runs per instance).
* Published rows keep their values; they get the Runs label and, for quantum and hybrid rows, the quantum fields
  (all transcribed on 2026-12-09).
