# The instances of QvsC: why these, how hard, and what they cannot show

QvsC compares quantum, hybrid and classical solvers on fixed sets of instances. A comparison is only as good
as its instances, so this page explains, for every family of every track:

* **why it is in QvsC**, by the criteria of the next section;
* **how its target is known**: an optimum proved by a QvsC exact run, by the literature or by construction,
  or only a best known value;
* **how hard it is**, in QvsC's own runs (how many targets the best classical run reaches and how fast, how
  long an exact solver takes to prove the optimum) and in the literature;
* **what it cannot show**, in the section on limits.

Where each family comes from, what was done to it and its licence are in the `instances/SOURCES.md` of its
track, which this page does not repeat: [MIS](problems/mis/instances/SOURCES.md),
[Max-Cut](problems/maxcut/instances/SOURCES.md), [K-SAT](problems/ksat/instances/SOURCES.md),
[LABS](problems/labs/instances/SOURCES.md), [Market Split](problems/marketsplit/instances/SOURCES.md).

**No number in the tables is typed by hand.** The tables between `<!-- BEGIN generated -->` and
`<!-- END generated -->` are written by [`scripts/instances_report.py`](scripts/instances_report.py) from the
leaderboard data (`docs/data/<track>.json`, which the leaderboards write with the same code as their main
tables) and from the instance indexes. The bot rewrites them with the leaderboards after every merge on
`main`, and CI fails on a pull request whose tables are out of date
(`python scripts/instances_report.py --check`). Edit the text outside the blocks, or the descriptions in the
script.

## Why these instances

Every family is in QvsC for at least one of these reasons. The tables of each track give the reasons of each
family by their tag.

<!-- BEGIN generated: criteria -->
| Tag | Criterion | What it means | Families |
|:--|:--|:--|:--|
| `same` | Same instances as a quantum experiment | the instances a published quantum or hybrid result was obtained on, so that classical solvers run on exactly what the device saw | MIS: `rydberg-udg`, `qoblib`; K-SAT: Pelofske et al. 2023; LABS: `labs` (optimum known); Market Split: QOBLIB random (m ≤ 7), QOBLIB planted (m ≥ 8) |
| `ensemble` | Same random ensemble as the quantum literature | the random families on which quantum algorithms are analysed and their parameters published (3-regular graphs and SK for QAOA, random 3-SAT and 4-SAT near the threshold) | Max-Cut: `reg3`, `sk`; K-SAT: RandCSPBench 3-SAT, RandCSPBench 3-SAT (out of distribution), RandCSPBench 4-SAT, RandCSPBench 4-SAT (out of distribution) |
| `native` | Native topology of a device | graphs that a device runs without embedding (King's lattice of neutral atoms, D-Wave Pegasus and Zephyr, IBM heavy-hex) | MIS: `rydberg-udg`; Max-Cut: `pegasus`, `zephyr`, `heavyhex`, `planted` |
| `library` | Standard classical library | the benchmark sets classical solvers are tuned and compared on, with published best values | MIS: `qoblib`, `codes`, `dimacs-comp`; Max-Cut: `gset`, `biqmac`, `mqlib`; K-SAT: RandCSPBench 3-SAT, RandCSPBench 3-SAT (out of distribution), RandCSPBench 4-SAT, RandCSPBench 4-SAT (out of distribution), SATLIB uf20-91; LABS: `labs` (optimum known), `labs` (open), `labs-skew`; Market Split: QOBLIB random (m ≤ 7), QOBLIB planted (m ≥ 8) |
| `planted` | Planted or hidden solution | a solution built into the instance, so that the target is known without trusting any solver; where the solution or its seed is also kept secret, the target cannot be fitted to published answers | Max-Cut: `planted`; Market Split: QOBLIB planted (m ≥ 8), hidden |
| `hard` | Hard by construction or by size | instances built to defeat exact solvers, or sizes beyond the reach of today's best methods | MIS: `evil`; LABS: `labs` (open); Market Split: QOBLIB planted (m ≥ 8), hidden |
<!-- END generated: criteria -->

## What these instances cannot show

These limits hold for every result of QvsC. They are not small print: read them before quoting a number.

1. **The instances of the quantum experiments are small, and many are easy for classical solvers.** An
   instance that a device ran had to fit on the device, so the families tagged `same` are small (see their
   size columns). On several of them an exact classical solver proves the optimum in milliseconds (the
   Rydberg graphs of the MIS track: see its table). A quantum row that reaches the target on such an instance
   shows that the device works, not that the instance needed it.
2. **The choice follows the hardware, so it is not a sample of the problems people need to solve.** Native
   topologies, small sizes and the families of published papers are over-represented, because that is where
   quantum results exist. Nothing here says how the methods compare on the instances of an application.
3. **Planted instances are a special distribution.** Building a known solution into an instance changes the
   instance: a planted family can be easier than random instances of the same size (the planted structure may
   be detectable), or harder by design. Results on planted instances do not carry over to random ones, or
   back.
4. **On open families the target is a best known value, not an optimum.** "At target" there means "as good as
   the best result known", and a better value would be a new record. The column "Target known as" counts, for
   each family, the instances whose target is a proven optimum and those whose target is not.
5. **QvsC does not re-run anything on RandCSPBench.** The K-SAT rows on the RandCSPBench sets are those
   published by the paper (Skenderi et al. 2026), shown as reported; QvsC's own runs cover only the small sets
   of Pelofske et al. and SATLIB.
6. **No instance comes from an industrial application.** All families are random, crafted, planted or taken
   from benchmark libraries. Some QOBLIB MIS graphs come from public network collections, but none carries the
   data and constraints of a real use case.
7. **Some sizes are capped by file size, not by hardness.** The SK instances of Max-Cut stop at 2,000 vertices
   because a complete graph has n(n − 1)/2 edges.
8. **"How hard" means: for the solvers and budgets of QvsC.** The best classical run of QvsC is a reference
   with a stated budget (see [BASELINES.md](BASELINES.md)), not the best a classical computer can do; where a
   published classical row reaches more targets, the tables show it next to ours.

## How to read the tables

Each track has three tables.

* **What is in it.** Instances, size range, how the target is known (counts per kind), what the family is and
  why it is here, and its criteria. Indented rows (↳) are parts of the family above them (one source of the
  Rydberg graphs, one EVIL gadget).
* **How hard it is.** Numbers of the main table of the track's `LEADERBOARD.md`, restricted to the family:
  * *Best classical run of QvsC*: the first classical row whose times QvsC measured (source *verified, re-run*),
    ranked as in the main table (most instances at target, then smallest gap, then shortest time); instances
    where the best of its R runs reaches the target / instances of the family with a known target, and the
    median over those instances of the time to target (`< 0.001 s`: below the timer resolution).
  * *QvsC classical rows at every target*: how many of the classical rows that QvsC ran reach the target on
    every instance of the family.
  * *Optimum proved by a QvsC exact run*: instances whose optimum a QvsC exact solver proved (KaMIS
    branch-and-reduce, CP-SAT, exhaustive search) / instances of the family, the median and largest time of
    the fastest proof of each instance, then, for each solver, how many it proved and its largest time. A run
    stopped by its time limit proves nothing. Proving is a separate step only for the optimisation problems.
  * *Best published classical row*: the first classical row that QvsC did not run (published values, or
    recomputed from published solutions), on other hardware and budgets.
  * *Quantum and hybrid rows*: how many rows ran on a device (quantum or hybrid) or on a simulator, and the
    one with most instances at target: at target / attempted.
* **Indicators from the literature**, where they exist: clause density against the thresholds for K-SAT, m
  and n for Market Split, the hardness parameter and published exponents for the MIS graphs of neutral-atom
  devices, published exponents for LABS.

Hardness at a single size says little about growth with size: the scaling curves are in each track's
`LEADERBOARD.md` (section "Scaling of the cost to target", LABS and MIS) and in
[METRICS.md](METRICS.md#scaling-with-n).

## MIS

[README](problems/mis/README.md) · [leaderboard](problems/mis/LEADERBOARD.md) ·
[sources](problems/mis/instances/SOURCES.md)

<!-- BEGIN generated: mis -->
#### What is in it

| Family | Instances | Size (vertices) | Target known as | What it is, why it is here | Criteria |
|:--|--:|--:|:--|:--|:--|
| `rydberg-udg` | 256 | 7 – 289 | 256 optimum proved by a QvsC exact run | Unit-disk graphs that neutral-atom devices ran in published experiments (one row per publication below). | `same`, `native` |
| ↳ `ebadi22-*` | 187 | 20 – 289 | 187 optimum proved by a QvsC exact run | Ebadi et al., Science 2022: King's-lattice graphs with 80% of the sites filled, up to 289 atoms. | `same`, `native` |
| ↳ `qredumis-*` | 39 | 7 – 231 | 39 optimum proved by a QvsC exact run | Schuetz et al. 2026 (qReduMIS), QuEra Aquila: graphs of the same kind. | `same`, `native` |
| ↳ `aquila137-*` | 4 | 137 | 4 optimum proved by a QvsC exact run | Four 137-vertex graphs run on QuEra Aquila by Perseguers (2025) and Schuetz et al. (2026), three of them from Finžgar et al. (2024); they span the hardness parameter HP (indicators below). | `same`, `native` |
| ↳ `juelich25-*` | 17 | 11 – 102 | 17 optimum proved by a QvsC exact run | Rava et al. 2025: graphs run on QuEra Aquila and Pasqal Fresnel. | `same`, `native` |
| ↳ `pelofske26-*` | 9 | 128 – 243 | 9 optimum proved by a QvsC exact run | Pelofske 2026: unit-disk graphs run on QuEra Aquila and, minor-embedded, on D-Wave Advantage2. | `same`, `native` |
| `qoblib` | 50 | 17 – 4,000 | 40 optimum from QOBLIB; 10 best known | The MIS problem of QOBLIB (DIMACS, BHOSLIB, network, Steiner and coding-theory graphs), the library where quantum and hybrid results are collected. | `same`, `library` |
| `evil` | 85 | 50 – 750 | 85 optimum by construction | EVIL graphs of Szabó and Zaválnij: copies of small gadgets, built to be very hard for exact clique search (complemented into MIS). Optimum known by construction. | `hard` |
| ↳ gadget `chv12` | 11 | 60 – 720 | 11 optimum by construction |  | `hard` |
| ↳ gadget `myc5` | 13 | 60 – 700 | 13 optimum by construction |  | `hard` |
| ↳ gadget `myc11` | 12 | 55 – 660 | 12 optimum by construction |  | `hard` |
| ↳ gadget `myc23` | 10 | 69 – 690 | 10 optimum by construction |  | `hard` |
| ↳ gadget `s3m25` | 11 | 50 – 750 | 11 optimum by construction |  | `hard` |
| ↳ gadget `g136` | 4 | 60 – 120 | 4 optimum by construction |  | `hard` |
| ↳ gadget `g150` | 3 | 60 – 100 | 3 optimum by construction |  | `hard` |
| ↳ gadget `g32559` | 3 | 66 – 110 | 3 optimum by construction |  | `hard` |
| ↳ gadget `g32565` | 3 | 66 – 110 | 3 optimum by construction |  | `hard` |
| ↳ gadget `g33896` | 4 | 72 – 126 | 4 optimum by construction |  | `hard` |
| ↳ gadget `g33918` | 4 | 72 – 126 | 4 optimum by construction |  | `hard` |
| ↳ gadget `g33920` | 3 | 76 – 114 | 3 optimum by construction |  | `hard` |
| ↳ gadget `g50634` | 4 | 60 – 120 | 4 optimum by construction |  | `hard` |
| `codes` | 4 | 64 – 128 | 4 optimum proved by a QvsC exact run | Single-error-correcting code graphs (OEIS A265032), from the quantum benchmark set of Marino, Buffoni and Zavalnij (2026). | `library` |
| `dimacs-comp` | 4 | 64 – 120 | 4 optimum proved by a QvsC exact run | Complements of DIMACS clique graphs, from the same set. | `library` |

#### How hard it is

| Family | Best classical run of QvsC: at target · median time to target | QvsC classical rows at every target | Optimum proved by a QvsC exact run: instances, time | Best published classical row: at target | Quantum and hybrid rows: at target / attempted |
|:--|:--|--:|:--|:--|:--|
| `rydberg-udg` | KaMIS branch-and-reduce (exact): 256/256 · < 0.001 s | 4 of 6 | 256/256: median 0.002 s, max 0.008 s; KaMIS branch-and-reduce 256, max 0.008 s; OR-Tools CP-SAT 256, max 0.02 s | – | 8 quantum hardware, best 90/115; 6 hybrid, best 112/115; 2 simulated, best 10/11 |
| ↳ `ebadi22-*` | KaMIS branch-and-reduce (exact): 187/187 · < 0.001 s | 4 of 6 | 187/187: median 0.002 s, max 0.004 s; KaMIS branch-and-reduce 187, max 0.004 s; OR-Tools CP-SAT 187, max 0.017 s | – | 1 quantum hardware, best 90/115; 2 hybrid, best 112/115; 2 simulated, best 2/3 |
| ↳ `qredumis-*` | KaMIS branch-and-reduce (exact): 39/39 · < 0.001 s | 5 of 6 | 39/39: median 0.002 s, max 0.008 s; KaMIS branch-and-reduce 39, max 0.008 s; OR-Tools CP-SAT 39, max 0.013 s | – | 1 quantum hardware, best 19/39; 2 hybrid, best 39/39; 2 simulated, best 3/3 |
| ↳ `aquila137-*` | KaMIS branch-and-reduce (exact): 4/4 · < 0.001 s | 5 of 6 | 4/4: median 0.002 s, max 0.002 s; KaMIS branch-and-reduce 4, max 0.002 s; OR-Tools CP-SAT 4, max 0.01 s | – | 1 quantum hardware, best 0/4; 4 hybrid, best 4/4 |
| ↳ `juelich25-*` | ARW iterated local search: 17/17 · < 0.001 s | 5 of 6 | 17/17: median 0.002 s, max 0.002 s; KaMIS branch-and-reduce 17, max 0.002 s; OR-Tools CP-SAT 17, max 0.008 s | – | 4 quantum hardware, best 12/14; 2 simulated, best 5/5 |
| ↳ `pelofske26-*` | KaMIS branch-and-reduce (exact): 9/9 · < 0.001 s | 4 of 6 | 9/9: median 0.002 s, max 0.003 s; KaMIS branch-and-reduce 9, max 0.003 s; OR-Tools CP-SAT 9, max 0.02 s | – | 2 quantum hardware, best 9/9 |
| `qoblib` | ARW iterated local search: 45/50 · 0.0001 s | 0 of 6 | 32/50: median 0.0095 s, max 1,032 s; KaMIS branch-and-reduce 32, max 1,032 s; OR-Tools CP-SAT 31, max 4.07 s | Cooperative parallel ILS (Kipu Quantum, classical): 48/50, *published solutions, rechecked* | 11 hybrid, best 17/26; 6 simulated, best 7/8 |
| `evil` | ARW iterated local search: 85/85 · < 0.001 s | 2 of 6 | 68/85: median 0.014 s, max 17.1 s; KaMIS branch-and-reduce 58, max 3,414 s; OR-Tools CP-SAT 68, max 17.1 s | – | none |
| ↳ gadget `chv12` | ARW iterated local search: 11/11 · < 0.001 s | 5 of 6 | 8/11: median 0.0175 s, max 12.8 s; KaMIS branch-and-reduce 6, max 3.9 s; OR-Tools CP-SAT 8, max 12.8 s | – | none |
| ↳ gadget `myc5` | ARW iterated local search: 13/13 · 0.0001 s | 5 of 6 | 11/13: median 0.167 s, max 17.1 s; KaMIS branch-and-reduce 9, max 737 s; OR-Tools CP-SAT 11, max 17.1 s | – | none |
| ↳ gadget `myc11` | ARW iterated local search: 12/12 · < 0.001 s | 5 of 6 | 7/12: median 0.021 s, max 1.75 s; KaMIS branch-and-reduce 5, max 263 s; OR-Tools CP-SAT 7, max 1.75 s | – | none |
| ↳ gadget `myc23` | ARW iterated local search: 10/10 · < 0.001 s | 6 of 6 | 8/10: median 0.0305 s, max 7.37 s; KaMIS branch-and-reduce 4, max 22.1 s; OR-Tools CP-SAT 8, max 7.37 s | – | none |
| ↳ gadget `s3m25` | ARW iterated local search: 11/11 · < 0.001 s | 3 of 6 | 6/11: median 0.0275 s, max 0.211 s; KaMIS branch-and-reduce 6, max 3,414 s; OR-Tools CP-SAT 6, max 0.211 s | – | none |
| ↳ gadget `g136` | ARW iterated local search: 4/4 · < 0.001 s | 6 of 6 | 4/4: median 0.002 s, max 0.002 s; KaMIS branch-and-reduce 4, max 0.002 s; OR-Tools CP-SAT 4, max 0.009 s | – | none |
| ↳ gadget `g150` | ARW iterated local search: 3/3 · < 0.001 s | 6 of 6 | 3/3: median 0.002 s, max 0.002 s; KaMIS branch-and-reduce 3, max 0.002 s; OR-Tools CP-SAT 3, max 0.008 s | – | none |
| ↳ gadget `g32559` | ARW iterated local search: 3/3 · < 0.001 s | 6 of 6 | 3/3: median 0.002 s, max 0.004 s; KaMIS branch-and-reduce 3, max 0.004 s; OR-Tools CP-SAT 3, max 0.011 s | – | none |
| ↳ gadget `g32565` | ARW iterated local search: 3/3 · < 0.001 s | 6 of 6 | 3/3: median 0.002 s, max 0.002 s; KaMIS branch-and-reduce 3, max 0.002 s; OR-Tools CP-SAT 3, max 0.008 s | – | none |
| ↳ gadget `g33896` | ARW iterated local search: 4/4 · < 0.001 s | 5 of 6 | 4/4: median 0.014 s, max 0.015 s; KaMIS branch-and-reduce 4, max 0.035 s; OR-Tools CP-SAT 4, max 0.015 s | – | none |
| ↳ gadget `g33918` | ARW iterated local search: 4/4 · 0.000025 s | 5 of 6 | 4/4: median 0.0155 s, max 0.024 s; KaMIS branch-and-reduce 4, max 0.074 s; OR-Tools CP-SAT 4, max 0.024 s | – | none |
| ↳ gadget `g33920` | ARW iterated local search: 3/3 · < 0.001 s | 4 of 6 | 3/3: median 0.012 s, max 0.014 s; KaMIS branch-and-reduce 3, max 0.015 s; OR-Tools CP-SAT 3, max 0.014 s | – | none |
| ↳ gadget `g50634` | ARW iterated local search: 4/4 · < 0.001 s | 5 of 6 | 4/4: median 0.002 s, max 0.002 s; KaMIS branch-and-reduce 4, max 0.002 s; OR-Tools CP-SAT 4, max 0.009 s | – | none |
| `codes` | ARW iterated local search: 4/4 · < 0.001 s | 5 of 6 | 4/4: median 0.003 s, max 0.003 s; KaMIS branch-and-reduce 4, max 0.003 s; OR-Tools CP-SAT 4, max 0.021 s | – | none |
| `dimacs-comp` | ARW iterated local search: 4/4 · < 0.001 s | 6 of 6 | 4/4: median 0.0125 s, max 0.018 s; KaMIS branch-and-reduce 4, max 8.94 s; OR-Tools CP-SAT 4, max 0.018 s | – | none |

#### Indicators from the literature

Hardness parameter of Ebadi et al. (2022), HP = D_(|MIS|−1) / (|MIS| · D_|MIS|), with D_k the number of independent sets of size k. It is given only where a publication gives it for a graph of QvsC: the four `aquila137` graphs carry it in their names in the qReduMIS repository, and Perseguers (2025, Introduction) gives HP ≈ 1.4, 14, 126 and 1435 for them. Ebadi et al. plot it for their graphs, but those values are not transcribed here, and QvsC does not compute it.

| Graph | Vertices | MIS size | HP in the name |
|:--|--:|--:|--:|
| `aquila137-hp1.478` | 137 | 45 | 1.478 |
| `aquila137-hp14.12` | 137 | 47 | 14.12 |
| `aquila137-hp125` | 137 | 46 | 125 |
| `aquila137-hp1435` | 137 | 45 | 1,435 |

Exponents published for classical solvers on the same kind of graphs (King's lattice, 80% filling), reported, not re-run:

| Method | b (cost ∝ bᴺ) | Unit | Lengths | Source |
|:--|--:|:--|:--|:--|
| Branch and bound (CPLEX), MIS as an integer program | 1.0031 | process time, CPU seconds | hundreds to thousands of vertices (the text gives no exact range); 1,000 random graphs per N | [Sec. IV.1; Fig. 4(b)](https://arxiv.org/abs/2307.09442) |
| Simulated annealing (geometric cooling schedule with frequent restarts) | 1.0089 | seconds to 99% success (TTS99) | hundreds of vertices (the paper: L ≤ 25, about 500 vertices at 80% filling); 1,000 random graphs per N | [Sec. IV.1; Fig. 5](https://arxiv.org/abs/2307.09442) |
<!-- END generated: mis -->

Reading the MIS tables:

* On every Rydberg graph an exact solver proves the optimum in milliseconds, and most classical rows of QvsC
  reach every target. These graphs measure what the devices can do; they do not hold a classical difficulty
  (limit 1).
* "Hard by construction" depends on the solver. On the larger EVIL graphs KaMIS branch-and-reduce is slow or
  stops at its time limit, CP-SAT proves most of the optima quickly, and the local search ARW reaches every
  target. The scaling of branch-and-reduce on the EVIL gadgets is in the curves of the
  [leaderboard](problems/mis/LEADERBOARD.md).
* QOBLIB is the MIS family where the classical runs of QvsC miss targets and where most hybrid results are;
  there the published classical rows are the reference to read.

## Max-Cut

[README](problems/maxcut/README.md) · [leaderboard](problems/maxcut/LEADERBOARD.md) ·
[sources](problems/maxcut/instances/SOURCES.md)

<!-- BEGIN generated: maxcut -->
#### What is in it

| Family | Instances | Size (vertices) | Target known as | What it is, why it is here | Criteria |
|:--|--:|--:|:--|:--|:--|
| `gset` | 71 | 800 – 20,000 | 37 literature value, not reached here; 34 best known | G-set (Helmberg and Ye): the reference set of Max-Cut heuristics, best values from the papers. | `library` |
| `biqmac` | 178 | 60 – 400 | 166 best known; 9 literature value, not reached here; 3 optimum proved by a QvsC exact run | Max-Cut part of the Biq Mac library (Wiegele 2007). The library lists optimal values: QvsC uses them as targets but does not count them as proven. | `library` |
| `mqlib` | 34 | 125 – 3,375 | 21 best known; 12 literature value, not reached here; 1 optimum proved by a QvsC exact run | The other Max-Cut instances of the MQLib standard library: DIMACS tori and 3D spin glasses. | `library` |
| `pegasus` | 12 | 40 – 5,640 | 10 best known; 2 optimum proved by a QvsC exact run | D-Wave Pegasus graphs up to the Advantage size, random ±1 weights. | `native` |
| `zephyr` | 10 | 160 – 4,800 | 10 best known | D-Wave Zephyr graphs up to the Advantage2 size, random ±1 weights. | `native` |
| `heavyhex` | 18 | 19 – 547 | 16 optimum proved by a QvsC exact run; 2 best known | IBM heavy-hex coupling maps, random ±1 weights. Planar, so Max-Cut on them is solvable in polynomial time: here because IBM hardware runs them natively, not because they are hard. | `native` |
| `reg3` | 30 | 20 – 10,000 | 16 best known; 14 optimum proved by a QvsC exact run | Random 3-regular graphs, unit weights: the family of the published fixed QAOA angles. | `ensemble` |
| `sk` | 20 | 20 – 2,000 | 14 best known; 6 optimum proved by a QvsC exact run | Sherrington–Kirkpatrick: complete graphs, random ±1 weights; stops at 2,000 vertices because the number of edges grows as n². | `ensemble` |
| `planted` | 28 | 32 – 5,640 | 28 optimum by construction (planted) | Frustrated loops on hardware graphs (Hen et al. 2015) and integer Wishart instances on complete graphs (after Hamze et al. 2020): the optimum is known by construction and the seeds are secret. | `planted`, `native` |

#### How hard it is

| Family | Best classical run of QvsC: at target · median time to target | QvsC classical rows at every target | Optimum proved by a QvsC exact run: instances, time | Best published classical row: at target | Quantum and hybrid rows: at target / attempted |
|:--|:--|--:|:--|:--|:--|
| `gset` | Simulated annealing: 33/71 · 1.92 s | 0 of 4 | 0/71 | MOH, multiple search operator heuristic (Ma & Hao): 57/71, *reported (paper)* | none |
| `biqmac` | Burer-Monteiro SDP + rounding: 163/178 · 0.00323 s | 0 of 5 | 3/178: median 0.986 s, max 8.42 s (OR-Tools CP-SAT) | Lantern: 148/178, *verified* | none |
| `mqlib` | Simulated annealing: 20/34 · 0.545 s | 0 of 5 | 1/34: median 6.54 s, max 6.54 s (OR-Tools CP-SAT) | MOH, multiple search operator heuristic (Ma & Hao): 20/34, *reported (paper)* | none |
| `pegasus` | Simulated annealing: 12/12 · 0.901 s | 1 of 5 | 2/12: median 0.0885 s, max 0.11 s (OR-Tools CP-SAT) | Lantern: 4/12, *verified* | none |
| `zephyr` | Simulated annealing: 10/10 · 1.4 s | 1 of 5 | 0/10 | – | none |
| `heavyhex` | Tabu search (1-flip): 18/18 · 0.000274 s | 3 of 6 | 16/18: median 0.019 s, max 0.082 s; Exhaustive enumeration 2, max 0.00119 s; OR-Tools CP-SAT 16, max 0.082 s | Lantern: 12/18, *verified* | 2 simulated, best 2/2 |
| `reg3` | Simulated annealing: 30/30 · 0.183 s | 1 of 6 | 14/30: median 0.015 s, max 7.56 s; Exhaustive enumeration 6, max 4.45 s; OR-Tools CP-SAT 14, max 7.56 s | Lantern: 12/30, *verified* | 2 simulated, best 3/3 |
| `sk` | Simulated annealing: 20/20 · 0.00272 s | 1 of 6 | 6/20: median 27.9 s, max 74.3 s; Exhaustive enumeration 6, max 74.3 s; OR-Tools CP-SAT 3, max 0.55 s | Lantern: 12/20, *verified* | 2 simulated, best 3/3 |
| `planted` | Simulated annealing: 17/28 · 0.114 s | 0 of 6 | 4/28: median 88.5 s, max 206 s; Exhaustive enumeration 2, max 206 s; OR-Tools CP-SAT 2, max 0.022 s | ParityCut: 25/28, *verified* | none |
<!-- END generated: maxcut -->

Reading the Max-Cut tables:

* On G-set the best published heuristics reach many targets that the short runs of QvsC miss (budgets in
  [BASELINES.md](BASELINES.md)): for its hardness, read the column of published rows. On Biq Mac and MQLib the
  runs of QvsC reach as many targets as the best published row, or more.
* The planted family has targets that no classical run of QvsC reaches, although they are known exactly.
* Heavy-hex graphs are planar, so their Max-Cut is polynomial: they test hardware, not hardness.

## K-SAT

[README](problems/ksat/README.md) · [leaderboard](problems/ksat/LEADERBOARD.md) ·
[sources](problems/ksat/instances/SOURCES.md)

<!-- BEGIN generated: ksat -->
#### What is in it

| Family | Instances | Size (variables) | Target known as | What it is, why it is here | Criteria |
|:--|--:|--:|:--|:--|:--|
| RandCSPBench 3-SAT | 42,000 | 16 – 256; α = 3.0 – 5.0 | 28,656 satisfiable: solution reported by the paper; 13,344 satisfiability not proven | The test set of the RandCSPBench paper (Skenderi et al. 2026): random 3-SAT across the satisfiability threshold. No QvsC run: the rows are those of the paper. | `ensemble`, `library` |
| RandCSPBench 3-SAT (out of distribution) | 16,800 | 512 – 1,024; α = 3.0 – 5.0 | 10,480 satisfiable: solution reported by the paper; 6,320 satisfiability not proven | The same, at larger N. | `ensemble`, `library` |
| RandCSPBench 4-SAT | 21,000 | 16 – 256; α = 8.0 – 10.0 | 19,806 satisfiable: solution reported by the paper; 1,194 satisfiability not proven | Random 4-SAT across its threshold, test set of the same paper. | `ensemble`, `library` |
| RandCSPBench 4-SAT (out of distribution) | 8,400 | 512 – 1,024; α = 8.0 – 10.0 | 7,799 satisfiable: solution reported by the paper; 601 satisfiability not proven | The same, at larger N. | `ensemble`, `library` |
| Pelofske et al. 2023 | 17 | 6 – 22; α = 4.0 | 17 optimum proved by exhaustive search (QvsC run) | The random MAX 3-SAT instances on which Pelofske et al. ran high-depth QAOA on IonQ and Quantinuum devices (one per N, clause density 4). | `same` |
| SATLIB uf20-91 | 1,000 | 20; α = 4.55 | 1,000 optimum proved by exhaustive search (QvsC run) | The classical small random 3-SAT set (all satisfiable), also used in HamLib. | `library` |

#### How hard it is

| Family | Best classical run of QvsC: at target · median time to target | QvsC classical rows at every target | Optimum proved by a QvsC exact run: instances, time | Best published classical row: at target | Quantum and hybrid rows: at target / attempted |
|:--|:--|--:|:--|:--|:--|
| RandCSPBench 3-SAT | no QvsC run | – | – | Focused Metropolis Search (FMS), 10× budget: 28,656/28,656, *reported (paper)* | none |
| RandCSPBench 3-SAT (out of distribution) | no QvsC run | – | – | Focused Metropolis Search (FMS), 10× budget: 10,479/10,480, *reported (paper)* | none |
| RandCSPBench 4-SAT | no QvsC run | – | – | Focused Metropolis Search (FMS), 10× budget: 18,859/19,806, *reported (paper)* | none |
| RandCSPBench 4-SAT (out of distribution) | no QvsC run | – | – | Focused Metropolis Search (FMS), 10× budget: 7,798/7,799, *reported (paper)* | none |
| Pelofske et al. 2023 | Exhaustive search (Gray code): 17/17 · 0.000062 s | 1 of 1 | 17/17: median 0.000374 s (Exhaustive search) | – | 4 quantum hardware, best 14/17; 4 simulated, best 17/17 |
| SATLIB uf20-91 | Exhaustive search (Gray code): 1,000/1,000 · 0.00788 s | 1 of 1 | 1,000/1,000: median 0.0222 s (Exhaustive search) | – | 2 simulated, best 1,000/1,000 |

#### Indicators from the literature

| Family | K | α range | Thresholds quoted by RandCSPBench | Instances with α ≥ α_s | Instances with a known target |
|:--|--:|:--|:--|--:|--:|
| RandCSPBench 3-SAT | 3 | 3.0 – 5.0 | α_d = α_c = 3.86, α_s = 4.267 | 16,000 (38%) | 28,656 (68%) |
| RandCSPBench 3-SAT (out of distribution) | 3 | 3.0 – 5.0 | α_d = α_c = 3.86, α_s = 4.267 | 6,400 (38%) | 10,480 (62%) |
| RandCSPBench 4-SAT | 4 | 8.0 – 10.0 | α_d = 9.38, α_c = 9.547, α_s = 9.931 | 1,000 (5%) | 19,806 (94%) |
| RandCSPBench 4-SAT (out of distribution) | 4 | 8.0 – 10.0 | α_d = 9.38, α_c = 9.547, α_s = 9.931 | 400 (5%) | 7,799 (93%) |
| Pelofske et al. 2023 | 3 | 4.0 | α_d = α_c = 3.86, α_s = 4.267 | 0 (0%) | 17 (100%) |
| SATLIB uf20-91 | 3 | 4.55 | α_d = α_c = 3.86, α_s = 4.267 | 1,000 (100%) | 1,000 (100%) |
<!-- END generated: ksat -->

Reading the K-SAT tables:

* On RandCSPBench a target exists only where a method of the paper satisfied the formula. Most of the other
  instances lie at or above the threshold α_s and are probably unsatisfiable, but that is not proven, so they
  have no target (and QvsC runs nothing there: limit 5).
* The sets of Pelofske et al. and SATLIB are small enough for exhaustive search, which proves every optimum:
  they show what a device returns, not where classical methods struggle.

## LABS

[README](problems/labs/README.md) · [leaderboard](problems/labs/LEADERBOARD.md) ·
[sources](problems/labs/instances/SOURCES.md)

<!-- BEGIN generated: labs -->
#### What is in it

| Family | Instances | Size (length N) | Target known as | What it is, why it is here | Criteria |
|:--|--:|--:|:--|:--|:--|
| `labs` (optimum known) | 64 | 3 – 66 | 64 optimum from the literature | One instance per length; the lengths whose optimum is proven (Packebusch and Mertens 2016). Most published quantum LABS results are at these lengths. | `same`, `library` |
| `labs` (open) | 62 | 67 – 128 | 62 best known (published record) | Lengths beyond the proven optima: the target is the best published sequence. | `library`, `hard` |
| `labs-skew` | 63 | 3 – 127 | 59 optimum from the literature (among skew-symmetric sequences); 4 best known (published record) | Skew-symmetric sequences (odd N only): about half the free bits, so solvers reach larger N; the target is the best sequence among them. | `library` |

#### How hard it is

| Family | Best classical run of QvsC: at target · median time to target | QvsC classical rows at every target | Optimum proved by a QvsC exact run: instances, time | Best published classical row: at target | Quantum and hybrid rows: at target / attempted |
|:--|:--|--:|:--|:--|:--|
| `labs` (optimum known) | Memetic tabu search: 64/64 · 0.193 s | 1 of 2 | no QvsC exact solver: the optima are those of the literature | Foldtrail: 63/64, *verified* | 2 simulated, best 17/17 |
| `labs` (open) | Memetic tabu search: 2/62 · 417 s | 0 of 1 | no QvsC exact solver: the optima are those of the literature | Foldtrail: 16/62, *verified* | none |
| `labs-skew` | Memetic tabu search (skew-symmetric subspace): 56/63 · 0.171 s | 0 of 1 | no QvsC exact solver: the optima are those of the literature | Foldtrail: 63/63, *verified* | none |

#### Indicators from the literature

Exponents published for classical LABS solvers, reported, not re-run (QvsC's own fits: [LEADERBOARD.md](problems/labs/LEADERBOARD.md), "Scaling of the cost to target"). The number of optimal sequences per length, another indicator of the literature, is not transcribed in QvsC.

| Method | b (cost ∝ bᴺ) | Unit | Lengths | Source |
|:--|--:|:--|:--|:--|
| lMAts (memetic tabu search of Gallardo, Cotta & Fernández, instrumented), odd N | 1.3421 | energy evaluations | odd N in {13, 21, 27, 41, 43, 45, 51, 57, 71, 77, 83, 87} (single canonic optimum, the hardest odd N); every run reached the optimum within 10 h only up to N = 57 | [Eqs. 22, 24, 25; Fig. 8; Table 3a](https://arxiv.org/pdf/1406.5301v6) |
| lMAts (memetic tabu search of Gallardo, Cotta & Fernández, instrumented), even N | 1.3464 | energy evaluations | even N in {20, 24, ..., 86} (26 lengths with a single pair of canonic optima); every run reached the optimum within 10 h only up to N = 64 | [Eqs. 23, 24, 25; Fig. 8; Table 3b](https://arxiv.org/pdf/1406.5301v6) |
| lssOrel_8 (self-avoiding walk segments), skew-symmetric sequences | 1.1435 | energy evaluations | odd N 71–127, hardest skew-symmetric instances (Eq. 27) | [Eqs. 27, 31; Fig. 9; abstract](https://arxiv.org/pdf/1406.5301v6) |
| Memetic tabu search, run by Cadavid et al. as the classical reference of QE-MTS | 1.37 | energy evaluations | every N 27–37; the paper notes that extending the fit beyond N = 37 lowers the base to 1.34 | [Table 1; Sec. III.1](https://arxiv.org/abs/2511.04553) |
| Isolated four-spin subsystems with exact enumeration (IsoSubsys_MS, n = 4) | 1.333 | energy evaluations | every N 27–60 | [Table II; abstract](https://arxiv.org/abs/2610.14361) |
| Isolated four-spin subsystems with exact enumeration (IsoSubsys_MS, n = 4), on N = 28–40 | 1.433 | energy evaluations | every N 28–40 | [Table II](https://arxiv.org/abs/2610.14361) |
<!-- END generated: labs -->

Reading the LABS tables:

* LABS has one instance per length, so its hardness is a function of N: the curves and exponents of the
  [leaderboard](problems/labs/LEADERBOARD.md) say more than any single length.
* Beyond the proven optima the memetic tabu search of QvsC reaches only a few published records within its
  budget: those records come from very long campaigns of specialised solvers (see [BASELINES.md](BASELINES.md)).

## Market Split

[README](problems/marketsplit/README.md) · [leaderboard](problems/marketsplit/LEADERBOARD.md) ·
[sources](problems/marketsplit/instances/SOURCES.md)

<!-- BEGIN generated: marketsplit -->
#### What is in it

| Family | Instances | Size (rows m) | Target known as | What it is, why it is here | Criteria |
|:--|--:|--:|:--|:--|:--|
| QOBLIB random (m ≤ 7) | 60 | 3 – 7 (n = 20 – 60) | 60 found by solvers | Cornuéjols–Dawande instances of QOBLIB problem 01, n = 10(m − 1) columns; the library has quantum and hybrid submissions on them. | `same`, `library` |
| QOBLIB planted (m ≥ 8) | 96 | 8 – 15 (n = 70 – 140) | 55 planted, also found by solvers; 41 planted only | Instances generated around a planted 0/1 vector, published with the instances. | `same`, `library`, `planted`, `hard` |
| hidden | 72 | 10 – 15 (n = 90 – 140) | 72 planted, secret | Generated by QvsC with the QOBLIB generator from a secret seed; only the hash of each planted solution is published. | `planted`, `hard` |

#### How hard it is

| Family | Best classical run of QvsC: at target · median time to target | QvsC classical rows at every target | Optimum proved by a QvsC exact run: instances, time | Best published classical row: at target | Quantum and hybrid rows: at target / attempted |
|:--|:--|--:|:--|:--|:--|
| QOBLIB random (m ≤ 7) | solvediophant (BKZ-40 + enumeration), QvsC rerun: 60/60 · 0.052 s | 2 of 4 | not applicable: a solution of A x = b is its own proof | Gurobi 11 (binary linear program): 60/60, *reported (QOBLIB)* | 2 hybrid, best 4/4; 2 simulated, best 0/12 |
| QOBLIB planted (m ≥ 8) | solvediophant (BKZ-40 + enumeration), QvsC rerun: 42/96 · 14.8 s | 0 of 4 | not applicable: a solution of A x = b is its own proof | solvediophant (BKZ-40 + enumeration): 55/96, *published solutions, rechecked* | 2 hybrid, best 12/12 |
| hidden | solvediophant (BKZ-40 + enumeration), QvsC rerun: 19/72 · 90.9 s | 0 of 4 | not applicable: a solution of A x = b is its own proof | OddWeave: 30/72, *verified* | none |

#### Indicators from the literature

| m | n = 10(m − 1) | D | QOBLIB: solution found by solvers | QOBLIB: planted only | hidden |
|--:|--:|:--|--:|--:|--:|
| 3 | 20 | 50, 100, 200 | 12 | 0 | 0 |
| 4 | 30 | 50, 100, 200 | 12 | 0 | 0 |
| 5 | 40 | 50, 100, 200 | 12 | 0 | 0 |
| 6 | 50 | 50, 100, 200 | 12 | 0 | 0 |
| 7 | 60 | 50, 100, 200 | 12 | 0 | 0 |
| 8 | 70 | 50, 100, 200 | 12 | 0 | 0 |
| 9 | 80 | 50, 100, 200 | 12 | 0 | 0 |
| 10 | 90 | 50, 100, 200 | 12 | 0 | 12 |
| 11 | 100 | 50, 100, 200 | 12 | 0 | 12 |
| 12 | 110 | 50, 100, 200 | 7 | 5 | 12 |
| 13 | 120 | 50, 100, 200 | 0 | 12 | 12 |
| 14 | 130 | 50, 100, 200 | 0 | 12 | 12 |
| 15 | 140 | 50, 100, 200 | 0 | 12 | 12 |
<!-- END generated: marketsplit -->

Reading the Market Split tables:

* Hardness grows with m. The lattice method that QvsC re-ran reaches every target for small m and a minority of
  the planted and hidden ones at large m; for the instances listed as "planted only", QOBLIB has no solution
  found by a solver.
* The QOBLIB planted vectors are published with the instances, so only the hidden family protects its targets
  from being looked up.
