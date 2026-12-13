# ParityCut

A deterministic single-threaded solver for the [28 planted Max-Cut instances](https://github.com/qvsc-bench/qvsc/tree/8eaafb4af72a60e68a2a69fce4b73af6a4227a1f/problems/maxcut). It uses the graph, a choice of the two documented constructions and the public optimum value. No planted side, reference bit string or generator seed is an input. The contribution is the solver and its measured cuts. It makes no claim of priority for lattice reduction, variable elimination or tabu search.

**Scope.** An earlier JavaScript feasibility check saw one of the target graphs, the half-load Wishart graph at 100 vertices. The [development record](TUNING.md) discloses this observation and the independent tuning inputs. No other official weighted graph was used to choose the method. This revision fixes the algorithm, full campaign and validation procedure before the C++ runs. OpenAI Codex assisted @lyjlcbhtq with research, code, experiments and documentation.

## Two ways to use a planted structure

For an undirected integer edge list, let H(s) = Σ wᵢⱼ sᵢ sⱼ for signs in {−1, +1}. The cut is (Σ wᵢⱼ − H(s)) / 2. Every accepted improvement is recomputed directly from the original edges. The bound lets a run finish early. The solver is a heuristic and provides no independent certificate of optimality on a miss.

### Frustrated loops

[The sparse solver](sparse.hpp) eliminates each vertex of degree at most three by minimizing over its sign. The residual function is −|Σ wᵢ sᵢ|. Fixing one neighbor removes the global sign symmetry, leaving at most four values, exactly representable by a constant and pair terms. The loop construction gives even incident weight at each vertex, so every change of signs changes the energy by a multiple of four. Minimization preserves that congruence. The code checks divisibility before converting back to integers.

For a larger vertex, consider a bond of magnitude c. Gauge one endpoint so the bond favors agreement and call the remaining two coupling vectors a and b. If the external fields favor opposite signs, satisfying the bond costs at most twice the smaller absolute field. For any t in [0,1] that field is bounded by ‖t a − (1−t)b‖₁. If the minimum of that piecewise-linear expression is at most c, contraction retains at least one optimum. The test uses integer arithmetic at the endpoints and all rational breakpoints. A stack reconstructs the full assignment.

Small cores are enumerated. On larger cores the solver uses damped signed field iterations starting from Walsh patterns. It alternates exact minimization over bounded-width blocks with a search on quotient graphs. A quotient contracts connected regions with the same relative orientations in three candidate cuts. Flipping a region can cross a large energy barrier while keeping the three parents available. Separate radius-limited passes optimize around frustrated edges with the exterior tied to a single variable.

### Integer Wishart

The published construction makes G = W + mI a singular positive semidefinite Gram matrix, where W is the symmetric matrix of off-diagonal weights. The cut attains the target exactly when Gs = 0 for a sign vector s. [The lattice code](lattice.hpp) infers m by testing half-integer shifts with Cholesky and checks the inferred floor against the public bound.

1. Reduce the rows of [I | scale G] with LLL. Increase the scale if necessary. Keep rows with a zero tail and recheck each over the integers. Call their left halves K.
2. Solve Kᵀp = 1 modulo two. A sign vector must have coefficients in p + 2ℤʳ. Among all odd integer vectors, a vector of squared norm n is exactly a sign vector.
3. [The search](dense.hpp) reduces projected blocks and applies pruned nearest-first enumeration. Half-load searches the union of the all-odd and all-even cosets and enforces the remaining parity condition at its final pivot. Quarter-load uses a beam of partial nearest-plane roundings and a second search limited by their depth profile.
4. If the lattice stage misses, [an independent cut search](improve.hpp) uses deterministic tabu moves, path relinking and dispersed starts. A tracked gain is checked against a full cut whenever it improves the record.

Projected norms guide pruning only. Intermediate row accumulation in the embedding uses unsigned 64-bit modular arithmetic with small-representative guards. Floating-point drift, incomplete extraction, modular arithmetic, node limits and pruning can all cause a missed solution. A reconstructed sign vector must pass the full integer equations before it can be reported as a kernel hit. Any returned cut is checked against every original edge again in Python.

## Reproduce

Requirements are a C++17 compiler, Python 3.11+ and the QvsC index, weighted planted instances and unweighted topologies at [revision 8eaafb4](https://github.com/qvsc-bench/qvsc/tree/8eaafb4af72a60e68a2a69fce4b73af6a4227a1f). Work from that checkout root with the method in `solver/paritycut`. The driver checks the index digest and every graph hash. No Python dependencies are required.

```powershell
$src = 'solver/paritycut'
cl /nologo /std:c++17 /permissive- /W4 /WX /utf-8 /EHsc /O2 /fp:strict "$src/main.cpp" /Feparitycut.exe
python -B "$src/campaign.py" selftest --exe ./paritycut.exe
python -B "$src/synthetic.py" ./paritycut.exe tiny --limit 125 --seed 429150
python -B "$src/synthetic.py" ./paritycut.exe loops --seed 741165 --topologies problems/maxcut/instances/topologies
```

On GNU/Linux, build with `g++ -std=c++17 -O2 -ffp-contract=off solver/paritycut/main.cpp -o paritycut` and substitute the executable path. The procedure is deterministic on a fixed build. A different compiler, math library or floating-point evaluation order can change lattice decisions.

Use a fresh submission directory containing just the submission's original `submission.toml`, and a new journal outside it. Run these commands from the QvsC root. Do not overwrite the published submission.

```powershell
$out = "replication"
python -B "$src/campaign.py" run --exe ./paritycut.exe --out $out --journal replication.jsonl
python -B "$src/campaign.py" check --out $out --journal replication.jsonl --exe ./paritycut.exe --replay 0 4 6 9 14 18 22 27
```

## What the clock measures

The fixed loop and node budgets in [TUNING.md](TUNING.md) determine when to stop. A 900-second wall ceiling aborts on an overrun. A sleeping driver watchdog does no search. Each case starts the clock before gzip decompression, normalization, hashing, process creation and input transfer. The binary flushes a complete sign vector at every improvement. The driver timestamps receipt with the performance counter, so the trajectory includes transfer latency. It checks every reported cut and writes the solution and trajectory before stopping the clock. Recording the timing row, journal and later independent replays is outside that clock. There is no per-instance compilation or cached solution.

The driver commits rows in index order. If interrupted it can only resume a complete journal prefix with matching executable and metadata hashes. It rejects a partial invocation or a changed witness. The check command validates every row and optionally replays a fixed subset, comparing both the final side and all intermediate objective values. The official check for a submission placed in the submission tree is `python -B -m qvsc.maxcut.leaderboard --check`.
