# Prism recording and audit protocol

Prism uses the complete 401-instance Max-Cut index from QvsC commit
`52728c0d6bf33aa2fcb753649826676134b211c9`. The SHA-256 of `index.csv`
with LF line endings is
`344fcd156246cea460f691703dde9db6636bb4e9c9141502b678416f3a90e76e`.

The recorder requires Python 3.11 or newer and the standard library. It does
not import NumPy, a BLAS implementation or the QvsC solver packages. Each
instance gets one fresh solver process with one computation thread. Keep the
executable and submission metadata fixed throughout the campaign.

## Before running

Use a single instance directory containing `index.csv` and the corresponding
`<family>/<name>.mc.gz` files. The driver visits every row in index order.
It checks the dimensions, increasing 1-based endpoint pairs, nonzero integer
weights and input limits. After removing the initial comment and dimension
lines, the graph digest is SHA-256 of the ASCII vertex count, a line feed and
the canonical edge payload. The exact checked payload goes to standard input.

Prepare a fresh output directory containing the completed `submission.toml`
and put the journal **outside** that directory. In the submission table use
`method = "Prism"`, `paradigm = "classical"`, `time_limit_s = 900`,
`runs_per_instance = 1` and `deterministic = true`. Use `threads = 1` in
`[submission.environment]`. Leave `exact` unset or false. Supply the other
QvsC metadata fields as required by the submission guide. The recorder checks
the method and run protocol. The upstream submission checker checks the
complete metadata and published folder.

### Commands in a release checkout

From the repository root, these checks read only the inputs or use newly
generated synthetic graphs. The test suite uses a small protocol stand-in.
The optional `selftest` invokes the specified executable on synthetic cycles
and cliques, covering the three modes and both general-search size ranges.

```powershell
python -B solver/prism/campaign.py inputs --instances problems/maxcut/instances
python -B solver/prism/test_campaign.py --stress
python -B solver/prism/campaign.py selftest --exe ./prism.exe
```

The following example assumes a prepared `reproduction/submission.toml` and
a built executable. Choose one operation per invocation. Only the `run`
commands start campaign searches.

```powershell
$paths = @('--instances', 'problems/maxcut/instances', '--out', 'reproduction',
           '--journal', 'prism-run.jsonl', '--exe', './prism.exe')
python -B solver/prism/campaign.py run @paths --limit 10 --min-free-mib 1700
```

A partial check reads a completed prefix. It cannot repair files or run a
solver. A later invocation with the same paths continues after that prefix.

```powershell
python -B solver/prism/campaign.py check @paths --partial
```

```powershell
python -B solver/prism/campaign.py run @paths
```

After all instances are recorded, audit the entire campaign. The executable
argument is optional during an ordinary check. When supplied, its digest
must match the journal. A normal check never launches it.

```powershell
python -B solver/prism/campaign.py check @paths
```

### Local staged input example

In the contest workspace the source directory is `prism` and the complete
read-only input root is `$env:TEMP/prism-data`. This example verifies input
hashes without starting a solver.

```powershell
./.contest-work/contest.ps1 -Project qvsc-maxcut -Run {
    $env:BROWSER = 'false'
    $proc = [System.Diagnostics.Process]::GetCurrentProcess()
    $proc.PriorityClass = 'Idle'
    $proc.ProcessorAffinity = [intptr]64
    $instances = Join-Path $env:TEMP 'prism-data'
    python -B prism/campaign.py inputs --instances $instances
}
```

For an authorized staged run use the same wrapper, the local driver path
`prism/campaign.py` and `--instances $instances` with the actual output,
journal and executable paths. Keep all three persistent paths outside the
temporary input tree.

## Timing, staging and interruption

- The 900-second monotonic clock starts before reading or hashing a graph.
  It includes input preparation, process startup, solver work, receipt of
  every flushed witness, independent cut verification and flushing and
  syncing the final solution and trajectory. Time to best stops when the
  complete final improving line is received. The final CSV and journal
  bookkeeping, generic build and separate audits are outside this clock.
- The algorithm uses a deterministic work schedule. The 900-second ceiling
  is enforced by a sleeping watchdog and elapsed-time checks. A timeout,
  invalid event, wrong witness, nonzero exit or other failed launch cannot
  contribute a partial result. No automatic retry is performed.
- `--limit N` caps **new** launches in this invocation. The default runs
  the remaining prefix to completion. Zero permits prefix audit and a
  possible CSV tail repair without starting a solver. Progress lines appear
  at each tenth instance and for an instance taking more than 10 seconds.
- `--min-free-mib` defaults to 1700. Immediately before each durable start
  the driver measures available physical memory. It also guards input and
  prefix audits. Low or unavailable memory exits with code 75 at a safe
  boundary. A threshold of zero explicitly disables this check.
- The journal and results file have nonblocking process locks. Ctrl+C during
  a run requests a stop between instances. The solver has its own signal
  group, so a current launch can finish and be audited before exit 130.
  Forced termination can leave an unmatched start.
- To resume after a clean boundary, use the same paths, executable, metadata
  and index. Every previous witness and trajectory is checked again. The
  only automatic repair is an absent or truncated **last CSV append** after
  a fully synced, valid end record. Other changes stop the campaign. Preserve
  any unmatched launch or damaged record for review. Do not erase it or
  report a selected set of attempts.

## Wire format and artifacts

The command is `prism.exe MODE --events`. The public family identifies
14 planted Wishart inputs for `dense`, 14 planted loop inputs for `sparse`
and 373 remaining inputs for `general`. The general kernel selects its
search using graph features. The first input line is `n m target`, followed
by `m` lines of `u v w`. The public target is the planted optimum for the
planted family and the maximum of the frozen best-known and reference
values otherwise. Reaching a target alone does not establish optimality.

Each improving output line contains an integer cut and exactly `n` signs
(`+` or `-`). Times must be nondecreasing, cuts strictly increasing, and
each cut must respect any listed upper bound. The driver keeps target misses.

| Artifact | Meaning |
| --- | --- |
| `solutions/<name>.sol` | Ascending 1-based vertices with a positive sign, one per line |
| `trajectories/<name>.traj` | Every improving `time_s cut` pair with nine fractional digits |
| `results.csv` | One row per graph with `instance,reported_cut,time_to_best_s,total_time_s,seed,upper_bound`. The external seed and independently proven upper bound fields are empty |
| External JSONL journal | Durable start/end pairs with UTC stamps, index, metadata and binary digests, all signs, trajectory and certificate hashes, and elapsed nanoseconds |

The end record retains the JSON array `witnesses` in event order.
`events_sha256` also binds each value to its signs, including intermediate
complements. Diagnostic stderr is separate from events and marked if clipped
after 65,536 bytes. The compact journal framing enables streaming verification.
Keep the original journal bytes. The hashes detect inconsistent artifacts and
support reproducibility checks. They do not independently attest wall time.

## Arithmetic and reproducibility

Graph input is processed in chunks. Dense unit and signed-unit graphs use
positive and negative row masks. Remaining graphs use compact endpoint and
weight arrays. For a batch of witnesses the verifier gives each witness a
separate base-`256**width` digit in an unbounded Python integer. A vertex's
digit holds its side bit. XOR selects crossing edges, and multiplication by
the edge's signed weight contributes to every selected digit. Each digit
starts with the total absolute negative weight. The final digit therefore
lies between zero and the sum of absolute weights, strictly below the base.
Subtracting the offset recovers the exact signed cut for that witness.
The final certificate is reconstructed from the last verified signs.

The graph stream and larger event tapes use temporary files under
`TEMP/prism-audit` or the platform temporary directory's `prism-audit`
subdirectory. Only one graph and bounded witness batches are held in memory.
The stress tests include a 20,000-vertex signed case, a streamed multimegabyte
witness list and a synthetic complete graph with 1,999,000 edges.

An explicitly requested `check --replay i j` is a separate repeatability
experiment. It requires the matching executable and a fully verified campaign,
uses zero-based index positions and compares the full cut/sign transcript.
It writes no result. Replayed times and outcomes cannot replace campaign data.
