"""Single-thread, append-only QvsC LABS campaign. See README for the predeclared design."""

import argparse
import csv
import json
import os
import subprocess
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
from time import perf_counter_ns

INDEX_SHA = "3dfc5995e037d175ed061754ad4827abfaccc669d748ade0b0162192f1bf3429"
RUNS = 10
LIMIT = 24
SOLVER_MS = 23500  # a half second of margin for spawn, validation and certificate output
COLUMNS = (
    "instance",
    "seed",
    "energy",
    "target",
    "reached",
    "time_to_target_s",
    "evals_to_target",
    "total_time_s",
    "total_evals",
    "steps",
)


def require(test, message):
    if not test:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def schedule(index):
    require(digest(index) == INDEX_SHA, "use the pinned index (LF)")
    with index.open(encoding="utf-8", newline="") as stream:
        data = {r["name"]: r for r in csv.DictReader(stream)}
    require(len(data) == 189, "expected 126 unrestricted and 63 skew instances")
    for skew in (0, 1):
        for n in range(3, 129, 1 + skew):
            name = ("labs-skew-" if skew else "labs-") + str(n)
            row = data[name]
            require(int(row["n"]) == n, "index length")
            target = int(row["best_known"])
            for trial in range(1, RUNS + 1):
                seed = 20_261_213 + 200_000 * skew + 1000 * n + trial
                yield name, n, skew, target, seed


def check_solution(seq, n, skew):
    require(len(seq) == n and set(seq) <= {"+", "-"}, "alphabet/length")
    spins = [1 if ch == "+" else -1 for ch in seq]
    if skew:
        c = n // 2
        require(all(spins[c - k] == (-1) ** k * spins[c + k] for k in range(1, c + 1)), "symmetry")
    bits = int(seq.replace("+", "1").replace("-", "0"), 2)
    e = 0
    for k in range(1, n):
        overlap = n - k
        mismatches = ((bits ^ (bits >> k)) & ((1 << overlap) - 1)).bit_count()
        e += (overlap - 2 * mismatches) ** 2
    return e


def run_solver(exe, n, skew, target, seed, replay=None):
    command = [str(exe), str(n), str(skew), str(target), str(seed), str(SOLVER_MS)]
    if replay is not None:
        command.append(str(replay))
    flags = 0
    if os.name == "nt":
        flags = subprocess.CREATE_NO_WINDOW | subprocess.IDLE_PRIORITY_CLASS
    data = subprocess.run(
        command,
        capture_output=True,
        text=True,
        check=True,
        creationflags=flags,
        timeout=LIMIT + 30 if replay is None else None,
    )
    seq, e, ev, steps = data.stdout.split()
    energy, evals, steps = int(e), int(ev), int(steps)
    require(energy == check_solution(seq, n, skew), "independent energy mismatch")
    require(evals > 0 and steps >= 0, "counter")
    return seq, energy, evals, steps


def verify_row(row, job, destination):
    name, n, skew, target, seed = job
    seq = (destination / "solutions" / name / f"run-{seed}.sol").read_text("ascii").strip()
    e = check_solution(seq, n, skew)
    require(
        (row["instance"], int(row["seed"]), int(row["energy"]), int(row["target"]))
        == (name, seed, e, target),
        "schedule/certificate mismatch",
    )
    elapsed = float(row["total_time_s"])
    require(elapsed > 0 and int(row["total_evals"]) > 0, "invalid time or cost")
    hit = e <= target and elapsed <= LIMIT
    require(row["reached"] == str(int(hit)), "inconsistent success")
    for col in ("time", "evals"):
        suffix = "_s" if col == "time" else ""
        require(
            row[col + "_to_target" + suffix] == (row["total_" + col + suffix] if hit else ""),
            "target values must agree with first-hit termination",
        )
    return seq


def append_event(stream, **fields):
    entry = {"utc": datetime.now(timezone.utc).isoformat(timespec="milliseconds"), **fields}
    stream.write(json.dumps(entry, separators=(",", ":")) + "\n")
    stream.flush()


def campaign(index, exe, output, journal):
    plan = list(schedule(index))
    output.mkdir(parents=True, exist_ok=True)
    table = output / "results.csv"
    solutions = output / "solutions"
    identity = {
        "exe": digest(exe),
        "source": digest(Path(__file__).with_name("foldtrail.cpp")),
        "driver": digest(Path(__file__)),
        "index": digest(index),
        "jobs": len(plan),
    }
    done = 0
    if journal.exists():
        events = [json.loads(line) for line in journal.read_text("ascii").splitlines()]
        require(events and events[0]["identity"] == identity, "campaign inputs changed")
        require(table.exists(), "journal without table")
        with table.open(encoding="ascii", newline="") as stream:
            rows = list(csv.DictReader(stream))
        require(len(events) == 1 + len(rows) * 2, "interrupted attempt, preserve and review")
        for i, row in enumerate(rows):
            require(events[2 * i + 1]["start"] == events[2 * i + 2]["end"] == i, "log order")
            verify_row(row, plan[i], output)
        done = len(rows)
    else:
        require(not table.exists() and not solutions.exists(), "untracked outputs")
        journal.parent.mkdir(parents=True, exist_ok=True)
        with journal.open("x", encoding="ascii", newline="\n") as stream:
            append_event(stream, identity=identity)
        with table.open("x", encoding="ascii", newline="") as stream:
            csv.writer(stream, lineterminator="\n").writerow(COLUMNS)
    with (
        journal.open("a", encoding="ascii", newline="\n") as log,
        table.open("a", encoding="ascii", newline="") as stream,
    ):
        writer = csv.writer(stream, lineterminator="\n")
        for i in range(done, len(plan)):
            name, n, skew, target, seed = plan[i]
            append_event(log, start=i, instance=name, seed=seed)
            t0 = perf_counter_ns()
            seq, energy, evals, steps = run_solver(exe, n, skew, target, seed)
            folder = solutions / name
            folder.mkdir(parents=True, exist_ok=True)
            with (folder / f"run-{seed}.sol").open("x", encoding="ascii", newline="\n") as dest:
                dest.write(seq + "\n")
            dt = perf_counter_ns() - t0
            elapsed = f"{dt // 10**9}.{dt % 10**9:09d}"
            reached = int(energy <= target and dt <= LIMIT * 10**9)
            writer.writerow(
                (
                    name,
                    seed,
                    energy,
                    target,
                    reached,
                    elapsed if reached else "",
                    evals if reached else "",
                    elapsed,
                    evals,
                    steps,
                )
            )
            stream.flush()
            append_event(log, end=i, energy=energy, wall_ns=dt)
            if (i + 1) % RUNS == 0:
                print(f"{i + 1}/{len(plan)} {name}", flush=True)


def audit(index, output, exe, sample):
    plan = list(schedule(index))
    with (output / "results.csv").open(encoding="ascii", newline="") as stream:
        rows = list(csv.DictReader(stream))
    require(len(rows) == len(plan), "incomplete")
    require(len(list((output / "solutions").glob("*/*.sol"))) == len(plan), "archive size")
    replay_count = 0
    for i, (job, row) in enumerate(zip(plan, rows)):
        seq = verify_row(row, job, output)
        if exe and (not sample or i in sample):
            trial = run_solver(exe, *job[1:], replay=int(row["total_evals"]))
            require(
                trial == (seq, int(row["energy"]), int(row["total_evals"]), int(row["steps"])),
                f"replay mismatch at row {i}",
            )
            replay_count += 1
    print(len(rows), "verified,", replay_count, "replayed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "check"))
    parser.add_argument("index", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--exe", type=Path)
    parser.add_argument("--journal", type=Path)
    parser.add_argument(
        "--replay-rows", type=int, nargs="+", help="0-based rows, default all if --exe"
    )
    args = parser.parse_args()
    exe = args.exe.resolve(strict=True) if args.exe else None
    if args.action == "run":
        require(exe and args.journal and not args.replay_rows, "run needs --exe and --journal")
        campaign(args.index, exe, args.output, args.journal)
    else:
        audit(args.index, args.output, exe, args.replay_rows)


if __name__ == "__main__":
    main()
