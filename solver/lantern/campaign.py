"""Run or audit the complete QvsC Max-Cut gate-scale track. Python 3.11+."""

from __future__ import annotations

import argparse
import contextlib
import csv
import datetime as dt
import gzip
import hashlib
import io
import itertools
import json
import os
import re
import signal
import subprocess
import tempfile
import threading
import time
import tomllib
from pathlib import Path

INDEX_SHA = "102a0e163a475e523c83db3e1e3af962dfcb5845731265ca373a60a454c918aa"
HEADER = "instance,reported_cut,time_to_best_s,total_time_s,seed,upper_bound\n"
BUDGET = 300
COUNT = 210
NANO = 1_000_000_000


def need(ok, why="campaign invariant failed"):
    if not ok:
        raise ValueError(why)


def stamp():
    return dt.datetime.now(dt.UTC).isoformat(timespec="milliseconds")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def file_id(path):
    return sha(path.read_bytes())


def fixed(ns):
    return f"{ns // NANO}.{ns % NANO:09}"


def bound(r):
    return int(r["upper_bound"]) if r["upper_bound"] else None


def target(r):
    if r["family"] == "planted":
        value = bound(r)
        need(value is not None, "missing planted optimum")
        return value
    return max(int(r[k] or 0) for k in ("best_known", "reference_value"))


def pinned_index(root):
    raw = (root / "index.csv").read_bytes().replace(b"\r\n", b"\n")
    need(sha(raw) == INDEX_SHA, "use the specified QvsC revision")
    return raw


def index(root):
    raw = pinned_index(root)
    items = []
    for r in csv.DictReader(io.StringIO(raw.decode("ascii"))):
        selected = "gate-scale" in r["tracks"].split(";")
        need(selected == (int(r["n"]) <= 156), "gate-scale membership")
        if not selected:
            continue
        need(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", r["name"]), "name")
        need(re.fullmatch(r"[a-z0-9]+", r["family"]), "family")
        need(0 < int(r["n"]) and 0 < int(r["m"]), "graph dimensions")
        need(re.fullmatch(r"[a-f0-9]{64}", r["sha256"]), "graph digest")
        need(target(r) > 0 and (bound(r) is None or target(r) <= bound(r)), "target")
        items.append(r)
    need(len(items) == len({r["name"] for r in items}) == COUNT, "gate-scale count")
    return items


def graph(root, r):
    path = root / r["family"] / (r["name"] + ".mc.gz")
    edges = {}
    n = int(r["n"])
    m = int(r["m"])
    first = True
    with gzip.open(path, "rt", encoding="ascii") as fh:
        for line in fh:
            s = line.partition("#")[0].strip()
            if not s or s[0] in "c%":
                continue
            if first:
                need(list(map(int, s.split())) == [n, m], "header")
                first = False
                continue
            numbers = list(map(int, s.split()))
            if len(numbers) == 2:
                numbers.append(1)
            i, j, w = numbers
            i, j = sorted((i, j))
            need(
                1 <= i < j <= n and (i - 1, j - 1) not in edges and w, "unexpected edge"
            )
            edges[i - 1, j - 1] = w
    need(not first and len(edges) == m)
    # Hash the normalized graph per qvsc.maxcut.graph.graph_hash.
    payload = encoding(edges)
    need(sha(f"{n}\n".encode() + payload) == r["sha256"], "graph hash")
    return n, edges, bound(r), payload, target(r)


def encoding(edges):
    return "".join(
        f"{i + 1} {j + 1} {w}\n" for (i, j), w in sorted(edges.items())
    ).encode("ascii")


def model(r):
    if r["family"] == "planted":
        if r["name"].startswith("planted-wishart-"):
            return "dense"
        if r["name"].startswith("planted-loops-"):
            return "sparse"
    return "general"


def verify_cut(n, edges, bound, side, claimed):
    need(len(side) == n and set(side) <= {43, 45}, "invalid signs")
    value = sum(w for (i, j), w in edges.items() if side[i] != side[j])
    need(value == claimed, "invalid cut")
    need(bound is None or value <= bound, "cut exceeds certified upper bound")


def search(exe, family, data, start):
    n, edges, limit, payload, goal = data
    source = f"{n} {len(edges)} {goal}\n".encode() + payload
    # Only one solver thread. The sleeping watchdog aborts the campaign
    # on an overrun. It never returns a partial witness as a result.
    need(time.perf_counter_ns() - start < BUDGET * NANO, "input timeout")
    # Protect the current run from Ctrl+C. The parent stops between instances.
    group = (
        {"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP}
        if os.name == "nt"
        else {"start_new_session": True}
    )
    # A file prevents stderr backpressure from stalling the stdout event stream.
    with tempfile.TemporaryFile() as err, subprocess.Popen(
        [str(exe), family, "--events"],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=err,
        bufsize=65536,
        **group,
    ) as child:
        remaining = BUDGET - (time.perf_counter_ns() - start) / NANO
        deadline = threading.Timer(remaining, child.kill)
        deadline.daemon = True
        deadline.start()
        try:
            with child.stdin as stream:
                stream.write(source)
            # Timestamp each flushed complete witness immediately on receipt.
            # All order and cut calculations are audited after the solver exits.
            events = [(time.perf_counter_ns() - start, line) for line in child.stdout]
            rc = child.wait()
            need(time.perf_counter_ns() - start <= BUDGET * NANO, "solver over budget")
            err.seek(0)
            diagnostics = err.read().decode("utf-8", errors="replace").strip()
            need(rc == 0, f"solver returned {rc}: {diagnostics[:300]}")
        except BaseException:
            child.kill()
            raise
        finally:
            deadline.cancel()
            deadline.join()
    need(events, "empty trajectory")
    trajectory, witnesses = [], []
    for elapsed, line in events:
        need(line.endswith(b"\n"), "truncated event")
        value, signs = line.split()
        value = int(value)
        verify_cut(n, edges, limit, signs, value)
        need(
            elapsed > 0
            and (
                not trajectory
                or (elapsed >= trajectory[-1][0] and value > trajectory[-1][1])
            ),
            "nonmonotonic trajectory",
        )
        trajectory.append((elapsed, value))
        witnesses.append(signs.decode("ascii"))
    need(time.perf_counter_ns() - start <= BUDGET * NANO, "search over budget")
    need(value >= 0, "negative final cut")
    cert = "".join(f"{i + 1}\n" for i, x in enumerate(signs) if x == 43)
    log = "".join(f"{fixed(t)} {v}\n" for t, v in trajectory)
    return cert.encode("ascii"), log.encode("ascii"), trajectory, diagnostics, witnesses


def paths(out, name):
    return (
        out / "solutions" / (name + ".sol"),
        out / "trajectories" / (name + ".traj"),
    )


def line_of(row):
    # This heuristic proves no bounds of its own and takes no external seed.
    return f"{row['name']},{row['cut']},{fixed(row['best_ns'])},{fixed(row['wall_ns'])},,\n"


def persist(stream):
    stream.flush()
    os.fsync(stream.fileno())


def note(path, obj):
    with path.open("a", encoding="ascii", newline="\n") as fh:
        fh.write(json.dumps({"utc": stamp(), **obj}, separators=(",", ":")) + "\n")
        persist(fh)


def body_of(out, name):
    a, b = paths(out, name)
    return tuple(path.read_bytes().replace(b"\r\n", b"\n") for path in (a, b))


def audit_one(out, root, r, record, replay=None):
    name = r["name"]
    need(record["name"] == name, "journal order")
    need(all(type(record[k]) is int for k in ("cut", "best_ns", "wall_ns", "improvements")))
    need(record["cut"] >= 0 and record["improvements"] > 0, "empty result")
    need(record["target"] == target(r) and record["model"] == model(r), "input mismatch")
    cert, trace = body_of(out, name)
    need(
        (sha(cert), sha(trace)) == (record["side"], record["trace"]), "witness changed"
    )
    data = graph(root, r)
    n, edges, limit, _, goal = data
    vertices = [int(v) for v in cert.split()]
    need(all(0 < v <= n for v in vertices) and sorted(set(vertices)) == vertices)
    signs = bytearray(b"-" * n)
    for v in vertices:
        signs[v - 1] = 43
    need(cert == "".join(f"{v}\n" for v in vertices).encode("ascii"), "certificate format")
    verify_cut(n, edges, limit, signs, record["cut"])
    points = []
    for line in trace.decode("ascii").splitlines():
        ts, value = line.split()
        sec, frac = ts.split(".")
        elapsed = int(sec) * NANO + int(frac)
        need(fixed(elapsed) == ts and elapsed > 0)
        points.append((elapsed, int(value)))
    need(all(a <= c and b < d for (a, b), (c, d) in itertools.pairwise(points)),
         "nonmonotonic trajectory")
    need(
        len(points) == record["improvements"] == len(record["witnesses"])
        and points[-1] == (record["best_ns"], record["cut"])
    )
    need(record["best_ns"] <= record["wall_ns"] <= BUDGET * NANO, "invalid wall time")
    need(trace == "".join(f"{fixed(t)} {v}\n" for t, v in points).encode("ascii"), "trace format")
    for (_, value), witness in zip(points, record["witnesses"], strict=True):
        verify_cut(n, edges, limit, witness.encode("ascii"), value)
    need(record["witnesses"][-1] == signs.decode("ascii"), "wrong final witness")
    if replay is not None:
        result, _, new, _, witnesses = search(replay, model(r), data, time.perf_counter_ns())
        need(
            result == cert and witnesses == record["witnesses"]
            and [v for t, v in points] == [v for t, v in new],
            "replay mismatch",
        )
    return goal


def trial(exe, root, out, r):
    name = r["name"]
    side, trace = paths(out, name)
    need(not side.exists() and not trace.exists(), "would overwrite")
    start = time.perf_counter_ns()
    data = graph(root, r)
    cert, log, trajectory, diag, witnesses = search(exe, model(r), data, start)
    with side.open("xb") as stream:
        stream.write(cert)
        persist(stream)
    with trace.open("xb") as stream:
        stream.write(log)
        persist(stream)
    wall = time.perf_counter_ns() - start
    best, value = trajectory[-1]
    need(0 < best <= wall <= BUDGET * NANO, "invalid wall time or over budget")
    return {
        "name": name,
        "target": target(r),
        "model": model(r),
        "cut": value,
        "best_ns": best,
        "wall_ns": wall,
        "side": sha(cert),
        "trace": sha(log),
        "improvements": len(trajectory),
        "witnesses": witnesses,
        "details": diag,
    }


def settings(out):
    raw = (out / "submission.toml").read_bytes().replace(b"\r\n", b"\n")
    meta = tomllib.loads(raw.decode("utf-8"))["submission"]
    runs, threads = meta["runs_per_instance"], meta["environment"]["threads"]
    need(meta["time_limit_s"] == BUDGET and type(runs) is int and runs == 1, "run budget")
    need(meta["deterministic"] is True and type(threads) is int and threads == 1, "determinism")
    need(meta.get("exact", False) is False, "heuristic cannot claim exactness")
    return sha(raw)


def existing(root, out, journal, items, exe=None, replay=None, *, resume=False):
    raw = journal.read_text("ascii")
    need(not raw or raw.endswith("\n"), "incomplete journal entry")
    records = [json.loads(line) for line in raw.splitlines()]
    need(len(records) % 2 == 0, "unpaired launch: preserve the journal, do not repeat the run")
    count = len(records) // 2
    need(count <= len(items))
    names = {r["name"] for r in items[:count]}
    for directory, suffix in (("solutions", ".sol"), ("trajectories", ".traj")):
        need(
            {p.name for p in (out / directory).iterdir()}
            == {n + suffix for n in names},
            "extra or missing file",
        )
    lines = [HEADER]
    supplied = settings(out)
    binaries = set()
    hits, gap, improved, elapsed = 0, 0.0, 0, 0.0
    for i, r in enumerate(items[:count]):
        before, after = records[2 * i : 2 * i + 2]
        binaries.add(before["exe"])
        need(before["start"] == i and after["end"] == i and before["name"] == r["name"])
        need(before["meta"] == supplied and before["index"] == INDEX_SHA)
        goal = audit_one(out, root, r, after, exe if replay and i in replay else None)
        hits += after["cut"] >= goal
        gap += (goal - after["cut"]) / goal
        improved += after["cut"] > int(r["best_known"] or 0)
        elapsed += after["wall_ns"] / NANO
        lines.append(line_of(after))
    need(len(binaries) <= 1, "mixed executables")
    need(all(re.fullmatch("[0-9a-f]{64}", b) for b in binaries), "invalid binary hash")
    if resume:
        need(not binaries or binaries == {file_id(exe)}, "resumption executable")
    results = out / "results.csv"
    expected = "".join(lines)
    observed = results.read_text("ascii")
    if resume and observed != expected and count:
        # An end record is durable before its CSV append. Only repair that tail.
        need(expected.startswith(observed) and observed.startswith("".join(lines[:-1])),
             "CSV mismatch")
        with results.open("a", encoding="ascii", newline="\n") as stream:
            stream.write(expected[len(observed):])
            persist(stream)
        observed = results.read_text("ascii")
    need(observed == expected, "CSV mismatch")
    if count:
        print(
            f"verified {count}, at target {hits}, improved {improved}, mean gap {gap / count:.6%}, "
            f"total {elapsed:.3f}s",
            flush=True,
        )
    return count, binaries


@contextlib.contextmanager
def exclusive_session(journal):
    # A process lock has no stale lockfile after a crash. On Windows reserve a
    # byte beyond the journal rather than blocking the driver's own read handles.
    with journal.open("r+b") as handle:
        if os.name == "nt":
            import msvcrt

            handle.seek(1 << 30)
            msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl

            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        stop = threading.Event()
        previous = signal.signal(signal.SIGINT, lambda *_: stop.set())
        try:
            yield stop
        finally:
            signal.signal(signal.SIGINT, previous)


def start_campaign(root, out, journal, exe):
    items = index(root)
    metadata, binary = settings(out), file_id(exe)
    results = out / "results.csv"
    if not journal.exists():
        need(not results.exists(), "missing journal")
        (out / "solutions").mkdir()
        (out / "trajectories").mkdir()
        with results.open("x", encoding="ascii", newline="\n") as stream:
            stream.write(HEADER)
            persist(stream)
        journal.touch(exist_ok=False)
    with exclusive_session(journal) as stop:
        run_remaining(root, out, journal, exe, items, metadata, binary, stop)


def run_remaining(root, out, journal, exe, items, metadata, binary, stop):
    results = out / "results.csv"
    count, _ = existing(root, out, journal, items, exe=exe, resume=True)
    for i, r in enumerate(items[count:], count):
        pinned_index(root)
        need(settings(out) == metadata and file_id(exe) == binary, "input drift")
        if stop.is_set():
            print(f"Paused after {i} instances. Resume with the same run command.", flush=True)
            raise SystemExit(130)
        note(
            journal,
            {
                "start": i,
                "name": r["name"],
                "index": INDEX_SHA,
                "meta": metadata,
                "exe": binary,
            },
        )
        row = trial(exe, root, out, r)
        note(journal, dict(end=i, **row))
        with results.open("a", encoding="ascii", newline="\n") as stream:
            stream.write(line_of(row))
            persist(stream)
        print(
            f"{i + 1}/{len(items)} {r['name']}  {row['cut']}/{row['target']}  "
            f"{row['wall_ns'] / NANO:.4f}s",
            flush=True,
        )
    existing(root, out, journal, index(root))


def selftest(exe):
    """Exercise event framing, full certificate audit and deliberate corruption."""
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        (base / "planted").mkdir()
        (base / "toy").mkdir()
        (base / "solutions").mkdir()
        (base / "trajectories").mkdir()
        # An even cycle and an all-positive clique (a rank-one Wishart case).
        cycle = {(i, i + 1): 1 for i in range(7)}
        cycle[0, 7] = 1
        clique = {(i, j): 1 for i in range(32) for j in range(i + 1, 32)}
        for family, name, n, edges, opt in [
            ("toy", "cycle_8.1", 8, cycle, 8),
            ("planted", "planted-loops-check", 8, cycle, 8),
            ("planted", "planted-wishart-check", 32, clique, 256),
        ]:
            payload = encoding(edges)
            content = f"# ignored\n{n} {len(edges)}\n".encode() + payload
            (base / family / (name + ".mc.gz")).write_bytes(
                gzip.compress(content, mtime=0)
            )
            r = {
                "name": name,
                "family": family,
                "n": n,
                "m": len(edges),
                "upper_bound": opt,
                "reference_value": opt,
                "best_known": opt,
                "sha256": sha(f"{n}\n".encode() + payload),
            }
            row = trial(exe, base, base, r)
            need(row["cut"] == opt)
            audit_one(base, base, r, row, exe)
            side, _ = paths(base, name)
            side.write_bytes(side.read_bytes() + b"0\n")
            try:
                audit_one(base, base, r, row)
            except ValueError as e:
                need(str(e) == "witness changed")
            else:
                raise ValueError("corruption was accepted")
    print("Synthetic witnesses, replay, event order and corruption tests passed.")


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("action", choices=["run", "check", "selftest"])
    cli.add_argument(
        "--instances", type=Path, default=Path("problems/maxcut/instances")
    )
    cli.add_argument("--out", type=Path)
    cli.add_argument("--journal", type=Path)
    cli.add_argument("--exe", type=Path)
    cli.add_argument("--replay", type=int, nargs="+", default=[])
    p = cli.parse_args()
    exe = p.exe.resolve(strict=True) if p.exe else None
    if p.action == "selftest":
        need(exe, "supply --exe")
        selftest(exe)
        return
    need(p.out and p.journal, "supply --out and --journal")
    if p.action == "run":
        need(exe and not p.replay, "run needs --exe and no replay subset")
        start_campaign(p.instances, p.out, p.journal, exe)
    else:
        items = index(p.instances)
        need(
            not p.replay or (exe and set(p.replay) <= set(range(len(items)))),
            "invalid replays",
        )
        count, _ = existing(p.instances, p.out, p.journal, items, exe, set(p.replay))
        need(count == len(items), "partial campaign")


if __name__ == "__main__":
    main()
