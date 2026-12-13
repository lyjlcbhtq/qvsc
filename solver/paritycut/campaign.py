"""Run or audit the entire planted track. Standard library only, Python 3.11+."""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import io
import itertools
import json
import re
import subprocess
import tempfile
import threading
import time
import tomllib
from pathlib import Path

INDEX_SHA = "102a0e163a475e523c83db3e1e3af962dfcb5845731265ca373a60a454c918aa"
HEADER = "instance,reported_cut,time_to_best_s,total_time_s,seed,upper_bound\n"
BUDGET = 900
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


def index(root):
    raw = (root / "index.csv").read_bytes().replace(b"\r\n", b"\n")
    need(sha(raw) == INDEX_SHA, "use the specified QvsC revision")
    items = [
        r
        for r in csv.DictReader(io.StringIO(raw.decode("ascii")))
        if r["family"] == "planted"
    ]
    need(len(items) == len({r["name"] for r in items}) == 28)
    for r in items:
        need(re.fullmatch(r"planted-(loops|wishart)-[a-zA-Z0-9.-]+", r["name"]))
        need(r["upper_bound"] == r["reference_value"] and int(r["upper_bound"]) > 0)
    return items


def graph(root, r):
    path = root / "planted" / (r["name"] + ".mc.gz")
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
    return n, edges, int(r["upper_bound"]), payload


def encoding(edges):
    return "".join(
        f"{i + 1} {j + 1} {w}\n" for (i, j), w in sorted(edges.items())
    ).encode("ascii")


def model(r):
    return "dense" if r["name"].startswith("planted-wishart-") else "sparse"


def verify_cut(n, edges, bound, side, claimed):
    need(len(side) == n and set(side) <= {43, 45}, "invalid signs")
    value = sum(w for (i, j), w in edges.items() if side[i] != side[j])
    need(value == claimed and value <= bound, "invalid cut")


def search(exe, family, data, start):
    n, edges, bound, payload = data
    source = f"{n} {len(edges)} {bound}\n".encode() + payload
    # Only one solver thread. The sleeping watchdog aborts the campaign
    # on an overrun. It never returns a partial witness as a result.
    remaining = BUDGET - (time.perf_counter_ns() - start) / NANO
    need(remaining > 0, "input timeout")
    with subprocess.Popen(
        [str(exe), family, "--events"],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        bufsize=65536,
    ) as child:
        deadline = threading.Timer(remaining, child.kill)
        deadline.daemon = True
        deadline.start()
        try:
            with child.stdin as stream:
                stream.write(source)
            # Timestamp each flushed complete witness immediately on receipt.
            # All order and cut calculations are audited after the solver exits.
            events = [(time.perf_counter_ns() - start, line) for line in child.stdout]
            diagnostics = child.stderr.read().decode("ascii").strip()
            need(child.wait() == 0, f"solver: {diagnostics[:300]}")
        finally:
            deadline.cancel()
            deadline.join()
    need(events, "empty trajectory")
    trajectory = []
    for elapsed, line in events:
        value, signs = line.split()
        value = int(value)
        verify_cut(n, edges, bound, signs, value)
        need(
            elapsed > 0
            and (
                not trajectory
                or (elapsed >= trajectory[-1][0] and value > trajectory[-1][1])
            ),
            "nonmonotonic trajectory",
        )
        trajectory.append((elapsed, value))
    need(value >= 0, "negative final cut")
    cert = "".join(f"{i + 1}\n" for i, x in enumerate(signs) if x == 43)
    log = "".join(f"{fixed(t)} {v}\n" for t, v in trajectory)
    return cert.encode("ascii"), log.encode("ascii"), trajectory, diagnostics


def paths(out, name):
    return (
        out / "solutions" / (name + ".sol"),
        out / "trajectories" / (name + ".traj"),
    )


def line_of(row):
    return f"{row['name']},{row['cut']},{fixed(row['best_ns'])},{fixed(row['wall_ns'])},,\n"


def note(path, obj):
    with path.open("a", encoding="ascii", newline="\n") as fh:
        fh.write(json.dumps({"utc": stamp(), **obj}, separators=(",", ":")) + "\n")


def body_of(out, name):
    a, b = paths(out, name)
    return tuple(path.read_bytes().replace(b"\r\n", b"\n") for path in (a, b))


def audit_one(out, root, r, record, replay=None):
    name = r["name"]
    need(record["name"] == name, "journal order")
    cert, trace = body_of(out, name)
    need(
        (sha(cert), sha(trace)) == (record["side"], record["trace"]), "witness changed"
    )
    data = graph(root, r)
    n, edges, bound, _ = data
    vertices = [int(v) for v in cert.split()]
    need(all(0 < v <= n for v in vertices) and sorted(set(vertices)) == vertices)
    signs = bytearray(b"-" * n)
    for v in vertices:
        signs[v - 1] = 43
    verify_cut(n, edges, bound, signs, record["cut"])
    points = []
    for line in trace.decode("ascii").splitlines():
        ts, value = line.split()
        sec, frac = ts.split(".")
        elapsed = int(sec) * NANO + int(frac)
        need(fixed(elapsed) == ts and elapsed > 0)
        points.append((elapsed, int(value)))
    need(all(a <= c and b < d for (a, b), (c, d) in itertools.pairwise(points)))
    need(
        len(points) == record["improvements"]
        and points[-1] == (record["best_ns"], record["cut"])
    )
    need(record["best_ns"] <= record["wall_ns"] <= BUDGET * NANO)
    if replay is not None:
        result, _, new, _ = search(replay, model(r), data, time.perf_counter_ns())
        need(
            result == cert and [v for t, v in points] == [v for t, v in new],
            "replay mismatch",
        )
    return bound


def trial(exe, root, out, r):
    name = r["name"]
    side, trace = paths(out, name)
    need(not side.exists() and not trace.exists(), "would overwrite")
    start = time.perf_counter_ns()
    data = graph(root, r)
    cert, log, trajectory, diag = search(exe, model(r), data, start)
    with side.open("xb") as stream:
        stream.write(cert)
    with trace.open("xb") as stream:
        stream.write(log)
    wall = time.perf_counter_ns() - start
    need(wall <= BUDGET * NANO, "over budget")
    best, value = trajectory[-1]
    return {
        "name": name,
        "cut": value,
        "best_ns": best,
        "wall_ns": wall,
        "side": sha(cert),
        "trace": sha(log),
        "improvements": len(trajectory),
        "details": diag,
    }


def settings(out):
    raw = (out / "submission.toml").read_bytes().replace(b"\r\n", b"\n")
    meta = tomllib.loads(raw.decode("utf-8"))["submission"]
    need(meta["time_limit_s"] == BUDGET and meta["runs_per_instance"] == 1)
    need(meta["deterministic"] is True and meta["environment"]["threads"] == 1)
    return sha(raw)


def existing(root, out, journal, items, exe=None, replay=None):
    records = [json.loads(line) for line in journal.read_text("ascii").splitlines()]
    need(len(records) % 2 == 0, "unpaired launch, inspect manually")
    count = len(records) // 2
    need(count <= len(items))
    names = {r["name"] for r in items[:count]}
    for directory, suffix in (("solutions", ".sol"), ("trajectories", ".traj")):
        need(
            {p.name for p in (out / directory).iterdir()}
            == {n + suffix for n in names},
            "extra or missing file",
        )
    expected = HEADER
    supplied = settings(out)
    binaries = set()
    hits, gap, improved, elapsed = 0, 0.0, 0, 0.0
    for i, r in enumerate(items[:count]):
        before, after = records[2 * i : 2 * i + 2]
        binaries.add(before["exe"])
        need(before["start"] == i and after["end"] == i and before["name"] == r["name"])
        need(before["meta"] == supplied and before["index"] == INDEX_SHA)
        bound = audit_one(out, root, r, after, exe if replay and i in replay else None)
        hits += after["cut"] == bound
        gap += (bound - after["cut"]) / bound
        improved += after["cut"] > int(r["best_known"])
        elapsed += after["wall_ns"] / NANO
        expected += line_of(after)
    need(len(binaries) <= 1, "mixed executables")
    need((out / "results.csv").read_text("ascii") == expected, "CSV mismatch")
    if count:
        print(
            f"verified {count}, optimum {hits}, improved {improved}, mean gap {gap / count:.6%}, "
            f"total {elapsed:.3f}s",
            flush=True,
        )
    return count, binaries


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
        journal.touch(exist_ok=False)
    count, binaries = existing(root, out, journal, items)
    need(not binaries or binaries == {binary}, "resumption executable")
    for i, r in enumerate(items[count:], count):
        need(settings(out) == metadata and file_id(exe) == binary, "input drift")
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
        with results.open("a", encoding="ascii", newline="\n") as stream:
            stream.write(line_of(row))
        note(journal, dict(end=i, **row))
        print(
            f"{i + 1}/{len(items)} {r['name']}  {row['cut']}/{r['upper_bound']}  "
            f"{row['wall_ns'] / NANO:.4f}s",
            flush=True,
        )
    existing(root, out, journal, items)


def selftest(exe):
    """Exercise event framing, full certificate audit and deliberate corruption."""
    from synthetic import tiny, wishart

    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        (base / "planted").mkdir()
        (base / "solutions").mkdir()
        (base / "trajectories").mkdir()
        for name, data in [
            ("planted-loops-check", tiny(91042)),
            ("planted-wishart-check", wishart(32, 16, 91043)),
        ]:
            n, edges, opt = data
            payload = encoding(edges)
            content = f"# ignored\n{n} {len(edges)}\n".encode() + payload
            (base / "planted" / (name + ".mc.gz")).write_bytes(
                gzip.compress(content, mtime=0)
            )
            r = {
                "name": name,
                "n": n,
                "m": len(edges),
                "upper_bound": opt,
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
