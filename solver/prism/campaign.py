"""Prism's single-launch recorder and exact auditor for QvsC Max-Cut. Python 3.11+."""

from __future__ import annotations

import argparse
import contextlib
import csv
import ctypes
import datetime as dt
import gzip
import hashlib
import io
import json
import os
import re
import shutil
import signal
import subprocess
import tempfile
import threading
import time
import tomllib
from array import array
from pathlib import Path

REVISION = "52728c0d6bf33aa2fcb753649826676134b211c9"
INDEX_SHA = "344fcd156246cea460f691703dde9db6636bb4e9c9141502b678416f3a90e76e"
HEADER = "instance,reported_cut,time_to_best_s,total_time_s,seed,upper_bound\n"
COUNT = 401
BUDGET = 900
NANO = 1_000_000_000
MIN_FREE_MIB = 1700
WITNESSES = b',"witnesses":['


def need(ok, why="campaign invariant failed"):
    if not ok:
        raise ValueError(why)


def stamp():
    return dt.datetime.now(dt.UTC).isoformat(timespec="milliseconds")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def file_id(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fixed(ns):
    return f"{ns // NANO}.{ns % NANO:09}"


def persist(stream):
    stream.flush()
    os.fsync(stream.fileno())


def workdir():
    folder = Path(os.environ.get("TEMP") or tempfile.gettempdir()) / "prism-audit"
    folder.mkdir(exist_ok=True)
    return folder


def tape():
    return tempfile.SpooledTemporaryFile(max_size=1 << 20, dir=workdir())


def available_mib():
    if os.name == "nt":
        status = (ctypes.c_uint64 * 8)(64)
        if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
            raise ctypes.WinError()
        return status[2] >> 20
    info = Path("/proc/meminfo")
    if info.is_file():
        with info.open(encoding="ascii") as stream:
            for line in stream:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) // 1024
    return os.sysconf("SC_AVPHYS_PAGES") * os.sysconf("SC_PAGE_SIZE") >> 20


def memory_gate(minimum, done):
    if not minimum:
        return
    try:
        available = available_mib()
    except (AttributeError, OSError, ValueError) as err:
        print(f"Paused at {done}. Unable to measure free memory ({err}).", flush=True)
        raise SystemExit(75) from err
    if available < minimum:
        print(f"Paused at {done}. Free memory {available} MiB < {minimum} MiB.", flush=True)
        raise SystemExit(75)


def bound(row):
    return int(row["upper_bound"]) if row["upper_bound"] else None


def target(row):
    if row["family"] == "planted":
        value = bound(row)
        need(value is not None, "missing planted optimum")
        return value
    return max(int(row[k] or 0) for k in ("best_known", "reference_value"))


def model(row):
    if row["family"] != "planted":
        return "general"
    if row["name"].startswith("planted-wishart-"):
        return "dense"
    if row["name"].startswith("planted-loops-"):
        return "sparse"
    raise ValueError("unknown planted family")


def pinned_index(root):
    raw = (root / "index.csv").read_bytes().replace(b"\r\n", b"\n")
    need(sha(raw) == INDEX_SHA, f"use QvsC {REVISION}")
    return raw


def index(root):
    items = []
    for row in csv.DictReader(io.StringIO(pinned_index(root).decode("ascii")), strict=True):
        need("all" in row["tracks"].split(";"), "track membership")
        need(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", row["name"]), "invalid name")
        need(re.fullmatch(r"[a-z0-9]+", row["family"]), "invalid family")
        n, m = int(row["n"]), int(row["m"])
        need(2 <= n <= 20_000 and 0 < m <= min(2_000_000, n * (n - 1) // 2),
             "graph dimensions")
        need(re.fullmatch(r"[a-f0-9]{64}", row["sha256"]), "graph digest")
        limit, goal = bound(row), target(row)
        need(0 < goal <= 900_000_000 and (limit is None or goal <= limit), "target")
        model(row)
        items.append(row)
    need(len(items) == len({r["name"].casefold() for r in items}) == COUNT, "instance count")
    return items


def graph_path(root, row):
    return root / row["family"] / (row["name"] + ".mc.gz")


def settings(out):
    raw = (out / "submission.toml").read_bytes().replace(b"\r\n", b"\n")
    meta = tomllib.loads(raw.decode("utf-8"))["submission"]
    runs = meta["runs_per_instance"]
    threads = meta["environment"]["threads"]
    need(meta["method"] == "Prism" and meta["paradigm"] == "classical", "method")
    need(meta["time_limit_s"] == BUDGET and type(runs) is int and runs == 1, "run budget")
    need(meta["deterministic"] is True and type(threads) is int and threads == 1, "determinism")
    need(meta.get("exact", False) is False, "heuristic cannot claim exactness")
    return sha(raw)


class Graph:
    """Compact single-graph storage and exact signed cut arithmetic."""

    BIT = bytes.maketrans(b"+-", b"10")
    BYTE = bytes.maketrans(b"+-", b"\x01\x00")

    def __init__(self, row):
        self.n, self.m = int(row["n"]), int(row["m"])
        self.limit, self.goal = bound(row), target(row)
        self.masks = (self.n <= 4096 and self.m >= 4 * self.n
                      and row["weights"] in ("pm1", "unit"))
        self.offset = self.total = 0
        if self.masks:
            self.positive = [0] * self.n
            self.negative = [0] * self.n
        else:
            self.u = array("H")
            self.v = array("H")
            self.w = array("i")

    def add(self, u, v, w):
        self.total += abs(w)
        if self.masks:
            need(abs(w) == 1, "invalid unit weight")
            rows = self.positive if w > 0 else self.negative
            rows[u] |= 1 << v
        else:
            self.u.append(u)
            self.v.append(v)
            self.w.append(w)
            if w < 0:
                self.offset -= w

    def cuts(self, witnesses):
        """Compute one batch without floats, int64 overflow or an edge dictionary."""
        if self.masks:
            results = []
            for side in witnesses:
                plus = int(side.translate(self.BIT)[::-1], 2)
                minus = ~plus
                value = 0
                for i, sign in enumerate(side):
                    opposite = minus if sign == 43 else plus
                    value += (self.positive[i] & opposite).bit_count()
                    value -= (self.negative[i] & opposite).bit_count()
                results.append(value)
            return results
        if len(witnesses) == 1:
            s = witnesses[0]
            return [sum(w for u, v, w in zip(self.u, self.v, self.w) if s[u] != s[v])]
        # Each base-256**width digit represents one witness. A digit of the
        # final sum is offset + cut, between zero and sum(abs(weights)).
        # All additions and signed multiplications are unbounded Python ints.
        width = (self.total.bit_length() + 7) // 8
        lane = bytearray(width * len(witnesses))
        columns = []
        for column in zip(*witnesses, strict=True):
            lane[::width] = bytes(column).translate(self.BYTE)
            columns.append(int.from_bytes(lane, "little"))
        offset = self.offset
        total = int.from_bytes(offset.to_bytes(width, "little") * len(witnesses), "little")
        for u, v, w in zip(self.u, self.v, self.w):
            total += (columns[u] ^ columns[v]) * w
        raw = total.to_bytes(len(lane), "little")
        return [int.from_bytes(raw[k:k + width], "little") - offset
                for k in range(0, len(raw), width)]


def graph(root, row, source=None):
    """Hash the canonical payload and, when requested, spool the exact solver input."""
    data = Graph(row)
    n, m = data.n, data.m
    digest = hashlib.sha256(f"{n}\n".encode("ascii"))
    last = count = 0
    incident = [0] * n
    with gzip.open(graph_path(root, row), "rb") as stream:
        header = stream.readline(65536)
        while header.startswith(b"#"):
            need(header.endswith(b"\n"), "graph comment")
            header = stream.readline(65536)
        need(header.endswith(b"\n") and list(map(int, header.split())) == [n, m], "header")
        if source is not None:
            source.write(f"{n} {m} {data.goal}\n".encode("ascii"))
        while chunk := stream.read(256 * 1024):
            if not chunk.endswith(b"\n"):
                chunk += stream.readline(128)
            need(chunk.endswith(b"\n"), "incomplete edge")
            digest.update(chunk)
            if source is not None:
                source.write(chunk)
            for line in io.BytesIO(chunk):
                i, j, w = map(int, line.split())
                key = i * (n + 1) + j
                need(1 <= i < j <= n and key > last, "unordered or invalid edge")
                need(0 < abs(w) <= 100_000_000, "weight range")
                incident[i - 1] += abs(w)
                incident[j - 1] += abs(w)
                data.add(i - 1, j - 1, w)
                last = key
                count += 1
    need(count == m, "wrong edge count")
    need(digest.hexdigest() == row["sha256"], f"graph hash {row['name']}")
    need(data.total <= 900_000_000 and max(incident) <= 200_000_000, "weight range")
    if source is not None:
        source.seek(0)
    return data

def normalized(line):
    return line[:-2] + b"\n" if line.endswith(b"\r\n") else line


def inspect_events(data, trace, read_signs):
    """Independently recompute every incumbent in small exact-integer batches."""
    trajectory = hashlib.sha256()
    transcript = hashlib.sha256()
    batch = max(1, min(128, (512 * 1024) // data.n))
    count = last_time = 0
    values, sides = [], []
    while raw := trace.readline(128):
        raw = normalized(raw)
        ts, claim = raw.split()
        sec, frac = ts.split(b".")
        elapsed = int(sec) * NANO + int(frac)
        value = int(claim)
        need(raw == f"{fixed(elapsed)} {value}\n".encode("ascii"), "trace format")
        need(0 < elapsed <= BUDGET * NANO and elapsed >= last_time, "invalid event time")
        need(not count or value > last_cut, "nonmonotonic trajectory")
        need(data.limit is None or value <= data.limit, "cut exceeds certified upper bound")
        side = read_signs(count)
        need(len(side) == data.n and side.count(b"+") + side.count(b"-") == data.n,
             "invalid signs")
        trajectory.update(raw)
        transcript.update(claim + b" " + side + b"\n")
        values.append(value)
        sides.append(side)
        if len(sides) == batch:
            need(data.cuts(sides) == values, "invalid cut")
            values.clear()
            sides.clear()
        count += 1
        last_time, last_cut = elapsed, value
    need(count, "empty trajectory")
    if sides:
        need(data.cuts(sides) == values, "invalid cut")
    need(last_cut >= 0, "negative final cut")
    cert = b"".join(f"{i + 1}\n".encode("ascii") for i, x in enumerate(side) if x == 43)
    summary = {
        "cut": last_cut,
        "best_ns": last_time,
        "side": sha(cert),
        "trace": trajectory.hexdigest(),
        "improvements": count,
        "events_sha256": transcript.hexdigest(),
    }
    return summary, cert


def elapsed_since(start):
    return time.perf_counter_ns() - start


def search(exe, mode, data, source, trace, witnesses, start):
    # The child receives the checked byte stream through a seekable file.
    # It has its own signal group. The watchdog sleeps until the deadline.
    flags = ({"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP}
             if os.name == "nt" else {"start_new_session": True})
    need(elapsed_since(start) < BUDGET * NANO, "input over budget")
    with tempfile.TemporaryFile(dir=workdir()) as err, subprocess.Popen(
        [str(exe), mode, "--events"], stdin=source, stdout=subprocess.PIPE,
        stderr=err, bufsize=65536, **flags,
    ) as child:
        timer = threading.Timer(max(0, BUDGET - elapsed_since(start) / NANO), child.kill)
        timer.daemon = True
        timer.start()
        try:
            while line := child.stdout.readline(data.n + 64):
                elapsed = elapsed_since(start)
                need(line.endswith(b"\n"), "truncated event")
                claim, side = line.split()
                need(len(side) == data.n, "invalid signs")
                need(normalized(line) == str(int(claim)).encode("ascii") + b" " + side + b"\n",
                     "event format")
                trace.write(fixed(elapsed).encode("ascii") + b" " + claim + b"\n")
                witnesses.write(side)
            rc = child.wait()
            need(elapsed_since(start) <= BUDGET * NANO, "solver over budget")
            err.seek(0)
            diagnostics = err.read(65537)
            details = diagnostics[:65536].decode("utf-8", errors="replace").strip()
            if len(diagnostics) > 65536:
                details += " [stderr truncated]"
            need(rc == 0, f"solver returned {rc}: {details[:300]}")
        except BaseException:
            child.kill()
            raise
        finally:
            timer.cancel()
            timer.join()
    trace.seek(0)
    witnesses.seek(0)
    summary, cert = inspect_events(data, trace, lambda i: witnesses.read(data.n))
    need(not witnesses.read(1), "extra witness")
    need(elapsed_since(start) <= BUDGET * NANO, "validation over budget")
    return summary, cert, details


def paths(out, name):
    return (out / "solutions" / (name + ".sol"),
            out / "trajectories" / (name + ".traj"))


def line_of(row):
    return (f"{row['name']},{row['cut']},{fixed(row['best_ns'])},"
            f"{fixed(row['wall_ns'])},,\n")


def trial(exe, root, out, row, witnesses):
    name = row["name"]
    side, traj = paths(out, name)
    need(not side.exists() and not traj.exists(), "would overwrite")
    start = time.perf_counter_ns()
    with tempfile.TemporaryFile(dir=workdir()) as source, tape() as trace:
        data = graph(root, row, source)
        summary, cert, details = search(exe, model(row), data, source, trace, witnesses, start)
        with side.open("xb") as stream:
            stream.write(cert)
            persist(stream)
        trace.seek(0)
        with traj.open("xb") as stream:
            shutil.copyfileobj(trace, stream, 65536)
            persist(stream)
    wall = elapsed_since(start)
    need(0 < summary["best_ns"] <= wall <= BUDGET * NANO, "invalid wall time or over budget")
    return {
        "name": name, "target": data.goal, "model": model(row),
        **summary, "wall_ns": wall, "details": details,
    }


def encoded(obj):
    return json.dumps(obj, separators=(",", ":"), allow_nan=False).encode("ascii")


def note_start(journal, i, name, metadata, binary):
    record = {"utc": stamp(), "start": i, "name": name,
              "index": INDEX_SHA, "meta": metadata, "exe": binary}
    with journal.open("ab") as stream:
        stream.write(encoded(record) + b"\n")
        persist(stream)


def note_end(journal, i, record, witnesses, n):
    # Preserve the JSON witness list without allocating a graph-sized line.
    fields = {k: v for k, v in record.items() if k != "details"}
    witnesses.seek(0)
    with journal.open("ab") as stream:
        stream.write(encoded({"utc": stamp(), "end": i, **fields})[:-1] + WITNESSES)
        for j in range(record["improvements"]):
            side = witnesses.read(n)
            need(len(side) == n, "incomplete witness tape")
            if j:
                stream.write(b",")
            stream.write(b'"' + side + b'"')
        need(not witnesses.read(1), "extra witness")
        stream.write(b'],"details":' + encoded(record["details"]) + b"}\n")
        persist(stream)


def parse_record(raw):
    obj = json.loads(raw)
    need(encoded(obj) == raw and isinstance(obj, dict), "noncanonical journal record")
    return obj


def prefix(stream):
    # Read a bounded look-ahead and seek back to the first witness.
    offset = stream.tell()
    part = stream.readline(4096)
    need(part, "unpaired launch: preserve the journal, do not repeat the run")
    index = part.find(WITNESSES)
    need(index >= 0, "incomplete journal entry")
    stream.seek(offset + index + len(WITNESSES))
    return parse_record(part[:index] + b"}")


def audit_one(root, out, row, record, stream):
    name = row["name"]
    need(record["name"] == name, "journal order")
    for field in ("target", "cut", "improvements", "best_ns", "wall_ns"):
        need(type(record[field]) is int, "journal number")
    need(record["target"] == target(row) and record["model"] == model(row), "input mismatch")
    need(0 < record["best_ns"] <= record["wall_ns"] <= BUDGET * NANO, "invalid wall time")
    need(0 < record["improvements"] and record["cut"] >= 0, "invalid result")
    data = graph(root, row)

    def read_signs(k):
        # JSON syntax is canonical here: a quoted run of n signs and a delimiter.
        delim = b'"]' if k + 1 == record["improvements"] else b'",'
        chunk = stream.read(data.n + 3)
        need(chunk.startswith(b'"') and chunk.endswith(delim), "journal witness framing")
        return chunk[1:-2]

    side, trace = paths(out, name)
    with trace.open("rb") as handle:
        calculated, cert = inspect_events(data, handle, read_signs)
    need(all(record[k] == v for k, v in calculated.items()), "witness or trace changed")
    need(side.stat().st_size <= 8 * data.n and side.read_bytes().replace(b"\r\n", b"\n") == cert,
         "incorrect final certificate")
    tail = normalized(stream.readline(1 << 20))
    need(tail.startswith(b',') and tail.endswith(b"\n"), "incomplete journal entry")
    obj = parse_record(b"{" + tail[1:-1])
    need(set(obj) == {"details"} and isinstance(obj["details"], str), "journal footer")


def explicit_replay(exe, root, row, expected):
    """An optional separate, read-only repeatability test after a complete audit."""
    start = time.perf_counter_ns()
    with tempfile.TemporaryFile(dir=workdir()) as source, tape() as trace, tape() as signs:
        data = graph(root, row, source)
        actual, _, _ = search(exe, model(row), data, source, trace, signs, start)
    for k in ("events_sha256", "side", "cut", "improvements"):
        need(actual[k] == expected[k], "replay mismatch")

def existing(root, out, journal, items, exe=None, replay=(), *, resume=False, min_free_mib=0):
    """Accept only a fully audited, contiguous prefix of the pinned index."""
    supplied = settings(out)
    binary = file_id(exe) if exe is not None else None
    binaries, selected = set(), {}
    lines = [HEADER]
    hits = improved = elapsed = count = 0
    gap = 0.0
    with journal.open("rb") as stream:
        while raw := stream.readline(4096):
            raw = normalized(raw)
            need(raw.endswith(b"\n"), "incomplete journal entry")
            need(count < len(items), "extra journal entry")
            row = items[count]
            before, after = parse_record(raw[:-1]), prefix(stream)
            for entry, key in ((before, "start"), (after, "end")):
                need(type(entry[key]) is int and entry[key] == count, "journal order")
                need(entry["name"] == row["name"], "journal order")
                utc = dt.datetime.fromisoformat(entry["utc"])
                need(utc.tzinfo == dt.UTC, "UTC timestamp")
            need(before["meta"] == supplied and before["index"] == INDEX_SHA, "metadata drift")
            need(re.fullmatch(r"[a-f0-9]{64}", before["exe"]), "invalid binary hash")
            binaries.add(before["exe"])
            need(len(binaries) == 1, "mixed executables")
            if binary is not None:
                need(before["exe"] == binary, "resumption executable mismatch")
            memory_gate(min_free_mib, count)
            audit_one(root, out, row, after, stream)
            if count in replay:
                selected[count] = after
            goal = target(row)
            hits += after["cut"] >= goal
            gap += (goal - after["cut"]) / goal
            improved += after["cut"] > int(row["best_known"] or 0)
            elapsed += after["wall_ns"]
            lines.append(line_of(after))
            count += 1

    names = {r["name"] for r in items[:count]}
    for folder, suffix in (("solutions", ".sol"), ("trajectories", ".traj")):
        actual = {p.name for p in (out / folder).iterdir()}
        need(actual == {name + suffix for name in names}, "extra or missing file")

    results = out / "results.csv"
    expected = "".join(lines)
    need(results.stat().st_size <= len(expected) + len(lines), "CSV mismatch")
    observed = results.read_bytes().replace(b"\r\n", b"\n").decode("ascii")
    if resume and observed != expected and count:
        # The only repairable tear is the CSV append after the last durable end.
        need(expected.startswith(observed) and observed.startswith("".join(lines[:-1])),
             "CSV mismatch")
        with results.open("a", encoding="ascii", newline="\n") as handle:
            handle.write(expected[len(observed):])
            persist(handle)
        observed = results.read_bytes().replace(b"\r\n", b"\n").decode("ascii")
    need(observed == expected, "CSV mismatch")
    if replay:
        need(exe and not resume and count == len(items) and set(selected) == set(replay),
             "replay needs a complete verified campaign")
        for i in sorted(selected):
            memory_gate(min_free_mib, i)
            need(file_id(exe) == binary, "replay executable mismatch")
            explicit_replay(exe, root, items[i], selected[i])
    if count:
        print(f"Verified {count}, at target {hits}, improved {improved}, "
              f"mean signed gap {gap / count:.6%}, total {elapsed / NANO:.3f}s", flush=True)
    return count, binaries


@contextlib.contextmanager
def exclusive_file(path):
    """A process lock disappears when its owner exits, even after a crash."""
    with path.open("rb") as handle:
        if os.name == "nt":
            import msvcrt

            # Lock beyond all data so this driver can also read and append.
            handle.seek(1 << 40)
            msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl

            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


@contextlib.contextmanager
def exclusive_session(journal):
    with exclusive_file(journal):
        stop = threading.Event()
        previous = signal.signal(signal.SIGINT, lambda *_: stop.set())
        try:
            yield stop
        finally:
            signal.signal(signal.SIGINT, previous)


def boundary(stop, done):
    if stop.is_set():
        print(f"Paused after {done} instances. Resume with the same inputs.", flush=True)
        raise SystemExit(130)


def start_campaign(root, out, journal, exe, *, min_free_mib=MIN_FREE_MIB, limit=None):
    need(min_free_mib >= 0 and (limit is None or limit >= 0), "negative limit")
    items = index(root)
    metadata, binary = settings(out), file_id(exe)
    results = out / "results.csv"
    for row in items:
        need(graph_path(root, row).is_file(), f"missing graph {row['name']}")
    if not journal.exists():
        need(not results.exists(), "missing journal")
        (out / "solutions").mkdir()
        (out / "trajectories").mkdir()
        with results.open("x", encoding="ascii", newline="\n") as stream:
            stream.write(HEADER)
            persist(stream)
        journal.touch(exist_ok=False)
    with exclusive_session(journal) as stop, exclusive_file(results):
        count, _ = existing(root, out, journal, items, exe, resume=True,
                            min_free_mib=min_free_mib)
        end = len(items) if limit is None else min(len(items), count + limit)
        for i in range(count, end):
            row = items[i]
            name = row["name"]
            pinned_index(root)
            need(settings(out) == metadata and file_id(exe) == binary, "input drift")
            need(graph_path(root, row).is_file(), f"missing graph {name}")
            need(all(not p.exists() for p in paths(out, name)), "would overwrite")
            with tape() as witnesses:
                boundary(stop, i)
                memory_gate(min_free_mib, i)
                boundary(stop, i)
                note_start(journal, i, name, metadata, binary)
                result = trial(exe, root, out, row, witnesses)
                pinned_index(root)
                need(settings(out) == metadata and file_id(exe) == binary, "input drift")
                note_end(journal, i, result, witnesses, int(row["n"]))
            with results.open("a", encoding="ascii", newline="\n") as stream:
                stream.write(line_of(result))
                persist(stream)
            if (i + 1) % 10 == 0 or result["wall_ns"] > 10 * NANO:
                print(f"{i + 1}/{len(items)} {name} {result['cut']}/{result['target']} "
                      f"{result['wall_ns'] / NANO:.4f}s", flush=True)
        boundary(stop, end)
        if end != len(items):
            print(f"Staged {end}/{len(items)}. No graph in progress.", flush=True)
        elif count != end:
            checked, _ = existing(root, out, journal, index(root), exe,
                                  min_free_mib=min_free_mib)
            need(checked == end, "partial campaign")
        return end


def verify_inputs(root, min_free_mib):
    """Check graph hashes and dimensions only. No solver or result files."""
    items = index(root)
    for i, row in enumerate(items):
        memory_gate(min_free_mib, i)
        graph(root, row)
    print(f"Verified all {len(items)} inputs against {INDEX_SHA}", flush=True)


def selftest(exe):
    """Optional solver integration smoke test using only synthetic graphs."""
    with tempfile.TemporaryDirectory(dir=workdir()) as tmp:
        base = Path(tmp)
        for folder in ("toy", "planted", "solutions", "trajectories"):
            (base / folder).mkdir()
        for family, name, n, opt in (
            ("toy", "cycle_8.1", 8, 8),
            ("toy", "clique_200.1", 200, 10_000),
            ("planted", "planted-loops-check", 8, 8),
            ("planted", "planted-wishart-check", 32, 256),
        ):
            payload = b"".join(
                f"{i} {j} 1\n".encode("ascii") for i in range(1, n) for j in range(i + 1, n + 1)
                if n in (32, 200) or j == i + 1 or (i == 1 and j == n)
            )
            row = dict(name=name, family=family, n=n, m=payload.count(b"\n"),
                       best_known=opt, reference_value=opt, upper_bound=opt, weights="unit",
                       sha256=sha(f"{n}\n".encode("ascii") + payload))
            content = f"# synthetic\n{n} {row['m']}\n".encode("ascii") + payload
            graph_path(base, row).write_bytes(gzip.compress(content, mtime=0))
            with tape() as witnesses:
                result = trial(exe, base, base, row, witnesses)
                need(result["cut"] == opt, "synthetic target")
                journal = base / (name + ".jsonl")
                note_end(journal, 0, result, witnesses, n)
                with journal.open("rb") as stream:
                    audit_one(base, base, row, prefix(stream), stream)
            explicit_replay(exe, base, row, result)
    print("Synthetic solver integration passed.")


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=["inputs", "run", "check", "selftest"])
    cli.add_argument("--instances", type=Path, default=Path("problems/maxcut/instances"))
    cli.add_argument("--out", type=Path)
    cli.add_argument("--journal", type=Path)
    cli.add_argument("--exe", type=Path)
    cli.add_argument("--limit", type=int, help="maximum NEW launches in this invocation")
    cli.add_argument("--min-free-mib", type=int, default=MIN_FREE_MIB,
                     help="pause below this much physical memory (default 1700, 0 disables)")
    cli.add_argument("--partial", action="store_true", help="allow a completed prefix in check")
    cli.add_argument("--replay", type=int, nargs="+", default=[],
                     help="explicitly rerun these zero-based indices after a full check")
    p = cli.parse_args(argv)
    need(p.min_free_mib >= 0, "negative memory limit")
    need(p.limit is None or p.action == "run" and p.limit >= 0, "invalid launch limit")
    need(not p.replay or p.action == "check" and not p.partial and p.exe,
         "replays need check, --exe and no --partial")
    need(not p.partial or p.action == "check", "--partial only applies to check")
    if p.action == "inputs":
        verify_inputs(p.instances, p.min_free_mib)
        return
    exe = p.exe.resolve(strict=True) if p.exe else None
    if p.action == "selftest":
        need(exe, "supply --exe")
        selftest(exe)
        return
    need(p.out and p.journal, "supply --out and --journal")
    if p.action == "run":
        need(exe, "supply --exe")
        start_campaign(p.instances, p.out, p.journal, exe,
                       min_free_mib=p.min_free_mib, limit=p.limit)
    else:
        items = index(p.instances)
        need(set(p.replay) <= set(range(len(items))), "invalid replay index")
        with exclusive_file(p.journal), exclusive_file(p.out / "results.csv"):
            count, _ = existing(p.instances, p.out, p.journal, items, exe, set(p.replay),
                                min_free_mib=p.min_free_mib)
        need(p.partial or count == len(items), "partial campaign")


if __name__ == "__main__":
    main()
