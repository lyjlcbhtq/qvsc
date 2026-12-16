"""Offline synthetic tests. No test opens a benchmark instance or runs a real solver."""

import csv
import gzip
import hashlib
import io
import json
import os
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

if __package__:
    from . import campaign as c
else:
    import campaign as c


META = """[submission]
method = "Prism"
paradigm = "classical"
time_limit_s = 900
runs_per_instance = 1
deterministic = true
[submission.environment]
threads = 1
"""
BODY = b"1 2 2\n1 3 -1\n2 3 2\n3 4 1\n"
FAKE = r"""
import sys
mode, flag = sys.argv[1:]
assert flag == '--events'
goal = {'general': 3, 'sparse': 5, 'dense': 5}[mode]
assert sys.stdin.readline().strip() == f'4 4 {goal}'
assert sys.stdin.read() == '1 2 2\n1 3 -1\n2 3 2\n3 4 1\n'
print('toy', file=sys.stderr)
print('0 ----', flush=True)
print('1 +---', flush=True)
print('4 -+--', flush=True)
print('5 -+-+', flush=True)
"""
POPEN = subprocess.Popen
STRESS = "--stress" in sys.argv
if STRESS:
    sys.argv.remove("--stress")


def canary(row, n, m, weights="integer"):
    return dict(row, family=row.get("family", "toy"), n=str(n), m=str(m), weights=weights, upper_bound="",
                reference_value="3", best_known="2")


class Arithmetic(unittest.TestCase):
    def test_exact_signed_packing(self):
        for left, right in [
            (1, -1), (126, -1), (127, -128), (128, -128),
            (32767, -32768), (32768, -32768), (100_000_000, -99_999_999),
        ]:
            g = c.Graph(canary({}, 3, 2))
            g.add(0, 1, left)
            g.add(1, 2, right)
            signs = [b"---", b"+--", b"++-", b"+-+", b"---", b"++-"] * 23
            expected = [0, left, right, left + right, 0, right] * 23
            self.assertEqual(g.cuts(signs), expected)
            for s, v in zip(signs[:6], expected[:6]):
                self.assertEqual(g.cuts([s]), [v])

    def test_masks_and_packed_agree_with_scalar(self):
        n = 41
        pairs = [(i, j, 1 if (i * 17 + j * 3) % 7 < 3 else -1)
                 for i in range(n) for j in range(i + 1, n)]
        signs = [bytes(43 if ((i + 3) * (k + 7)) % 23 < 10 else 45 for i in range(n))
                 for k in range(127)]
        reference = [sum(w for i, j, w in pairs if s[i] != s[j]) for s in signs]
        for kind in ("integer", "pm1"):
            g = c.Graph(canary({}, n, len(pairs), kind))
            self.assertEqual(g.masks, kind == "pm1")
            for u, v, w in pairs:
                g.add(u, v, w)
            self.assertEqual(g.cuts(signs), reference)

    def test_wide_sparse_columns(self):
        # A large, signed synthetic cut whose positive and negative terms cancel.
        n = 20000
        g = c.Graph(canary({}, n, n - 1, "pm1"))
        for k in range(n - 1):
            g.add(k, k + 1, 1 if k % 2 == 0 else -1)
        batch = [b"+-" * (n // 2), b"-" * n, b"--++" * (n // 4)] * 9
        self.assertEqual(g.cuts(batch), [1, 0, -9999] * 9)


class Campaign(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(dir=c.workdir())
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.out = self.root / "output"
        self.out.mkdir()
        self.meta = self.out / "submission.toml"
        self.meta.write_bytes(META.encode("ascii"))
        self.csv = self.out / "results.csv"
        self.journal = self.root / "campaign.jsonl"
        self.exe = Path(sys.executable).resolve()
        self.items = []
        for family, name, upper in [
            ("toy", "toy_4.0", ""),
            ("planted", "planted-loops-example", "5"),
            ("planted", "planted-wishart-example", "5"),
        ]:
            row = dict(name=name, family=family, tracks="all;synthetic", n="4", m="4",
                       weights="integer", best_known="2", reference_value="3",
                       upper_bound=upper, sha256=c.sha(b"4\n" + BODY))
            self.items.append(row)
            (self.root / family).mkdir(exist_ok=True)
            self.write_graph(row)
        self.index_path = self.root / "index.csv"
        self.pin()
        self.calls = []
        self.code = FAKE
        self.args = self.root, self.out, self.journal, self.exe
        self.enterContext(patch.object(subprocess, "Popen", self.fake_process))
        self.stdout = io.StringIO()
        self.enterContext(patch("sys.stdout", self.stdout))

    def write_graph(self, r, body=BODY, header=b"4 4\n"):
        content = b"# example\n# canonical\n" + header + body
        c.graph_path(self.root, r).write_bytes(gzip.compress(content, mtime=0))

    def pin(self):
        with self.index_path.open("w", newline="", encoding="ascii") as f:
            writer = csv.DictWriter(f, fieldnames=self.items[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(self.items)
        self.enterContext(patch.object(c, "COUNT", len(self.items)))
        self.enterContext(patch.object(c, "INDEX_SHA", c.sha(self.index_path.read_bytes())))

    def fake_process(self, cmd, **kw):
        self.assertEqual(cmd[0], str(self.exe))
        self.assertEqual(cmd[2:], ["--events"])
        self.calls.append(cmd[1])
        return POPEN([cmd[0], "-I", "-B", "-c", self.code, *cmd[1:]], **kw)

    def run_stage(self, limit=None, minimum=0):
        return c.start_campaign(*self.args, limit=limit, min_free_mib=minimum)

    def check(self, replay=()):
        return c.existing(self.root, self.out, self.journal, self.items, self.exe, replay)

    def cli(self, action, *extra):
        c.main([action, "--instances", str(self.root), "--out", str(self.out),
                "--journal", str(self.journal), "--exe", str(self.exe),
                "--min-free-mib", "0", *extra])

    def search(self, row=None):
        r = row or self.items[0]
        with tempfile.TemporaryFile(dir=c.workdir()) as source, c.tape() as tr, c.tape() as tape:
            data = c.graph(self.root, r, source)
            return c.search(self.exe, "general", data, source, tr, tape, time.perf_counter_ns())

    def test_membership_target_and_input_only(self):
        self.assertEqual(c.index(self.root), self.items)
        self.assertEqual(c.target(dict(self.items[0], reference_value="")), 2)
        self.assertEqual(c.target(dict(self.items[0], best_known="6")), 6)
        self.assertEqual(c.target(self.items[1]), 5)
        c.main(["inputs", "--instances", str(self.root), "--min-free-mib", "0"])
        self.assertEqual(self.calls, [])
        self.assertFalse(self.journal.exists())
        self.index_path.write_bytes(self.index_path.read_bytes().replace(b"\n", b"\r\n"))
        self.assertEqual(c.index(self.root), self.items)
        self.index_path.write_bytes(b"other")
        with self.assertRaisesRegex(ValueError, "QvsC"):
            c.index(self.root)
        for change in ({"tracks": "small"}, {"n": "20001"}, {"family": "../unsafe"},
                       {"name": "bad/name"}, {"name": "unknown", "family": "planted"}):
            with self.subTest(change=change):
                original = self.items[0]
                self.items[0] = dict(original, **change)
                self.pin()
                with self.assertRaises(ValueError):
                    c.index(self.root)
                self.items[0] = original

    def test_graph_contract(self):
        r = self.items[0]
        with self.assertRaisesRegex(ValueError, "graph hash"):
            c.graph(self.root, dict(r, sha256="0" * 64))
        for body in (BODY[:-1], BODY.replace(b"1 2 2", b"2 1 2"),
                     BODY.replace(b"1 3 -1", b"1 2 1"), BODY.replace(b"2 3 2", b"2 3 0"),
                     BODY.replace(b"2 3 2", b"2 3 100000001"), BODY + b"3 4 1\n",
                     BODY.replace(b"3 4 1", b"3 5 1"), b"1 2 2\n"):
            with self.subTest(body=body), self.assertRaises(ValueError):
                self.write_graph(r, body)
                c.graph(self.root, dict(r, sha256=c.sha(b"4\n" + body)))
        self.write_graph(r, header=b"4 3\n")
        with self.assertRaisesRegex(ValueError, "header"):
            c.graph(self.root, r)

    def test_complete_resume_and_replay(self):
        self.assertEqual(self.run_stage(), 3)
        self.assertEqual(self.run_stage(), 3)
        self.assertEqual(self.calls, ["general", "sparse", "dense"])
        with self.csv.open(encoding="ascii") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual([r["instance"] for r in rows], [r["name"] for r in self.items])
        for r in rows:
            self.assertEqual((r["reported_cut"], r["seed"], r["upper_bound"]), ("5", "", ""))
            self.assertTrue(0 < float(r["time_to_best_s"]) <= float(r["total_time_s"]) <= 900)
            side, trace = c.paths(self.out, r["instance"])
            self.assertEqual(side.read_bytes(), b"2\n4\n")
            with trace.open(encoding="ascii") as f:
                events = [line.split() for line in f]
            self.assertEqual([int(v) for _, v in events], [0, 1, 4, 5])
            self.assertEqual(r["time_to_best_s"], events[-1][0])
        with self.journal.open(encoding="ascii") as f:
            logs = [json.loads(line) for line in f]
        self.assertEqual(logs[1]["witnesses"], ["----", "+---", "-+--", "-+-+"])
        self.assertEqual(logs[1]["details"], "toy")
        self.assertEqual(self.check({0, 1, 2})[0], 3)
        self.assertEqual(self.calls, ["general", "sparse", "dense"] * 2)
        self.code = FAKE.replace("1 +---", "1 -+++")
        with self.assertRaisesRegex(ValueError, "replay mismatch"):
            self.check({0})

    def test_miss_is_kept(self):
        self.code = FAKE.split("print('4 -+--'")[0]
        self.run_stage()
        self.assertEqual(self.check()[0], 3)
        self.assertEqual(self.csv.read_text().count(",1,"), 3)

    def test_bad_events(self):
        for code, cause in [
            (FAKE.replace("1 +---", "2 +---"), "invalid cut"),
            (FAKE.replace("1 +---", "1 +x--"), "invalid signs"),
            (FAKE.replace("1 +---", "1 +--"), "invalid signs"),
            (FAKE.replace("1 +---", "0 ----"), "nonmonotonic"),
            (FAKE.replace("4 -+--", "0 ----"), "nonmonotonic"),
            ("print('5 -+-+', end='')", "truncated"),
            ("print('05 -+-+')", "event format"),
            ("raise SystemExit(1)", "solver returned"),
            ("pass", "empty trajectory"),
        ]:
            with self.subTest(cause=cause), self.assertRaisesRegex(ValueError, cause):
                self.code = code
                self.search()
        self.code = FAKE
        with self.assertRaisesRegex(ValueError, "certified upper"):
            self.search(dict(self.items[0], upper_bound="4"))

    def test_timeout_discards_early_incumbents(self):
        self.code = FAKE + "\nimport time; time.sleep(5)"
        with patch.object(c, "BUDGET", 0.3):
            with self.assertRaisesRegex(ValueError, "solver returned|over budget"):
                self.search()

    def test_clock_includes_input_and_final_sync(self):
        (self.out / "solutions").mkdir()
        (self.out / "trajectories").mkdir()
        clock = [0]
        original_graph, original_sync = c.graph, c.persist

        def slow_input(*args):
            clock[0] += 890 * c.NANO
            return original_graph(*args)

        def slow_sync(stream):
            original_sync(stream)
            clock[0] += 6 * c.NANO

        with (
            patch.object(c, "graph", slow_input),
            patch.object(c, "persist", slow_sync),
            patch.object(c.time, "perf_counter_ns", lambda: clock[0]),
            c.tape() as tape,
            self.assertRaisesRegex(ValueError, "over budget"),
        ):
            c.trial(self.exe, self.root, self.out, self.items[0], tape)
        self.assertEqual(clock[0], 902 * c.NANO)

    def test_interruption_torn_csv_and_relay(self):
        original = c.trial

        def interrupted(*args):
            signal.raise_signal(signal.SIGINT)
            return original(*args)

        with patch.object(c, "trial", interrupted), self.assertRaises(SystemExit) as stopped:
            self.run_stage()
        self.assertEqual(stopped.exception.code, 130)
        self.assertEqual(self.check()[0], 1)
        csv = self.csv.read_bytes()
        self.csv.write_bytes(csv[:-7])
        with self.assertRaisesRegex(ValueError, "CSV mismatch"):
            self.check()
        self.assertEqual(self.run_stage(0), 1)
        self.assertEqual(self.csv.read_bytes(), csv)
        self.assertEqual(len(self.calls), 1)
        self.assertEqual(self.run_stage(1), 2)
        self.csv.write_bytes(c.HEADER.encode("ascii"))
        with self.assertRaisesRegex(ValueError, "CSV mismatch"):
            self.run_stage(0)
        self.csv.write_bytes(csv)
        self.run_stage()
        self.assertEqual(self.calls, ["general", "sparse", "dense"])
        self.assertEqual(self.check()[0], 3)

    def test_limits_and_cli(self):
        self.cli("run", "--limit", "0")
        self.assertFalse(self.calls)
        self.cli("run", "--limit", "1")
        self.cli("check", "--partial")
        with self.assertRaisesRegex(ValueError, "partial campaign"):
            self.cli("check")
        with self.assertRaisesRegex(ValueError, "complete verified"):
            self.cli("check", "--replay", "0")
        with self.assertRaises(ValueError):
            self.cli("run", "--replay", "0")
        with self.assertRaises(ValueError):
            self.cli("run", "--limit", "-1")
        self.assertEqual(len(self.calls), 1)
        self.cli("run", "--limit", "1")
        self.assertEqual(len(self.calls), 2)
        self.cli("run", "--limit", "99")
        self.cli("check")
        self.assertEqual(len(self.calls), 3)

    def test_memory_pause_before_launch(self):
        with patch.object(c, "available_mib", return_value=1699):
            with self.assertRaises(SystemExit) as low:
                self.run_stage(minimum=1700)
        self.assertEqual(low.exception.code, 75)
        self.assertEqual(self.calls, [])
        self.assertEqual(self.journal.read_bytes(), b"")
        with patch.object(c, "available_mib", side_effect=[1700, 1699]):
            with self.assertRaises(SystemExit) as low:
                self.run_stage(minimum=1700)
        self.assertEqual(low.exception.code, 75)
        self.assertEqual(self.calls, ["general"])
        self.assertEqual(self.check()[0], 1)
        with patch.object(c, "available_mib", side_effect=OSError("unavailable")):
            with self.assertRaises(SystemExit):
                self.run_stage(minimum=1700)
        self.assertEqual(self.run_stage(), 3)
        self.assertEqual(self.calls, ["general", "sparse", "dense"])

    def test_failed_launch_is_not_retried(self):
        self.code = "raise SystemExit(17)"
        with self.assertRaisesRegex(ValueError, "solver returned 17"):
            self.run_stage()
        raw = self.journal.read_bytes()
        for action in ("run", "check"):
            with self.assertRaisesRegex(ValueError, "unpaired launch"):
                self.cli(action)
        self.assertEqual(self.journal.read_bytes(), raw)
        self.assertEqual(self.calls, ["general"])
        self.assertEqual(self.csv.read_text(), c.HEADER)

    def test_uncommitted_log_and_extra_files(self):
        self.run_stage()
        raw = self.journal.read_bytes()
        self.journal.write_bytes(raw[:-1])
        with self.assertRaisesRegex(ValueError, "incomplete journal"):
            self.run_stage()
        self.journal.write_bytes(raw)
        (self.out / "solutions" / "extra.sol").touch()
        with self.assertRaisesRegex(ValueError, "extra or missing"):
            self.run_stage()

    def test_lock_binary_and_mutation(self):
        self.run_stage()
        with c.exclusive_session(self.journal):
            with self.assertRaises(OSError):
                self.run_stage()
            with self.assertRaises(OSError):
                self.cli("check")
        with c.exclusive_file(self.csv), self.assertRaises(OSError):
            self.run_stage()
        with patch.object(c, "file_id", return_value="f" * 64):
            with self.assertRaisesRegex(ValueError, "resumption executable"):
                self.run_stage()
        side, trace = c.paths(self.out, self.items[0]["name"])
        for path, change in (
            (side, lambda b: b"4\n2\n"),
            (trace, lambda b: b.replace(b" 1\n", b" 2\n", 1)),
            (trace, lambda b: b[:-1]),
            (self.csv, lambda b: b + b"0\n"),
        ):
            original = path.read_bytes()
            path.write_bytes(change(original))
            with self.subTest(path=path), self.assertRaises(ValueError):
                self.run_stage()
            path.write_bytes(original)
        raw = self.journal.read_bytes()
        for old, new in (
            (b'"+---"', b'"----"'),      # different value
            (b'"+---"', b'"-+++"'),      # same value, opposite signs
            (b'"start":0', b'"start":1'),
            (b'"end":0', b'"end":true'),
            (b'"improvements":4', b'"improvements":3'),
            (b'"wall_ns":', b'"wall_ns":999999'),
        ):
            self.assertIn(old, raw)
            self.journal.write_bytes(raw.replace(old, new, 1))
            with self.subTest(old=old), self.assertRaises(ValueError):
                self.check()
        self.assertEqual(self.calls, ["general", "sparse", "dense"])

    def test_metadata_and_drift(self):
        for old, new in (
            ('"Prism"', '"Old"'), ('"classical"', '"quantum"'), ("threads = 1", "threads = 2"),
            ("true", "false"), ("instance = 1", "instance = 2"), ("900", "901"),
            ("[submission.environment]", "exact = true\n[submission.environment]"),
        ):
            self.meta.write_text(META.replace(old, new), encoding="ascii")
            with self.subTest(old=old), self.assertRaises(ValueError):
                self.run_stage()
        self.assertFalse(self.journal.exists())
        self.meta.write_text(META, encoding="ascii")
        self.run_stage(1)
        self.meta.write_text(META + "# changed\n", encoding="ascii")
        with self.assertRaisesRegex(ValueError, "metadata drift"):
            self.run_stage()
        self.assertEqual(len(self.calls), 1)

    def test_drift_after_launch_is_not_silently_committed(self):
        original = c.trial

        def change(*args):
            row = original(*args)
            self.meta.write_text(META + "# changed\n", encoding="ascii")
            return row

        with patch.object(c, "trial", change), self.assertRaisesRegex(ValueError, "input drift"):
            self.run_stage()
        self.meta.write_bytes(META.encode("ascii"))
        with self.assertRaisesRegex(ValueError, "unpaired launch"):
            self.run_stage()
        self.assertEqual(self.calls, ["general"])
        self.assertEqual(self.csv.read_text(), c.HEADER)

    def test_another_process_cannot_take_the_lease(self):
        self.run_stage(0)
        child = """
import sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import campaign as c
try:
    with c.exclusive_file(Path(sys.argv[2])):
        raise SystemExit(4)
except OSError:
    pass
"""
        with c.exclusive_session(self.journal):
            with POPEN([str(self.exe), "-I", "-B", "-c", child, str(Path(c.__file__).parent),
                        str(self.journal)]) as process:
                self.assertEqual(process.wait(timeout=10), 0)
        self.assertEqual(self.run_stage(1), 1)
        self.assertEqual(self.calls, ["general"])

    def test_progress(self):
        original = self.items[0]
        self.items = [dict(original, name=f"example-{i}") for i in range(11)]
        for row in self.items:
            self.write_graph(row)
        self.pin()
        trial = c.trial

        def slow(*args):
            result = trial(*args)
            if result["name"] == "example-3":
                result["wall_ns"] = 11 * c.NANO
            return result

        with patch.object(c, "trial", slow):
            self.run_stage()
        lines = [line for line in self.stdout.getvalue().split("\n") if "/11 " in line]
        self.assertEqual([s.split()[0] for s in lines], ["4/11", "10/11"])

    def test_selftest_integration_protocol(self):
        self.code = r"""
import sys
n, m, target = map(int, sys.stdin.readline().split())
assert sum(1 for _ in sys.stdin) == m
print(target, '-+' * (n // 2))
"""
        self.cli("selftest")
        self.assertEqual(self.calls, ["general"] * 4 + ["sparse"] * 2 + ["dense"] * 2)

    def test_large_streamed_witness_journal(self):
        n = 20_000
        content = b"".join(f"{v} {v + 1} 1\n".encode("ascii") for v in range(1, n, 2))
        r = canary(self.items[0], n, n // 2, "unit")
        r["sha256"] = c.sha(f"{n}\n".encode("ascii") + content)
        self.write_graph(r, content, f"{n} {n // 2}\n".encode("ascii"))
        self.items = [r]
        self.pin()
        self.code = r"""
import sys
n, m, target = map(int, sys.stdin.readline().split())
assert sum(1 for _ in sys.stdin) == m
sys.stderr.write('diagnostic ' * 15000)
for k in range(141):
    print(k, '+-' * k + '-' * (n - 2*k), flush=True)
"""
        self.assertEqual(self.run_stage(), 1)
        self.assertGreater(self.journal.stat().st_size, 2_800_000)
        self.assertEqual(self.check()[0], 1)
        side, trace = c.paths(self.out, r["name"])
        with side.open(encoding="ascii") as s, trace.open(encoding="ascii") as t:
            self.assertEqual((sum(1 for _ in s), sum(1 for _ in t)), (140, 141))
        self.assertEqual(self.calls, ["general"])

    @unittest.skipUnless(STRESS, "add --stress for the 1,999,000-edge synthetic stream")
    def test_dense_maximum(self):
        n, m = 2000, 1_999_000
        r = canary(self.items[0], n, m, "unit")
        h = hashlib.sha256(f"{n}\n".encode("ascii"))
        with gzip.open(c.graph_path(self.root, r), "wb", compresslevel=1) as stream:
            stream.write(f"# synthetic\n{n} {m}\n".encode("ascii"))
            for u in range(1, n):
                if u % 128 == 0:
                    c.memory_gate(1640, u)
                row = b"".join(f"{u} {v} 1\n".encode("ascii") for v in range(u + 1, n + 1))
                stream.write(row)
                h.update(row)
        c.memory_gate(1640, n)
        r["sha256"] = h.hexdigest()
        with tempfile.TemporaryFile(dir=c.workdir()) as source:
            g = c.graph(self.root, r, source)
            self.assertEqual(source.readline(), f"{n} {m} 3\n".encode("ascii"))
            self.assertEqual(hashlib.file_digest(source, "sha256").hexdigest(),
                             self.payload_hash())
        ks = list(range(0, n // 2 + 1, 17))
        sides = [b"+" * k + b"-" * (n - k) for k in ks]
        self.assertEqual(g.cuts(sides), [k * (n - k) for k in ks])

    def payload_hash(self):
        with gzip.open(c.graph_path(self.root, self.items[0]), "rb") as f:
            f.readline()
            f.readline()
            h = hashlib.sha256()
            while part := f.read(1 << 18):
                h.update(part)
        return h.hexdigest()


if __name__ == "__main__":
    unittest.main()
