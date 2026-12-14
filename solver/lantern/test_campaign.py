"""Offline synthetic tests. Never imports or reads a benchmark instance."""

import csv
import gzip
import io
import json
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
time_limit_s = 300
runs_per_instance = 1
deterministic = true
[submission.environment]
threads = 1
"""
FAKE = """
import sys
mode, flag = sys.argv[1:]
assert flag == '--events'
goal = {'general': 3, 'sparse': 5, 'dense': 5}[mode]
assert sys.stdin.readline().strip() == f'4 4 {goal}'
assert sys.stdin.read() == '1 2 2\\n1 3 -1\\n2 3 2\\n3 4 1\\n'
print('toy', file=sys.stderr)
print('0 ----', flush=True)
print('1 +---', flush=True)
print('4 -+--', flush=True)
print('5 -+-+', flush=True)
"""
POPEN = subprocess.Popen


class Campaign(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.out = self.root / "output"
        self.out.mkdir()
        self.meta = self.out / "submission.toml"
        self.meta.write_text(META, encoding="ascii")
        self.csv = self.out / "results.csv"
        self.journal = self.root / "campaign.jsonl"
        self.exe = Path(sys.executable)
        self.items = []
        for family, name, upper in [
            ("toy", "toy_4.0", ""),
            ("planted", "planted-loops-example", "5"),
            ("planted", "planted-wishart-example", "5"),
        ]:
            folder = self.root / family
            folder.mkdir(exist_ok=True)
            data = b"# comment\nc an edge list\n% test\n4 4\n3 4\n2 1 2\n3 1 -1\n2 3 2 # note\n"
            (folder / (name + ".mc.gz")).write_bytes(gzip.compress(data, mtime=0))
            self.items.append(dict(
                name=name, family=family, tracks="all;gate-scale", n="4", m="4",
                best_known="2", reference_value="3", upper_bound=upper,
                sha256=c.sha(b"4\n1 2 2\n1 3 -1\n2 3 2\n3 4 1\n"),
            ))
        self.index_path = self.root / "index.csv"
        self.write_index()
        self.enterContext(patch.object(c, "COUNT", len(self.items)))
        self.enterContext(patch.object(c, "INDEX_SHA", c.sha(self.index_path.read_bytes())))
        self.enterContext(patch.object(subprocess, "Popen", self.fake_process))
        self.calls = []
        self.code = FAKE
        self.args = self.root, self.out, self.journal, self.exe
        self.enterContext(patch("sys.stdout", io.StringIO()))

    def write_index(self):
        with self.index_path.open("w", newline="", encoding="ascii") as f:
            writer = csv.DictWriter(f, fieldnames=self.items[0], lineterminator="\n")
            writer.writeheader()
            writer.writerow(dict(self.items[0], n="157", tracks="all;not-gate-scale"))
            writer.writerows(self.items)

    def fake_process(self, cmd, **kw):
        self.assertEqual(cmd[0], str(self.exe))
        self.assertEqual(cmd[2:], ["--events"])
        self.calls.append(cmd[1])
        return POPEN([cmd[0], "-I", "-B", "-c", self.code, *cmd[1:]], **kw)

    def check(self, replay=()):
        return c.existing(self.root, self.out, self.journal, self.items, self.exe, replay)

    def search(self, row=None):
        data = c.graph(self.root, row or self.items[0])
        return c.search(self.exe, "general", data, time.perf_counter_ns())

    def test_membership_and_digest(self):
        self.assertEqual(c.index(self.root), self.items)
        self.assertEqual(c.target(dict(self.items[0], reference_value="")), 2)
        self.assertEqual(c.target(dict(self.items[0], best_known="6")), 6)
        self.assertEqual(c.target(self.items[1]), 5)
        self.index_path.write_bytes(self.index_path.read_bytes().replace(b"\n", b"\r\n"))
        self.assertEqual(c.index(self.root), self.items)
        self.items[0]["tracks"] = "all;not-gate-scale"
        self.write_index()
        with self.assertRaisesRegex(ValueError, "revision"):
            c.index(self.root)
        with patch.object(c, "INDEX_SHA", c.sha(self.index_path.read_bytes())):
            with self.assertRaisesRegex(ValueError, "membership"):
                c.index(self.root)
        with self.assertRaisesRegex(ValueError, "graph hash"):
            c.graph(self.root, dict(self.items[0], sha256="0" * 64))

    def test_complete_resume_and_replay(self):
        c.start_campaign(*self.args)
        c.start_campaign(*self.args)
        self.assertEqual(self.calls, ["general", "sparse", "dense"])
        with self.csv.open(encoding="ascii") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual([r["instance"] for r in rows], [r["name"] for r in self.items])
        for r in rows:
            self.assertEqual((r["reported_cut"], r["seed"], r["upper_bound"]), ("5", "", ""))
            self.assertTrue(0 < float(r["time_to_best_s"]) <= float(r["total_time_s"]) <= 300)
            side, trace = c.paths(self.out, r["instance"])
            self.assertEqual(side.read_text(), "2\n4\n")
            events = [line.split() for line in trace.read_text().splitlines()]
            self.assertEqual([int(v) for _, v in events], [0, 1, 4, 5])
            self.assertEqual(r["time_to_best_s"], events[-1][0])
        self.assertEqual(self.check({0, 1, 2})[0], 3)
        self.assertEqual(self.calls, ["general", "sparse", "dense"] * 2)
        # Complementing an intermediate cut preserves its value but changes replay.
        self.code = FAKE.replace("1 +---", "1 -+++")
        with self.assertRaisesRegex(ValueError, "replay mismatch"):
            self.check({0})

    def test_miss_is_kept(self):
        self.code = FAKE.split("print('4 -+--'")[0]
        c.start_campaign(*self.args)
        self.assertEqual(self.check()[0], 3)
        self.assertEqual(self.csv.read_text().count(",1,"), 3)

    def test_bad_events(self):
        for code, cause in [
            (FAKE.replace("1 +---", "2 +---"), "invalid cut"),
            (FAKE.replace("1 +---", "1 +x--"), "invalid signs"),
            (FAKE.replace("1 +---", "0 ----"), "nonmonotonic"),
            (FAKE.replace("4 -+--", "0 ----"), "nonmonotonic"),
            ("print('5 -+-+', end='')", "truncated"),
            ("raise SystemExit(1)", "solver returned"),
            ("pass", "empty trajectory"),
        ]:
            with self.subTest(cause=cause), self.assertRaisesRegex(ValueError, cause):
                self.code = code
                self.search()
        self.code = FAKE
        with self.assertRaisesRegex(ValueError, "certified upper"):
            self.search(dict(self.items[0], upper_bound="4"))

    def test_overrun_cannot_report_early_witness(self):
        self.code = FAKE + "\nimport time; time.sleep(10)"
        with patch.object(c, "BUDGET", 0.25):
            with self.assertRaisesRegex(ValueError, "solver returned|over budget"):
                self.search()

    def test_clock_includes_input_and_final_sync(self):
        (self.out / "solutions").mkdir()
        (self.out / "trajectories").mkdir()
        clock = [0]
        original_graph, original_sync = c.graph, c.persist

        def slow_input(*args):
            clock[0] += 298 * c.NANO
            return original_graph(*args)

        def slow_sync(stream):
            original_sync(stream)
            clock[0] += 2 * c.NANO

        # Solver finishes under budget. Both input and output are timed.
        with (
            patch.object(c, "graph", slow_input),
            patch.object(c, "persist", slow_sync),
            patch.object(c.time, "perf_counter_ns", lambda: clock[0]),
            self.assertRaisesRegex(ValueError, "over budget"),
        ):
            c.trial(self.exe, self.root, self.out, self.items[0])
        self.assertEqual(clock[0], 302 * c.NANO)

    def test_interruption_and_torn_csv(self):
        original = c.trial

        def interrupted(*args):
            signal.raise_signal(signal.SIGINT)
            return original(*args)

        with patch.object(c, "trial", interrupted), self.assertRaises(SystemExit) as stopped:
            c.start_campaign(*self.args)
        self.assertEqual(stopped.exception.code, 130)
        self.assertEqual(self.check()[0], 1)
        self.csv.write_bytes(self.csv.read_bytes()[:-7])
        with self.assertRaisesRegex(ValueError, "CSV mismatch"):
            self.check()
        c.start_campaign(*self.args)
        self.assertEqual(self.calls, ["general", "sparse", "dense"])
        self.assertEqual(self.check()[0], 3)

    def test_failed_launch_is_not_retried(self):
        self.code = "raise SystemExit(17)"
        with self.assertRaisesRegex(ValueError, "solver returned 17"):
            c.start_campaign(*self.args)
        with self.assertRaisesRegex(ValueError, "unpaired launch"):
            c.start_campaign(*self.args)
        self.assertEqual(self.calls, ["general"])
        self.assertEqual(self.csv.read_text(), c.HEADER)

    def test_uncommitted_log_and_extra_files(self):
        c.start_campaign(*self.args)
        raw = self.journal.read_bytes()
        self.journal.write_bytes(raw[:-1])
        with self.assertRaisesRegex(ValueError, "incomplete journal"):
            c.start_campaign(*self.args)
        self.journal.write_bytes(raw)
        (self.out / "solutions" / "extra.sol").touch()
        with self.assertRaisesRegex(ValueError, "extra or missing"):
            self.check()

    def test_corruption_and_exclusive_lock(self):
        c.start_campaign(*self.args)
        with c.exclusive_session(self.journal), self.assertRaises(OSError):
            c.start_campaign(*self.args)
        with patch.object(c, "file_id", return_value="f" * 64):
            with self.assertRaisesRegex(ValueError, "resumption executable"):
                c.start_campaign(*self.args)
        side, trace = c.paths(self.out, self.items[0]["name"])
        for path in (side, trace, self.csv):
            original = path.read_bytes()
            path.write_bytes(original + b"0\n")
            with self.assertRaisesRegex(ValueError, "witness changed|CSV mismatch"):
                c.start_campaign(*self.args)
            path.write_bytes(original)
        log = [json.loads(line) for line in self.journal.read_text().splitlines()]
        log[1]["witnesses"][1] = "----"
        self.journal.write_text("".join(json.dumps(r) + "\n" for r in log))
        with self.assertRaisesRegex(ValueError, "invalid cut"):
            self.check()

    def test_budget_and_metadata(self):
        for changed in ("threads = 2", "deterministic = false", "runs_per_instance = 2",
                        "time_limit_s = 301"):
            field = changed.split(" = ")[0]
            original = next(line for line in META.splitlines() if line.startswith(field))
            self.meta.write_text(META.replace(original, changed))
            with self.subTest(changed=changed), self.assertRaises(ValueError):
                c.start_campaign(*self.args)
        self.assertFalse(self.journal.exists())


if __name__ == "__main__":
    unittest.main()
