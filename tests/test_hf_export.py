import csv
import hashlib
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from qvsc import hf_export


class HfExportTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.out = Path(cls.tmp.name) / "hf"
        cls.stats = hf_export.build(cls.out)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_card_is_filled(self):
        card = (self.out / "README.md").read_text(encoding="utf-8")
        self.assertNotIn("$", card.split("---", 2)[2].replace("$ ", ""))
        self.assertIn("10.5281/zenodo.24590732", card)
        # the Hub rejects the whole upload if license_link is not an https URL
        meta = card.split("---", 2)[1]
        link = next(l for l in meta.splitlines() if l.startswith("license_link:")).split(":", 1)[1].strip()
        self.assertTrue(link.startswith("https://"), link)
        for p in ("mis", "maxcut", "ksat", "labs", "marketsplit"):
            self.assertIn(f"path: {p}/", card)

    def test_config_files_exist(self):
        for path in ("mis/instances/index.csv", "maxcut/instances/index.csv", "ksat/instances/index.csv.gz",
                     "labs/instances/index.csv", "marketsplit/instances/index.csv", "LICENSES.md", "LICENSE", "CITATION.cff"):
            self.assertTrue((self.out / path).exists(), path)
        for p in ("mis", "maxcut", "ksat", "labs", "marketsplit"):
            with open(self.out / p / "results.csv", newline="") as fh:
                rows = list(csv.DictReader(fh))
            self.assertEqual(len(rows), self.stats[f"{p}_results"])
            self.assertTrue(all(r["submission"] for r in rows))

    def test_ksat_formulas_not_redistributed(self):
        self.assertEqual(sorted(p.name for p in (self.out / "ksat" / "instances").iterdir()),
                         ["SOURCES.md", "index.csv.gz"])
        self.assertFalse(list(self.out.rglob("*.cnf")))

    def test_every_graph_exported(self):
        # every MIS graph except those QvsC must not redistribute (FETCH.csv: source without a licence)
        from qvsc.hf_export import not_redistributed
        skip = not_redistributed()
        self.assertTrue(skip)
        self.assertFalse([p for p in (self.out / "mis" / "instances").rglob("*.gph.gz") if p.name in skip])
        self.assertEqual(len(list((self.out / "mis" / "instances").rglob("*.gph.gz"))),
                         self.stats["mis_instances"] - len(skip))
        graphs = list((self.out / "maxcut" / "instances").rglob("*.mc.gz"))
        topologies = list((self.out / "maxcut" / "instances" / "topologies").glob("*.mc.gz"))
        self.assertEqual(len(graphs) - len(topologies), self.stats["maxcut_instances"])

    def test_refuses_planted_solution(self):
        bad = self.out / "mis" / "leak.sol"
        bad.write_text("1\n2\n")
        digest = hashlib.sha256(bad.read_bytes()).hexdigest()
        with mock.patch.object(hf_export, "planted_hashes", return_value={digest}):
            with self.assertRaises(SystemExit):
                hf_export.safety_check([bad], self.out)
        bad.unlink()

    def test_marketsplit_hidden_hashes_are_guarded(self):
        import csv
        with open(hf_export.PROBLEMS / "marketsplit" / "instances" / "hidden.csv") as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual(len(rows), 72)
        # only solutions found by a published submission (found_by) may be exported: 4 by solvediophant
        # (07/12/2026) and 6 by OddWeave (PR #37); raise this bound only when a new one is accepted
        self.assertLessEqual(sum(1 for r in rows if r["found_by"]), 10)
        digests = {r["solution_sha256"] for r in rows if not r["found_by"]}
        self.assertTrue(digests <= hf_export.planted_hashes())

    def test_refuses_secret_names(self):
        with self.assertRaises(SystemExit):
            hf_export.safety_check([self.out / "maxcut" / "planted_seed.txt"], self.out)


if __name__ == "__main__":
    unittest.main()
