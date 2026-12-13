"""Synthetic checks only. Set ODDWEAVE_TEST_EXE for executable integration."""
from pathlib import Path
from types import SimpleNamespace
from unittest import TestCase, main
from unittest.mock import patch
import contextlib
import csv
import gzip
import io
import os
import tempfile

import campaign as c

SAMPLE = b"# provenance comment\n2 4\n1 2 3\n4 5 # row one\n2 1 1 2 3\n# ignored\n"
A = [([1,2,3,4],5), ([2,1,1,2],3)]
B = [([2,2,2,2],3), ([2,2,2,2],5)]


class Test(TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base=Path(self.tmp.name)
        (self.base/"hidden").mkdir()
        self.a=self.put(0,SAMPLE)
        self.b=self.put(1,c.encode(B))

    def put(self,i,data):
        name=f"msh_02_010_{i:03d}"
        p=self.base/"hidden"/(name+".dat.gz")
        p.write_bytes(gzip.compress(data,mtime=0))
        return dict(name=name,family="hidden",m=2,n=4,D=10,sha256=c.digest(data))

    def test_load_drop_comments(self):
        self.assertEqual(c.matrix(self.base,self.a),A)
        self.assertEqual(c.encode(A),b"2 4\n1 2 3 4 5\n2 1 1 2 3\n")

    def test_bad_files(self):
        for item in (dict(self.a,sha256="0"*64),dict(self.a,n=5),dict(self.a,D=4),
                     dict(self.a,name="../x"),dict(self.a,family="qoblib")):
            with self.assertRaises(ValueError):
                c.matrix(self.base,item)

    def test_integer_residual(self):
        self.assertEqual(c.stats(A,"1001")["l1"],1)
        self.assertEqual(c.stats(A,"0110")["l1"],1)
        self.assertEqual(c.stats(A,"1010")["l1"],1)
        self.assertEqual(c.stats(A,"0101")["l1"],1)
        self.assertEqual(c.stats(A,"0000")["l1"],8)
        self.assertEqual(c.parse(A,b"8 0000\n1 1001\n"),("1001",[8,1]))

    def test_reject_output(self):
        for payload in (b"",b"0 1010\n",b"1 1001\n1 0110\n",b"1 1001\n8 0000\n",
                        b"3 20\n",b"8 0000",b"8 0002\n",b"1 10\n"):
            with self.assertRaises(ValueError):
                c.parse(A,payload)

    def test_start_stop(self):
        journal=self.base/"foo.jsonl"
        spec=dict(type="config",limit_s=2,effort=1)
        c.emit(journal,spec,True)
        self.assertEqual(c.read_records(journal,spec,[self.a]),[])
        with self.assertRaises(FileExistsError):
            c.emit(journal,spec,True)
        with self.assertRaises(ValueError):
            c.read_records(journal,dict(spec,effort=2),[self.a])
        c.emit(journal,dict(type="start",name=self.a["name"]))
        with self.assertRaisesRegex(ValueError,"unclosed"):
            c.read_records(journal,spec,[self.a])
        c.emit(journal,dict(type="finish",name=self.a["name"],total_time_ns=150,time_to_target_ns=140,
                            events=[8,0],l1=0))
        self.assertEqual(len(c.read_records(journal,spec,[self.a])),1)
        with self.assertRaises(ValueError):
            c.read_records(journal,spec,[self.b])

    def test_registry(self):
        expect=c.expected()
        self.assertEqual(len(expect),72)
        path=self.base/"trial.csv"
        with path.open("w",encoding="ascii",newline="") as f:
            w=csv.writer(f)
            w.writerow(["family","name","m","n","D","sha256"])
            for k,v in expect.items():
                w.writerow(["hidden",k,*v,"0"*64])
        with self.assertRaisesRegex(ValueError,"collection changed"):
            c.registry(path)
        with path.open("a",encoding="ascii") as f:
            f.write("hidden,msh_99_999_999,99,99,999,wrong\n")
        with self.assertRaisesRegex(ValueError,"duplicate"):
            c.registry(path)

    def test_integer_time(self):
        self.assertEqual(c.sec(3*c.NS+7),"3.000000007")
        self.assertEqual(c.record_fields(dict(name="unsolved",total_time_ns=99,time_to_target_ns=None)),
                         ["unsolved","","0.000000099"])
        self.assertTrue(c.memory_ok(0))
        self.assertTrue(c.memory_ok(2))

    def test_end_to_end(self):
        exe=os.environ.get("ODDWEAVE_TEST_EXE")
        if not exe:
            self.skipTest("set ODDWEAVE_TEST_EXE for integration")
        # The vector 1001 satisfies C, while every left-hand side in B is even.
        v=self.put(2,c.encode([([1,2,3,4],5),([2,1,1,2],4)]))
        inputs=[v,self.b]
        index=self.base/"toy.csv"
        index.write_text("synthetic only\n")
        a=SimpleNamespace(exe=Path(exe),index=index,out=self.base/"output",journal=self.base/"log",
            action="run",effort=0,limit=10,free_mb=0,replay=None)
        with patch.object(c,"registry",return_value=inputs),contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(c.campaign(a),0)
            old=a.journal.read_bytes()
            self.assertEqual(c.campaign(a),0)
            self.assertEqual(a.journal.read_bytes(),old)
            a.action="check"
            a.replay=[0,1]
            self.assertEqual(c.campaign(a),0)
            rows=c.read_records(a.journal,c.config(a.exe,a.effort,a.limit),inputs)
            self.assertEqual([r["l1"] for r in rows],[0,2])
            self.assertEqual(c.summarize(rows)["at_target"],1)
            c.sol(a.out,v).write_text("0000\n",encoding="ascii")
            with self.assertRaisesRegex(ValueError,"witness differs"):
                c.campaign(a)


if __name__=="__main__":
    main()
