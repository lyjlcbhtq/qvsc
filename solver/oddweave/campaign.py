"""OddWeave: a reproducible, offline, one-pass driver for QvsC Market Split.

The registry checksum covers the ordered names and SHA-256 digests of the 72
hidden instances at qvsc-bench/qvsc 8eaafb4. It does not contain any rows,
solutions or planted-solution hashes. No QOBLIB instances are read.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys
import time

REGISTRY = "896d1746a8133bf4e411948b772bfae56da81cd8303722250bc0b0847d7c96fc"
HEAD = ["instance", "time_to_target_s", "total_time_s"]
FIELDS = {"name", "family", "m", "n", "D", "sha256"}
NS = 1_000_000_000


def require(test, reason):
    if not test:
        raise ValueError(reason)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def utc():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="milliseconds")


def expected():
    return {f"msh_{m:02d}_{w:03d}_{j:03d}": (m, 10 * (m-1), w)
            for m in range(10, 16) for w in (50, 100, 200) for j in range(4)}


def registry(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        require(FIELDS <= set(reader.fieldnames or []), "registry columns")
        items = [r for r in reader if r["family"] == "hidden"]
    exact = expected()
    require(len(items) == len(exact) and {r["name"] for r in items} == set(exact),
            "duplicate or missing instance")
    items.sort(key=lambda r: r["name"])
    for r in items:
        require((int(r["m"]), int(r["n"]), int(r["D"])) == exact[r["name"]], "registry shape")
        require(re.fullmatch("[0-9a-f]{64}", r["sha256"]), "invalid digest")
    names = "".join(f"{r['name']} {r['sha256']}\n" for r in items)
    require(digest(names.encode("ascii")) == REGISTRY, "instance collection changed")
    return items


def matrix(root, item):
    name = item["name"]
    require(item["family"] == "hidden" and re.fullmatch(r"msh_\d{2}_\d{3}_\d{3}", name),
            "only the hidden track is in scope")
    with gzip.open(root / "hidden" / (name + ".dat.gz"), "rb") as f:
        raw = f.read(250001)
    require(0 < len(raw) <= 250000 and digest(raw) == item["sha256"], "bad instance file")
    # Strip every comment, including any trailing annotation, before tokenization.
    tokens = [t for line in raw.splitlines() for t in line.split(b"#", 1)[0].split()]
    values = [int(t) for t in tokens]
    m, n, width = (int(item[k]) for k in ("m", "n", "D"))
    require(values[:2] == [m,n] and len(values) == 2 + m * (n+1), "wrong size")
    rows = []
    for k in range(m):
        p = 2 + k * (n+1)
        a, b = values[p:p+n], values[p+n]
        require(min(a) >= 0 and max(a) < width and 0 <= b <= sum(a), "bad input values")
        rows.append((a,b))
    return rows


def encode(rows):
    body = [f"{len(rows)} {len(rows[0][0])}"]
    for row,b in rows:
        body.append(" ".join(map(str, row+[b])))
    return ("\n".join(body)+"\n").encode("ascii")


def evaluate(rows, bits):
    require(len(bits) == len(rows[0][0]) and set(bits) <= {"0","1"}, "invalid witness")
    used = [j for j,v in enumerate(bits) if v == "1"]
    return [b-sum(a[j] for j in used) for a,b in rows]


def stats(rows,bits):
    r = evaluate(rows,bits)
    l1 = sum(map(abs,r))
    return {"l1": l1, "violated": sum(x != 0 for x in r), "sum_sq": sum(x*x for x in r),
            "scale": sum(b for a,b in rows)}


def parse(rows, stdout):
    prev = None
    steps = []
    chosen = None
    require(stdout.endswith(b"\n"), "missing complete output")
    for line in stdout.decode("ascii").splitlines():
        s,bits = line.split()
        value = int(s)
        require(value == sum(map(abs,evaluate(rows,bits))), "wrong residual")
        require(prev is None or value < prev, "not a strict improvement")
        steps.append(value)
        chosen,prev = bits,value
    require(chosen is not None, "empty output")
    return chosen, steps


def sec(t):
    return f"{t//NS}.{t%NS:09d}"


def emit(history, line, create=False):
    event = dict(utc=utc(), **line)
    with history.open("x" if create else "a", encoding="utf8",newline="\n") as h:
        h.write(json.dumps(event,separators=(",",":"))+"\n")
        h.flush()
        os.fsync(h.fileno())
    return event


def config(exe, effort, cap):
    return dict(type="config", registry=REGISTRY, executable=digest(exe.read_bytes()),
                driver=digest(Path(__file__).read_bytes()), effort=effort, limit_s=cap)


def invoke(root, item, exe, effort, cap, output=None):
    # Charge decompression, integrity check, parse, canonicalization, process
    # creation, every search and integer validation. The solver exits at
    # the first zero. Use the time we have *verified* that result, including
    # process exit and validation, not a faster internal timestamp.
    start = time.perf_counter_ns()
    rows = matrix(root,item)
    data = encode(rows)
    available = cap-(time.perf_counter_ns()-start)/NS
    require(available > 0, "no remaining budget")
    proc = subprocess.run([str(exe),str(effort)],input=data,capture_output=True,timeout=available,check=True)
    bits, events = parse(rows,proc.stdout)
    result = stats(rows,bits)
    reached = time.perf_counter_ns()-start
    witness = (bits+"\n").encode("ascii")
    if output is not None:
        with output.open("xb") as f:
            f.write(witness)
    total = time.perf_counter_ns()-start
    require(0 < reached <= total <= cap*NS, "timing limit exceeded")
    return dict(name=item["name"], input_sha256=digest(data), witness_sha256=digest(witness),
                stdout_sha256=digest(proc.stdout), events=events, **result,
                time_to_target_ns=reached if result["l1"] == 0 else None,
                total_time_ns=total, counters=proc.stderr.decode("ascii").strip())


def record_fields(r):
    t = r["time_to_target_ns"]
    return [r["name"],"" if t is None else sec(t),sec(r["total_time_ns"])]


def read_records(history, specs, items):
    lines = [json.loads(x) for x in history.read_text(encoding="utf8").splitlines()]
    require(lines and set(lines[0]) == {"utc",*specs.keys()}
            and all(lines[0][k] == v for k,v in specs.items()), "configuration mismatch")
    tail = lines[1:]
    require(len(tail)%2 == 0, "unclosed trial: inspect, do not repeat")
    done=[]
    for i in range(0,len(tail),2):
        a,b = tail[i:i+2]
        require(len(done)<len(items) and a["type"]=="start" and b["type"]=="finish"
                and a["name"]==b["name"]==items[len(done)]["name"],"trial sequence")
        t=b["time_to_target_ns"]
        require(0 < b["total_time_ns"] <= specs["limit_s"]*NS, "invalid elapsed time")
        require((b["l1"]==0)==(t is not None) and (t is None or 0<t<=b["total_time_ns"]), "target time")
        require(len(b["events"]) and b["events"][-1]==b["l1"]
                and all(j>k for j,k in zip(b["events"],b["events"][1:])), "progress trace")
        done.append(b)
    return done


def sol(out,item):
    return out/"solutions"/(item["name"]+".sol")


def verify_files(root,items,out,done):
    solutions=out/"solutions"
    csvpath=out/"results.csv"
    with csvpath.open(encoding="utf8",newline="") as f:
        require(list(csv.reader(f)) == [HEAD]+[record_fields(t) for t in done], "result rows")
    require(set(solutions.iterdir())=={sol(out,r) for r in items[:len(done)]}, "unexpected solutions")
    for item,r in zip(items,done):
        rows=matrix(root,item)
        require(digest(encode(rows))==r["input_sha256"], "noncanonical input")
        raw=sol(out,item).read_bytes()
        require(digest(raw)==r["witness_sha256"] and re.fullmatch(rb"[01]+\n",raw), "witness differs")
        metrics=stats(rows,raw[:-1].decode("ascii"))
        require(all(r[k]==v for k,v in metrics.items()),"integer check failed")


def summarize(done):
    success=[r["time_to_target_ns"]/NS for r in done if r["l1"]==0]
    return dict(attempted=len(done),at_target=len(success),
                by_m={str(m):sum(r["l1"]==0 and r["name"].startswith(f"msh_{m:02d}_") for r in done)
                      for m in range(10,16)},
                gap_pct=100*statistics.mean(r["l1"]/r["scale"] for r in done),
                wall_s=sum(r["total_time_ns"] for r in done)/NS,
                max_s=max(r["total_time_ns"] for r in done)/NS,
                median_target_s=statistics.median(success) if success else None)


def memory_ok(floor_mb):
    if floor_mb==0:
        return True
    if os.name=="nt":
        import ctypes
        buf=(ctypes.c_uint64*8)()
        buf[0]=ctypes.sizeof(buf)
        require(ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(buf)), "memory read")
        return buf[2] >= floor_mb*1024*1024
    if Path("/proc/meminfo").exists():
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemAvailable:"):
                return int(line.split()[1])>=floor_mb*1024
    return True


def campaign(a):
    root = a.index.resolve(strict=True).parent
    exe = a.exe.resolve(strict=True)
    out,history=a.out.resolve(),a.journal.resolve()
    items=registry(a.index)
    specs=config(exe,a.effort,a.limit)
    if not history.exists():
        require(a.action=="run","no existing campaign")
        out.mkdir(parents=True,exist_ok=True)
        require(not (out/"solutions").exists() and not (out/"results.csv").exists(),"choose a clean output")
        emit(history,specs,True)
        (out/"solutions").mkdir()
        with (out/"results.csv").open("x",encoding="utf8",newline="") as f:
            csv.writer(f,lineterminator="\n").writerow(HEAD)
    done=read_records(history,specs,items)
    verify_files(root,items,out,done)
    if a.action=="run":
        require(not a.replay, "replay is for completed campaigns only")
        for item in items[len(done):]:
            if not memory_ok(a.free_mb):
                print("Paused between instances for the local memory reserve.",flush=True)
                return 2
            require(config(exe,a.effort,a.limit)==specs, "binary or driver changed")
            emit(history,dict(type="start",name=item["name"]))
            rec=invoke(root,item,exe,a.effort,a.limit,sol(out,item))
            with (out/"results.csv").open("a",encoding="utf8",newline="") as f:
                csv.writer(f,lineterminator="\n").writerow(record_fields(rec))
            done.append(emit(history,dict(type="finish",**rec)))
            print(f"{len(done)}/{len(items)}",rec["name"],rec["l1"],sec(rec["total_time_ns"]),flush=True)
    require(len(done)==len(items),"incomplete campaign")
    verified=read_records(history,specs,items)
    require(verified==done,"journal changed")
    verify_files(root,items,out,done)
    if a.replay:
        for i in sorted(set(a.replay)):
            require(0<=i<len(items),"replay row")
            second=invoke(root,items[i],exe,a.effort,a.limit)
            require(all(second[k]==done[i][k] for k in ("stdout_sha256","witness_sha256","events","counters")),
                    f"nonrepeatable computation {i}")
            print("Matched",i,items[i]["name"],flush=True)
    print(json.dumps(summarize(done),indent=2))
    return 0


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action",choices=("run","check"))
    ap.add_argument("index",type=Path)
    ap.add_argument("out",type=Path)
    ap.add_argument("--journal",type=Path,required=True)
    ap.add_argument("--exe",type=Path,required=True)
    ap.add_argument("--effort",type=int,choices=(0,1,2,3),default=3)
    ap.add_argument("--limit",type=int,default=300)
    ap.add_argument("--replay",type=int,nargs="+")
    ap.add_argument("--free-mb",type=int,default=0)
    a=ap.parse_args()
    require(0<a.limit<=3600 and a.free_mb>=0,"limits")
    return campaign(a)


if __name__=="__main__":
    sys.exit(main())
