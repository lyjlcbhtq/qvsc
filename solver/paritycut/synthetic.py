"""Independent, solution-known cases for validating the ParityCut implementation.

No official weighted instance is opened. Only the public unit topologies are used.
Synthetic signs are discarded before calling the solver.
"""

import argparse
import gzip
import itertools
import random
import subprocess
import time
from collections import defaultdict
from math import floor
from pathlib import Path

TEMPLATES = [
    ("ibm-eagle127", 0.10),
    ("ibm-heron156", 0.10),
    ("heavyhex-d15", 0.10),
    ("cubic-L8", 0.20),
    ("cubic-L16", 0.15),
    ("cubic-L16", 0.30),
    ("pegasus-P6", 0.15),
    ("pegasus-P6", 0.30),
    ("pegasus-P16", 0.15),
    ("pegasus-P16", 0.30),
    ("zephyr-Z4", 0.15),
    ("zephyr-Z4", 0.30),
    ("zephyr-Z12", 0.15),
    ("zephyr-Z12", 0.30),
]
DENSE = [(n, m) for n in (32, 64, 100, 128, 156, 256, 512) for m in (n // 4, n // 2)]


def need(ok, msg="synthetic check failed"):
    if not ok:
        raise ValueError(msg)


def cut(edges, sig):
    return sum(w for (i, j), w in edges.items() if sig[i] != sig[j])


def loops(root, topology, density, seed):
    with gzip.open(root / f"{topology}.mc.gz", "rt") as stream:
        raw = [
            line.strip().split()
            for line in stream
            if line.strip() and line.strip()[0] not in "#c%"
        ]
    n, m = map(int, raw.pop(0)[:2])
    need(m == len(raw))
    adj = [[] for _ in range(n)]
    for edge in raw:
        i, j = int(edge[0]) - 1, int(edge[1]) - 1
        adj[i].append(j)
        adj[j].append(i)

    rng = random.Random(seed)
    spins = [rng.choice((-1, 1)) for _ in range(n)]
    weights = defaultdict(int)
    energy = left = 0
    count = floor(density * n + 0.5)
    for _ in range(100 * count):
        walk = [rng.randrange(n)]
        pos = {walk[0]: 0}
        while True:
            steps = [k for k in adj[walk[-1]] if len(walk) < 2 or k != walk[-2]]
            if not steps:
                break
            k = rng.choice(steps)
            if k in pos:
                cycle = walk[pos[k] :]
                seq = [
                    tuple(sorted((a, b))) for a, b in zip(cycle, cycle[1:] + cycle[:1])
                ]
                chosen = rng.randrange(len(seq))
                change = [
                    (p, spins[p[0]] * spins[p[1]] * (1 if q == chosen else -1))
                    for q, p in enumerate(seq)
                ]
                if any(abs(weights.get(p, 0) + d) > 3 for p, d in change):
                    break
                for p, d in change:
                    weights[p] += d
                left += 1
                energy += 2 - len(seq)
                break
            pos[k] = len(walk)
            walk.append(k)
        if left == count:
            break
    need(left == count, "walk limit")
    edges = {key: value for key, value in weights.items() if value}
    target = cut(edges, spins)
    need(2 * target == sum(edges.values()) - energy)
    return n, edges, target


def wishart(n, m, seed):
    rng = random.Random(seed)
    t = [rng.choice((-1, 1)) for _ in range(n)]
    col = [0] * n
    for k in range(m):
        x = [1] * (n // 2) + [-1] * (n // 2)
        rng.shuffle(x)
        for i in range(n):
            col[i] |= int(x[i] == t[i]) << k
    edges = {}
    for i in range(n):
        for j in range(i + 1, n):
            w = m - 2 * (col[i] ^ col[j]).bit_count()
            if w:
                edges[i, j] = w
    target = cut(edges, t)
    need(4 * target == 2 * sum(edges.values()) + m * n)
    return n, edges, target


def tiny(seed):
    rng = random.Random(seed)
    n = rng.randrange(4, 14)
    edges = {}
    for i, j in itertools.combinations(range(n), 2):
        w = rng.choice((-6, -4, -2, 0, 0, 0, 0, 2, 4, 6))
        if w:
            edges[i, j] = w
    val = max(cut(edges, (1,) + s) for s in itertools.product((-1, 1), repeat=n - 1))
    return n, edges, val


def test(exe, name, graph, variant):
    n, edges, bound = graph
    src = [f"{n} {len(edges)} {bound}"]
    src.extend(f"{i + 1} {j + 1} {w}" for (i, j), w in sorted(edges.items()))
    start = time.perf_counter()
    result = subprocess.run(
        [str(exe), variant],
        input="\n".join(src) + "\n",
        capture_output=True,
        text=True,
        check=False,
        timeout=650,
    )
    dt = time.perf_counter() - start
    need(result.returncode == 0, f"{name} {result.stderr[-640:]}")
    seq, value, *traj = result.stdout.splitlines()
    need(len(seq) == n and set(seq) <= {"+", "-"})
    need(cut(edges, seq) == int(value) <= bound)
    need(int(traj[-1].split()[1]) == int(value))
    need(all(float(t.split()[0]) <= dt and float(t.split()[0]) >= 0 for t in traj))
    need(
        all(int(u.split()[1]) < int(v.split()[1]) for u, v in itertools.pairwise(traj))
    )
    print(
        f"{name:<24} {n:4} {len(edges):6} {bound - int(value):5} {dt:8.4f}  {result.stderr.strip()}",
        flush=True,
    )
    return int(value) == bound


def main():
    p = argparse.ArgumentParser()
    p.add_argument("exe", type=Path)
    p.add_argument("suite", choices=("loops", "dense", "tiny"))
    p.add_argument(
        "--topologies",
        type=Path,
        default=Path("official/problems/maxcut/instances/topologies"),
    )
    p.add_argument("--seed", type=int, default=145931)
    p.add_argument("--limit", type=int, default=14)
    p.add_argument("--start", type=int, default=0)
    args = p.parse_args()
    passed = 0
    tried = 0
    exe = args.exe.resolve(strict=True)
    print(
        f"synthetic seed={args.seed} {args.suite} index={args.start} count={args.limit}"
    )
    print("name                     n    edges    gap  wall_s  diagnostic")
    for i in range(args.start, args.start + args.limit):
        seed = args.seed + i
        if args.suite == "loops":
            topology, density = TEMPLATES[i]
            g = loops(args.topologies, topology, density, seed)
            ok = test(exe, f"{topology}/{density}", g, "sparse")
        elif args.suite == "dense":
            n, m = DENSE[i]
            ok = test(exe, f"gram/{m}", wishart(n, m, seed), "dense")
        else:
            ok = test(exe, f"small/{seed}", tiny(seed), "sparse")
        passed += int(ok)
        tried += 1
    print(f"{passed} of {tried} attained known optimum")
    if args.suite == "tiny":
        need(passed == tried, "small solver optimality")


if __name__ == "__main__":
    main()
