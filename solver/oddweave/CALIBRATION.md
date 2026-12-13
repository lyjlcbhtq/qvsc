# Synthetic calibration ledger

Every row here is development data. No QvsC matrix, candidate witness or
solution hash is used. All choices, including which version to report,
precede the first benchmark run. Development logs with “holdout” in
their name were inspected for model selection. They are not a blind test.

## Budget

Recorded 394 solver invocations, including 84 tiny checks,
810 residual-search settings within 36 commands and
48 projection profiles over 127 distinct generated input digests
across the experiments. The sum of process wall times is 18957.264 s
(5.266 h). Some development processes overlapped. This
is neither CPU time nor elapsed calendar time. Building, unit tests,
independent audits and ancillary diagnostics are excluded. Application
failures recorded in solver journals: 0. One initial
projection probe stopped at a coefficient guard. The diagnostic was
repeated with exception handling and the discarded profile retained.

## Full runs and ablations

E means the exchange generator and I means independent corrections.
After the family letter come the generator seeds, then rows m and
coefficient range D. An explicit list m/D denotes individual cells.
For these tests n = 10(m − 1). Sanity means twelve exhaustive ten-bit
examples plus two identical executions of each of (6,50), (10,200),
(13,100) with seed 513. Time limits are external per process. A zero
is a direct equality check. Gap is 100 times mean L1 divided by the
sum of RHS entries, normalized separately on each returned example.

| Journal | Build | Inputs | Level / limit (s) | Zero | Mean gap % | Failed | Wall s |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| ab-dev4 | dev4 | E 17 · 11,13,15 × 50,200 | 1 / 56 | 1/6 | 0.06370 | 0 | 17.2 |
| ab-dev4nodeep | dev4nodeep | E 17 · 11,13,15 × 50,200 | 1 / 56 | 1/6 | 0.06370 | 0 | 17.7 |
| ab-dev4nofrontier | dev4nofrontier | E 17 · 11,13,15 × 50,200 | 1 / 56 | 1/6 | 0.09049 | 0 | 16.8 |
| ab-dev4nograph | dev4nograph | E 17 · 11,13,15 × 50,200 | 1 / 56 | 1/6 | 0.08641 | 0 | 17.5 |
| ab-dev4scalar | dev4scalar | E 17 · 11,13,15 × 50,200 | 1 / 56 | 1/6 | 0.06370 | 0 | 18.5 |
| ab-dev5 | dev5 | E 17 · 11,13,15 × 50,200 | 1 / 56 | 1/6 | 0.08000 | 0 | 19.5 |
| caps-v4 | dev4 | E 41 · 11/200, 12/100, 13/50, 13/200 | 3 / 320 | 0/4 | 0.04208 | 0 | 690.1 |
| caps-v4 | dev4nodeep | E 41 · 11/200, 12/100, 13/50, 13/200 | 3 / 320 | 2/4 | 0.02518 | 0 | 439.0 |
| dev1-checks | dev1 | sanity | 0 / 18 | 14/18 | 0.10864 | 0 | 0.6 |
| dev1-main | dev1 | E 0 · 10,11,12,13,14,15 × 50,100,200 | 2 / 80 | 1/18 | 0.28435 | 0 | 35.2 |
| dev1-scan | dev1 | E 0 · 10,11,12,13,14,15 × 50,100,200 | 1 / 24 | 0/18 | 0.30212 | 0 | 6.1 |
| dev2a-checks | dev2a | sanity | 0 / 80 | 14/18 | 0.10864 | 0 | 0.5 |
| dev2a-main | dev2a | E 0 · 10,11,12,13,14,15 × 50,100,200 | 2 / 128 | 7/18 | 0.09450 | 0 | 728.0 |
| dev2a-scan | dev2a | E 0 · 10,11,12,13,14,15 × 50,100,200 | 1 / 34 | 2/18 | 0.14187 | 0 | 57.2 |
| dev3-checks | dev3 | sanity | 0 / 24 | 14/18 | 0.10864 | 0 | 0.5 |
| dev3-main | dev3 | E 0 · 10,11,12,13,14,15 × 50,100,200 | 2 / 220 | 7/18 | 0.03850 | 0 | 1343.2 |
| dev3-mix | dev3 | I 17 · 11,13,15 × 50,200 | 1 / 56 | 1/6 | 0.07265 | 0 | 17.6 |
| dev3-scan | dev3 | E 17 · 11,13,15 × 50,200 | 1 / 92 | 1/6 | 0.06370 | 0 | 17.1 |
| dev4-checks | dev4 | sanity | 0 / 24 | 14/18 | 0.10864 | 0 | 0.4 |
| dev4-main | dev4 | E 0 · 10,11,12,13,14,15 × 50,100,200 | 3 / 256 | 6/18 | 0.03759 | 0 | 2085.5 |
| dev5-checks | dev5 | sanity | 0 / 40 | 14/18 | 0.10864 | 0 | 0.4 |
| dev6-checks | dev6 | sanity | 0 / 40 | 14/18 | 0.10864 | 0 | 0.4 |
| dev6-main | dev6 | E 0 · 10,11,12,13,14,15 × 50,100,200 | 3 / 440 | 7/18 | 0.02364 | 0 | 2094.5 |
| dev7-checks | dev7 | sanity | 0 / 80 | 14/18 | 0.10864 | 0 | 0.3 |
| holdout-v6 | dev6 | E 73 · 10,11,12,13,14,15 × 50,100,200 | 3 / 465 | 8/18 | 0.02188 | 0 | 1914.7 |
| holdout-v6 | dev4nodeep | E 73 · 10,11,12,13,14,15 × 50,100,200 | 3 / 465 | 8/18 | 0.03187 | 0 | 1899.0 |
| holdout-v7-review11 | dev7 | E 241 · 11 × 50,100,200 | 3 / 465 | 3/3 | 0.00000 | 0 | 117.6 |
| holdout-v7-review11 | dev6 | E 241 · 11 × 50,100,200 | 3 / 465 | 3/3 | 0.00000 | 0 | 110.1 |
| holdout-v7-review12 | dev7 | E 241 · 12 × 50,100,200 | 3 / 465 | 2/3 | 0.01189 | 0 | 435.0 |
| holdout-v7-review12 | dev6 | E 241 · 12 × 50,100,200 | 3 / 465 | 2/3 | 0.01189 | 0 | 450.0 |
| holdout-v7-review13 | dev7 | E 241 · 13 × 50,100,200 | 3 / 465 | 1/3 | 0.01985 | 0 | 389.1 |
| holdout-v7-review13 | dev6 | E 241 · 13 × 50,100,200 | 3 / 465 | 1/3 | 0.01985 | 0 | 498.6 |
| holdout-v7-review14 | dev7 | E 241 · 14 × 50,100,200 | 3 / 465 | 0/3 | 0.03491 | 0 | 528.9 |
| holdout-v7-review14 | dev6 | E 241 · 14 × 50,100,200 | 3 / 465 | 0/3 | 0.04352 | 0 | 545.4 |
| holdout-v7-review15 | dev7 | E 241 · 15 × 50,100,200 | 3 / 465 | 0/3 | 0.04732 | 0 | 447.2 |
| holdout-v7-review15 | dev6 | E 241 · 15 × 50,100,200 | 3 / 465 | 0/3 | 0.04882 | 0 | 443.3 |
| holdout-v7 | dev7 | E 0,73 · 13,14,15 × 50,100,200 | 3 / 465 | 2/18 | 0.03229 | 0 | 2732.0 |
| mem-smoke | dev4 | E 109 · 10 × 50 | 1 / 35 | 1/1 | 0.00000 | 0 | 0.4 |
| mem-smoke | dev4scalar | E 109 · 10 × 50 | 1 / 35 | 1/1 | 0.00000 | 0 | 0.5 |

The first revisions explored kernel enumeration and prefix locks. Version
2a used 3.55 billion nodes at level 2. Version 3 added bounded residual
lists and projected residual searches with a 7.8 billion node level 2.
Versions 4–5 explored depth schedules and caps up to 11.4 billion nodes.
The scalar, nofrontier, nograph and nodeep variants changed integer
scoring or removed the indicated component. Versions 6 and 7 tested
18 affine attempts with caps of 16.6 or 9.15 billion. Version 7 changed
the late slice dimensions and included extra residual passes on the
larger, harder inputs. The exact final schedule is in main.cpp.

## Additional probes

The two grid families used 48 and 65 million enumeration nodes per
setting respectively. Factors within a row were crossed. The first
column lists all generated inputs, including ones with an initial
residual too small to explore. Prefix share is a percentage of a density
estimate. The ratio limits the squared radius in units of the squared
lattice scale. The last percentage adjusts the Cauchy-Schwarz threshold.

| Generator | Prefix share | Ratio | Radius % | Explored | Settings run |
| --- | ---: | ---: | ---: | ---: | ---: |
| E 37 · 11,13,15 × 50,200 | 0,45,85 | 2,5,12 | 60,100 | 6/6 | 108 |
| I 67 · 11,13,15 × 50,200 | 0,45,85 | 2,5,12 | 60,100 | 6/6 | 108 |
| I 173 · 12,13,14,15 × 50,100,200 | 0,74,98 | 4,8,16 | 100,155,220 | 12/12 | 324 |
| E 73 · 12,13,14,15 × 50,100,200 | 0,74,98 | 4,8,16 | 100,155,220 | 10/12 | 270 |

Profile diagnostics below varied the number of prefix variables fixed
before projected reduction. A star marks a discarded profile.

| Seed | m | D | Attempt index / fixed variables |
| ---: | ---: | ---: | --- |
| 119 | 12 | 100 | 1/0 |
| 119 | 13 | 50 | 1/8, 1/18 |
| 119 | 14 | 50 | 1/16, 1/22 |
| 119 | 15 | 50 | 1/22 |
| 157 | 11 | 200 | 1/0 |
| 157 | 12 | 50 | 1/0, 1/15 |
| 157 | 12 | 100 | 1/0, 1/5 |
| 157 | 13 | 50 | 1/2, 1/11, 1/19, 1/24 |
| 157 | 14 | 50 | 1/6, 1/19, 1/26 |
| 211 | 12 | 100 | 1/0, 1/5 |
| 211 | 12 | 200 | 1/0 |
| 211 | 13 | 50 | 1/0, 1/10, 1/18, 1/22, 1/25 |
| 211 | 14 | 50 | 1/0, 1/12, 1/21, 1/26 |
| 211 | 15 | 50 | 1/0, 1/12, 1/22, 1/29 |
| 211 | 15 | 100 | 1/0*, 1/10 |
| 227 | 11 | 200 | 2/0 |
| 227 | 12 | 50 | 2/0, 2/15 |
| 227 | 12 | 100 | 2/0, 2/5 |
| 227 | 13 | 50 | 2/2, 2/11, 2/19, 2/24 |
| 227 | 14 | 50 | 2/6, 2/19, 2/26 |

## Input generation

The function below uses Python's random module. KINDS alternates
exchange and independent on the tiny cases, with m = 2 + i mod 3,
D cycling through 6, 15, 50, and nonce i = 0,…,11. The helper need
raises an exception if its first argument is false.

```python
import random

def need(ok, label):
    if not ok:
        raise ValueError(label)

def synthetic(m, n, width, nonce, kind="exchange"):
    """Generate a balanced assignment with a known witness, then discard the witness.

    exchange approximates the public distribution using random order, extrema and
    direct value transfers. independent draws a row conditioned on aggregate support
    using random unit corrections. Neither uses a benchmark seed or any public x.
    """
    rng = random.Random(f"OddWeave-20261213:{kind}:{nonce}:{m}:{n}:{width}")
    indices = rng.sample(range(n), n)
    size = max(1, min(n - 1, n // 2 + rng.randrange(-2, 3)))
    take, skip = indices[:size], indices[size:]
    rows = []
    for _ in range(m):
        while True:
            row = [rng.randrange(width - 1) for _ in range(n)]
            target = sum(row) // 2
            if target <= size * (width - 1) and sum(row) - target <= len(skip) * (width - 1):
                break
        delta = target - sum(row[t] for t in take)
        if kind == "exchange":
            while delta:
                # Largest improvement, with a new random tie order.
                rng.shuffle(take)
                rng.shuffle(skip)
                diff, u, v = min(((abs(delta + row[j] - row[k]), j, k)
                                  for j in take for k in skip), key=lambda x: x[0])
                if diff >= abs(delta):
                    break
                delta -= row[v] - row[u]
                row[u], row[v] = row[v], row[u]
        while delta:
            plus, minus = (take, skip) if delta > 0 else (skip, take)
            inc = rng.choice([j for j in plus if row[j] + 1 < width])
            dec = rng.choice([j for j in minus if row[j] > 0])
            row[inc] += 1
            row[dec] -= 1
            delta += -1 if delta > 0 else 1
        need(sum(row[j] for j in take) == target == sum(row) // 2, "generator")
        need(0 <= min(row) <= max(row) < width, "generator range")
        rows.append((row, target))
    return rows
```

## Binary fingerprints

These SHA-256 values distinguish local compilation variants. A rebuild
can have a different executable hash.

```text
dev1 3b261f3390e6766753b965507868f6b958cc6dba345c4ab5621e191f575e74cc
dev2a bb0bbea9146a7a2e4e28f74dbe4c9e5421c65d58367b2c706a95b4ebf96eb7df
dev3 5b711763776101d4c176476dea67e58df7d4330d1b9935258df0631a46c789b3
dev4 f7f0db0a6153f714fc0b1c32de67139ccd996f27af2f7ca07e16f8de68af3771
dev4nodeep fa1ad8e8148dcfa73d3d354e55da4a1163e6440ec7b806e3416184a4946f07d9
dev4nofrontier 859f331aa39d89b63e26183062924bd24ccb46687825227ae41be60605e1fead
dev4nograph b24c9c828a9693c617fbe99357e5015350c4605f680422f1c02cabdaf1f88224
dev4scalar 639182a0812db42d149e5bc620bf35b233f4f67fea60091812edcac3d0dac924
dev5 fbdb2e945de655e1384d8b60af99935d71b4d7a9b4d418065e27df3956cf961c
dev6 ad1dbe9b33ba668f93b01a400790cd6a1ee6cbed79f7d0b8da3cb0c94cea3af2
dev7 50aaa18ff5cc806aa0e320225bd62ee30b9e6aed694f4ca817e5316d71ace571
```

Synthetic journal manifest SHA-256 (one journal stem and digest per line,
sorted by relative filename, LF): `25a76ab20c1e783bbbca23d3f649e1a8a8891ecf7d7627e3fb928c7d3ed2a628`.
