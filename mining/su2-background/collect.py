"""Collect the eight sums for many primes and write them to counts.json (read by pieces.py, group.py, strip.py).

For each prime p in the range and each block (c = 12, 20, weighted form) it stores
    T0[j]            the four sums that do not depend on M
    T1[j][M]         the four sums that do, at the whole numbers M = -12 .. 12
    vert[j]          over all M modulo p: mean, second, fourth, sixth moment and largest size of T1[j][M] / p^1.5
    cross            over all M modulo p: the mean of T1[2] T1[3] / p^3
With --iso it stores the same for the isotropic form (c = 24, 40) under the keys "iso24", "iso40".
With --powers it stores T0 and T1 at M = 8 over fields of p^k elements for small p (the list POWERS).

Run:  python3 mining/su2-background/collect.py 5 3000            (about 4 minutes; the run behind counts.json)
      python3 mining/su2-background/collect.py --iso 5 1500      (about 1 minute)
      python3 mining/su2-background/collect.py --powers          (about 1 minute)
Runs add to the file; a prime that is already there is skipped.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import su2count as S  # noqa: E402
from route import count  # noqa: E402

FILE = os.path.join(HERE, "counts.json")
WINDOW = list(range(-12, 13))
POWERS = [(5, 6), (7, 5), (11, 4), (13, 3), (17, 3), (19, 3), (23, 3)]


def load():
    return json.load(open(FILE)) if os.path.exists(FILE) else {}


def save(db):
    json.dump(db, open(FILE, "w"), separators=(",", ":"), sort_keys=True)


def one_prime(p, cs, system):
    T, worst = S.pieces(count.Field(p), cs=cs, system=system)
    assert worst < 1e-3, (p, worst)
    out = {}
    for c in cs:
        norm = p ** 1.5
        x = [T[c][j][1].astype(np.float64) / norm for j in range(4)]
        out[c] = {"T0": [T[c][j][0] for j in range(4)],
                  "T1": [[int(T[c][j][1][M % p]) for M in WINDOW] for j in range(4)],
                  "vert": [[float(v.mean()), float((v ** 2).mean()), float((v ** 4).mean()), float((v ** 6).mean()),
                            float(np.abs(v).max())] for v in x],
                  "cross": float((x[2] * x[3]).mean())}
    return out


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    db = load()
    t0 = time.time()
    if "--powers" in sys.argv:
        tab = db.setdefault("powers", {})
        for p, K in POWERS:
            for k in range(1, K + 1):
                key = f"{p}^{k}"
                if key in tab:
                    continue
                t1 = time.time()
                T, worst = S.pieces(count.Field(p, k))
                assert worst < 1e-2, (p, k, worst)
                tab[key] = {str(c): {"T0": [T[c][j][0] for j in range(4)],
                                     "T1": [int(T[c][j][1][8 % p]) for j in range(4)]} for c in (12, 20)}
                save(db)
                print(f"{key}: {time.time() - t1:.0f} s, rounding {worst:.1e}", flush=True)
    else:
        lo, hi = int(args[0]), int(args[1])
        iso = "--iso" in sys.argv
        cs, system, names = ((24, 40), S.ISOTROPIC, ("iso24", "iso40")) if iso else ((12, 20), S.WEIGHTED, ("12", "20"))
        for p in S.primes(max(lo, 5), hi):
            if all(str(p) in db.get(n, {}) for n in names):
                continue
            res = one_prime(p, cs, system)
            for c, n in zip(cs, names):
                db.setdefault(n, {})[str(p)] = res[c]
            if time.time() - t0 > 540:
                print("stopping before the time limit at p =", p)
                break
        save(db)
    print(f"({time.time() - t0:.0f} s)")
