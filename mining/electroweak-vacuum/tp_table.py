"""The first number sum t_p(M) for every prime in a range and every M = 0 .. 40. Kept in cache/ (not for git).

Usage: python3 tp_table.py LO HI      primes LO <= p < HI
Run time: about 0.14 microseconds x p per prime: 2 minutes for primes below 150000, 6 more up to 300000.
One transform per prime gives G2; one whole-number dot product per M gives t_p(M) (ewcount.t_prime).
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ewcount as ew  # noqa: E402

MS = list(range(0, 41))
CACHE = os.path.join(HERE, "cache")


def load():
    """(primes, table): table[i, M] = t_p(M) for the i-th cached prime; every cached range, in order"""
    parts = []
    for name in os.listdir(CACHE):
        if name.startswith("tp_") and name.endswith(".npz"):
            d = np.load(os.path.join(CACHE, name))
            parts.append((int(d["primes"][0]), d["primes"], d["table"]))
    parts.sort(key=lambda x: x[0])
    ps = np.concatenate([x[1] for x in parts])
    assert np.all(np.diff(ps) > 0), "cached ranges overlap"
    return ps, np.concatenate([x[2] for x in parts])


if __name__ == "__main__":
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    ps = [p for p in ew.primes(max(lo, 3), hi)]
    table = np.zeros((len(ps), len(MS)), dtype=np.int64)
    t0 = time.time()
    for i, p in enumerate(ps):
        r = ew.t_prime(p, MS)
        table[i] = [r[M] for M in MS]
    np.savez(os.path.join(CACHE, f"tp_{lo}_{hi}.npz"), primes=np.array(ps, dtype=np.int64), table=table)
    print(f"{len(ps)} primes in [{lo}, {hi}), {time.time() - t0:.0f} s")
