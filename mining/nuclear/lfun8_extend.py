"""Extends the table of lfun8.py from B_old to B with the fast route of fast8.py.  Run time: about 5 minutes
for 50000 -> 140000 on 5 processes.   Usage: python3 lfun8_extend.py B_old B
"""
import json
import sys
import time
from multiprocessing import Pool

import numpy as np
import sympy as sp

import lfun8
from fast8 import trace8

if __name__ == "__main__":
    B0, B = int(sys.argv[1]), int(sys.argv[2])
    t0 = time.time()
    old = np.load(f"{lfun8.HERE}/lfun8_traces_{B0}.npy", allow_pickle=True)
    tr = {int(p): int(a) for p, a in old}
    primes = [int(p) for p in sp.primerange(B0 + 1, B + 1)]
    with Pool(5) as pool:
        tr.update(dict(pool.map(trace8, primes, chunksize=16)))
    print("traces for", len(tr), "primes", round(time.time() - t0), "s", flush=True)
    factors = {}
    for p in sorted(tr):
        if p * p > B:
            break
        e1 = tr[p]
        P2 = lfun8.t8(p, 2) - p ** 6
        e2 = (e1 * e1 - P2) // 2
        if p ** 3 <= B:
            P3 = lfun8.t8(p, 3) - p ** 9
            e3 = (e2 * e1 - e1 * P2 + P3) // 3
            factors[p] = [1, -e1, e2, -e3, p ** 7 * e2, -p ** 14 * e1, p ** 21]
        else:
            factors[p] = [1, -e1, e2]
    ps = sorted(tr)
    arr = np.empty((len(ps), 2), dtype=object)
    for i, p in enumerate(ps):
        arr[i, 0], arr[i, 1] = p, tr[p]
    np.save(f"{lfun8.HERE}/lfun8_traces_{B}.npy", arr, allow_pickle=True)
    json.dump({str(p): [int(v) for v in f] for p, f in factors.items()}, open(f"{lfun8.HERE}/lfun8_factors_{B}.json", "w"))
    print("factors ready", round(time.time() - t0), "s", flush=True)
