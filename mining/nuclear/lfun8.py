"""The whole L-function of the six-number piece at the band edge of the 8D free field, E = 16.
This is the threshold card of the free pair on the 4D mesh.  Run time: about 6 minutes for B = 50000.

At E = 16 the eight numbers become six numbers of size p^(7/2) and the number p^3 (edge.py). E = 16 meets another
special value only modulo 2, 3, 5 and 7: these are the bad primes.

  good primes  1 - e1 T + e2 T^2 - e3 T^3 + p^7 e2 T^4 - p^14 e1 T^5 + p^21 T^6 from the counts over p, p^2, p^3
               (e2 only for p^2 < B, e3 only for p^3 < B)
  3, 5, 7      the numbers there from counts over p^k without the mirror assumption, the number p^3 taken out
  2            open: found from the functional equation (the method of mining/cga-5d-2/even.py, as least squares)
Gamma factor: the vanishing part has type (4,3) + (3,4), which leaves Gamma_C(s) Gamma_C(s-1) Gamma_C(s-2),
s <-> 8 - s, centre 4.

Usage: python3 lfun8.py B stage      stage = bad | table | solve
"""
import json
import sys
import time
from fractions import Fraction
from multiprocessing import Pool

import numpy as np
import sympy as sp
import cypari

sys.path.insert(0, __file__.rsplit("/mining/", 1)[0])
from route import count                                          # noqa: E402
from pair_free import t_at                                       # noqa: E402
from lfun6 import newton, series                                 # noqa: E402

E, W = 16, 8
VGA = "[-2,-1,-1,0,0,1]"
pari = cypari.pari
HERE = __file__.rsplit("/", 1)[0]


def t8(p, k):
    return t_at(count.Field(p, k), E)["t8"]


def trace(p):
    return p, t8(p, 1) - p ** 3


def coefficients(B, factors):
    an = np.zeros(B + 1, dtype=object)
    an[:] = 0
    an[1] = 1
    for p in sorted(factors):
        K = 1
        while p ** (K + 1) <= B:
            K += 1
        s = series(factors[p], K)
        base = an.copy()
        for k in range(1, K + 1):
            pk = p ** k
            m = np.arange(1, B // pk + 1)
            an[m * pk] += base[m] * s[k]
    return an


def theta_solver(an_odd, N0, B, emax=16):
    pari(f"an={[int(x) for x in an_odd[1:]]}")
    pari(f"L0=lfuncreate([an,0,{VGA},{W},{N0},1])")
    ts = [1.03 + 0.03 * j for j in range(20)]
    K = int(np.log2(B))
    cache = {}

    def F(h, j, inv):
        key = (h, j, inv)
        if key not in cache:
            x = 2.0 ** (h / 2) * (1 / ts[j] if inv else ts[j])
            cache[key] = None if int(pari(f"lfunthetacost(L0,{x!r})")) > B else float(pari(f"real(lfuntheta(L0,{x!r}))"))
        return cache[key]

    rows = []
    for e in range(0, emax + 1):
        cols = [[(F(2 * k - e, j, True), F(2 * k - e, j, False)) for j in range(len(ts))] for k in range(K + 1)]
        if any(v is None for col in cols for pair in col for v in pair):
            rows.append((None, e, 0, None))
            continue
        for eps in (1, -1):
            A = np.array([[cols[k][j][0] - eps * ts[j] ** W * cols[k][j][1] for k in range(K + 1)] for j in range(len(ts))])
            scale = np.array([abs(cols[0][j][0]) + ts[j] ** W * abs(cols[0][j][1]) for j in range(len(ts))])
            A = A / scale[:, None]
            keep = [k for k in range(1, K + 1) if np.linalg.norm(A[:, k]) > 1e-9]
            b = np.linalg.lstsq(A[:, keep], -A[:, 0], rcond=1e-10)[0] if keep else np.zeros(0)
            res = float(np.linalg.norm(A[:, 0] + A[:, keep] @ b)) if keep else float(np.linalg.norm(A[:, 0]))
            rows.append((res, e, eps, [round(float(v), 3) for v in b[:7]]))
    return rows


def check(an, N, eps):
    pari(f"an={[int(v) for v in an[1:]]}")
    pari(f"L=lfuncreate([an,0,{VGA},{W},{N},{eps}])")
    try:
        return int(pari("lfuncheckfeq(L)"))
    except Exception:
        return None


def load(B):
    tr = np.load(f"{HERE}/lfun8_traces_{B}.npy", allow_pickle=True)
    small = {int(p): [int(v) for v in f] for p, f in json.load(open(f"{HERE}/lfun8_factors_{B}.json")).items()}
    factors = {int(p): [1, -int(a)] for p, a in tr}
    factors.update(small)
    bad = json.load(open(f"{HERE}/lfun8_bad.json"))
    return factors, bad


if __name__ == "__main__":
    B, stage = int(sys.argv[1]), sys.argv[2]
    t0 = time.time()
    xs = sp.Symbol("x")
    if stage == "bad":
        bad = {}
        for p, K in ((3, 13), (5, 9), (7, 7)):
            P = [t8(p, k) for k in range(1, K + 1)]
            e = newton(P)
            deg = max(k for k in range(len(e)) if e[k] != 0)
            poly = sum((-1) ** k * e[k] * xs ** (deg - k) for k in range(deg + 1))
            print(f"p = {p}: degree {deg} (of {K} sums), equation {sp.factor(poly)}", round(time.time() - t0), "s", flush=True)
            bad[p] = {"degree": deg, "sums": K, "e": [str(v) for v in e[:deg + 1]], "equation": str(sp.factor(poly))}
        json.dump(bad, open(f"{HERE}/lfun8_bad.json", "w"), indent=1)
    if stage == "table":
        primes = [int(p) for p in sp.primerange(11, B + 1)]
        with Pool(4) as pool:
            tr = dict(pool.map(trace, primes, chunksize=8))
        print("traces for", len(tr), "primes", round(time.time() - t0), "s", flush=True)
        factors = {}
        for p in primes:
            if p * p > B:
                break
            e1 = tr[p]
            P2 = t8(p, 2) - p ** 6
            e2 = (e1 * e1 - P2) // 2
            if p ** 3 <= B:
                P3 = t8(p, 3) - p ** 9
                e3 = (e2 * e1 - e1 * P2 + P3) // 3
                factors[p] = [1, -e1, e2, -e3, p ** 7 * e2, -p ** 14 * e1, p ** 21]
            else:
                factors[p] = [1, -e1, e2]
        arr = np.empty((len(primes), 2), dtype=object)
        for i, p in enumerate(primes):
            arr[i, 0], arr[i, 1] = p, tr[p]
        np.save(f"{HERE}/lfun8_traces_{B}.npy", arr, allow_pickle=True)
        json.dump({str(p): [int(v) for v in f] for p, f in factors.items()}, open(f"{HERE}/lfun8_factors_{B}.json", "w"))
        print("factors ready", round(time.time() - t0), "s", flush=True)
