"""The whole L-function of the four-number piece at the band edge of the 6D free field, E = 12.
This is the threshold card of the free pair on the 3D mesh.  Run time: about 4 minutes.

At E = 12 the six numbers of the 6D field become four numbers of size p^(5/2) and the number (-1/p) p^2 (edge.py).
The special values are 0, +-4, +-8, +-12, so 12 meets another one only modulo 2, 3 and 5: these are the bad primes.

  good primes  the factor 1 - a T + b T^2 - p^5 a T^3 + p^10 T^4 from the counts over p (a) and p^2 (b, for p^2 < B)
  3 and 5      the numbers there from counts over p^k without the mirror assumption, the number (-1/p) p^2 taken out
  2            open: found from the functional equation, which is linear in the coefficients a_(2^k)
               (the method of mining/cga-5d-2/even.py)
Gamma factor: the vanishing part has type (3,2) + (2,3), which leaves Gamma_C(s) Gamma_C(s-1), s <-> 6 - s, centre 3.
The result is accepted only if lfuncheckfeq passes and controls with a changed conductor fail.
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
from pair_free import s_powers                                   # noqa: E402

E = 12
VGA = "[-1,0,0,1]"
pari = cypari.pari


def t6(F, E=E):
    """sum of the k-th powers of the numbers of the 6D piece at E over the field F (general: E may be 0 in F)"""
    q, e = F.q, F.num(E)
    S = s_powers(F)
    idx = F.sub(np.full(q, e, dtype=np.int64), np.arange(q, dtype=np.int64))
    S2, S4 = int(S[2][e]), int(S[4][e])
    S6 = int(np.dot(S[4].astype(object), S[2][idx].astype(object)))
    z = q - 1 if e == 0 else -1
    t2 = -S2 + z
    t4 = -S4 - 3 * q * t2 - 3 + 2 * q * z
    return -S6 - 5 * q * t4 - 5 - 9 * q * q * t2 - 9 * q + 5 * q * q * z


def trace(p):
    eps = int(sp.legendre_symbol(-1, p))
    return p, t6(count.Field(p, 1)) - eps * p * p


def newton(P):
    e = [Fraction(1)]
    for k in range(1, len(P) + 1):
        e.append(sum((-1) ** (i - 1) * e[k - i] * P[i - 1] for i in range(1, k + 1)) / k)
    return e


def series(c, K):
    """a_(p^k), k = 0..K, for the factor c = [1, c1, c2, ...] (the L-factor is 1 / (1 + c1 T + ...))"""
    s = [1]
    for n in range(1, K + 1):
        s.append(-sum(c[j] * s[n - j] for j in range(1, min(n, len(c) - 1) + 1)))
    return s


def coefficients(B, factors):
    an = np.zeros(B + 1, dtype=np.int64)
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


def theta_solver(an_odd, N0, B, emax=14):
    """for each power 2^e and sign: least squares for b_k = a_(2^k) from Theta(1/t) = eps t^6 Theta(t)"""
    pari(f"an={[int(x) for x in an_odd[1:]]}")
    pari(f"L0=lfuncreate([an,0,{VGA},6,{N0},1])")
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
            A = np.array([[cols[k][j][0] - eps * ts[j] ** 6 * cols[k][j][1] for k in range(K + 1)] for j in range(len(ts))])
            scale = np.array([abs(cols[0][j][0]) + ts[j] ** 6 * abs(cols[0][j][1]) for j in range(len(ts))])
            A = A / scale[:, None]
            keep = [k for k in range(1, K + 1) if np.linalg.norm(A[:, k]) > 1e-9]
            b, *_ = np.linalg.lstsq(A[:, keep], -A[:, 0], rcond=1e-10) if keep else (np.zeros(0),)
            res = float(np.linalg.norm(A[:, 0] + A[:, keep] @ b)) if keep else float(np.linalg.norm(A[:, 0]))
            rows.append((res, e, eps, [round(float(x), 4) for x in b[:6]]))
    return rows


def check(an, N, eps):
    pari(f"an={[int(x) for x in an[1:]]}")
    pari(f"L=lfuncreate([an,0,{VGA},6,{N},{eps}])")
    try:
        return int(pari("lfuncheckfeq(L)"))
    except Exception as err:
        return None


if __name__ == "__main__":
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 12000
    t0 = time.time()
    pari.allocatemem(4 * 10 ** 9)
    pari("default(realprecision, 38)")
    out = {"E": E, "B": B}
    # --- bad primes 3 and 5
    bad = {}
    for p, K in ((3, 12), (5, 8)):
        P = [t6(count.Field(p, k)) for k in range(1, K + 1)]
        e = newton(P)
        deg = max(k for k in range(len(e)) if e[k] != 0)
        poly = sp.Poly(sum((-1) ** k * e[k] * sp.Symbol("x") ** (deg - k) for k in range(deg + 1)), sp.Symbol("x"))
        print(f"p = {p}: sums {P[:4]}..., numbers: degree {deg} (of {K} sums), equation {sp.factor(poly.as_expr())}", flush=True)
        bad[p] = (deg, [int(v) if v.denominator == 1 else str(v) for v in e[:deg + 1]], str(sp.factor(poly.as_expr())))
    out["bad"] = bad
    json.dump(out, open(__file__.replace(".py", ".json"), "w"), indent=1)
    if "--bad-only" in sys.argv:
        sys.exit()
    # --- good primes
    primes = [int(p) for p in sp.primerange(7, B + 1)]
    with Pool(4) as pool:
        tr = dict(pool.map(trace, primes, chunksize=8))
    print("traces for", len(tr), "primes", round(time.time() - t0), "s", flush=True)
    factors = {}
    for p in primes:
        a = tr[p]
        if p * p <= B:
            eps = int(sp.legendre_symbol(-1, p))
            P2 = t6(count.Field(p, 2)) - p ** 4
            b = (a * a - P2) // 2
            factors[p] = [1, -a, b, -p ** 5 * a, p ** 10]
        else:
            factors[p] = [1, -a]
    out["traces"] = {str(p): tr[p] for p in primes[:40]}
    np.save(__file__.replace(".py", "_traces.npy"), np.array([[p, tr[p]] for p in primes], dtype=np.int64))
    json.dump({str(p): [int(x) for x in f] for p, f in factors.items() if p * p <= B}, open(__file__.replace(".py", "_factors.json"), "w"))
    print("factors ready", round(time.time() - t0), "s", flush=True)
