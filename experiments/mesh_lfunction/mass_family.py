"""More masses for the identity L(2) = r x pi^2 x (y0 th y2 - y2 th y0) (found at M = 32 with r = -1/32).

For a mass M: build the degree-4 L-function of u1 + u2 + u3 + u4 = M. Good primes from counts (wzh_lfunction.t).
Bad primes p | (M^2 - 16)(M^2 - 64), p odd: factor from counts over p, .., p^4 (degree drops; exponent 4 - degree).
p | M odd and p = 2: try the factor from counts, then a small search; conductor and sign fixed by the functional
equation. Then test L(2) (sign +) against pi^2 W02 with a rational multiplier, and other cross-products.
Usage: python3 mass_family.py 9 [more masses]
"""
import itertools
import sys

import mpmath as mp
import numpy as np

import periods4d as P
from wzh_lfunction import newton, primes, t


def count_factor(p, M):
    e = newton([t(p, k, M) for k in range(1, 5)])
    c = [int((-1) ** i * e[i]) if e[i].denominator == 1 else None for i in range(5)]
    if None in c:
        return None
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


GOOD = {}
BAD = {}


def good_factors(M, B, skip):
    key = (M, B)
    if key in GOOD:
        return GOOD[key]
    fac = {}
    for p in primes(3, B):
        if p in skip:
            continue
        if p in fac:
            continue
        u = np.arange(p, dtype=np.int64)
        sq = np.zeros(p, dtype=bool)
        sq[(u * u) % p] = True
        v = (u * u - 4) % p
        F = np.fft.fft(np.where(v == 0, 0, np.where(sq[v], 1, -1)).astype(float))
        S2 = np.rint(np.real(np.fft.ifft(F * F))).astype(np.int64)
        T4 = int(np.dot(S2, np.roll(np.roll(S2[::-1], 1), M % p)))
        t1 = -T4 - 3 - 2 * p + 3 * p * (1 + int(S2[M % p]))
        fac[p] = [1, -t1, (t1 * t1 - t(p, 2, M)) // 2, -p ** 3 * t1, p ** 6] if p * p <= B else [1, -t1]
    GOOD[key] = fac
    return fac


def coeffs(M, badfac, B):
    fac = {**good_factors(M, B, set(badfac) | BAD.get(M, set())), **badfac}
    an = np.zeros(B + 1, dtype=object)
    an[1] = 1
    for p in sorted(fac):
        c, s, pk = fac[p], [1], p
        while pk <= B:
            s.append(-sum(c[j] * s[len(s) - j] for j in range(1, min(len(s), len(c) - 1) + 1)))
            pk *= p
        new = an.copy()
        for k in range(1, len(s)):
            idx = np.arange(1, B // p ** k + 1)
            new[idx * p ** k] += an[idx] * s[k]
        an = new
    return [int(x) for x in an[1:]]


SHORT = 4000


def build(M, pari, B=int(__import__("os").environ.get("BIG", 20000)), verbose=True):
    bad = [p for p in primes(2, 200) if (2 * M * (M * M - 16) * (M * M - 64)) % p == 0]
    BAD[M] = set(bad)
    fixed, cond = {}, 1
    unknown = []
    for p in bad:
        if p == 2 or M % p == 0:
            unknown.append(p)
            continue
        c = count_factor(p, M)
        fixed[p] = c
        cond *= p ** (4 - (len(c) - 1))
    if verbose:
        print(f"M = {M}: bad primes {bad}; from counts {fixed}; to search {unknown}", flush=True)
    # candidates at the unknown primes: from counts (if integral), good-type factors, and small lists
    cands = {}
    for p in unknown:
        cs = []
        cf = count_factor(p, M)
        if cf:
            cs.append(cf)
        if p == 3 and M % 3 == 0:
            cs.append([1, 1, 15, -81])                  # as for M = 18, 21
        if p == 7 and M % 7 == 0:
            cs.append([1, -31, 511, -2401])             # as for M = 21
        cs += [[1], [1, -p], [1, p], [1, -p ** 2], [1, p ** 2], [1, 0, -p ** 2], [1, 0, p ** 2], [1, 0, -p ** 4], [1, 0, p ** 4]]
        cands[p] = cs
    best = None
    for choice in itertools.product(*[cands[p] for p in unknown]):
        fac = dict(fixed)
        N = cond
        for p, c in zip(unknown, choice):
            fac[p] = c
        for exps in itertools.product(*[range(0, 9 if p == 2 else 3) for p in unknown]):
            if any(p != 2 and ((len(c) - 1) + e > 4 or (len(c) == 5 and e)) for p, c, e in zip(unknown, choice, exps)):  # 2 is not capped (M = 32 has 1 - 2T with 2^4)
                continue
            NN = N * int(np.prod([p ** e for p, e in zip(unknown, exps)]))
            an = coeffs(M, fac, min(B, SHORT))
            pari(f"an={an}")
            for eps in (1, -1):
                pari(f"Lt=lfuncreate([an,0,[-1,0,0,1],4,{NN},{eps}])")
                try:
                    bits = -int(pari("lfuncheckfeq(Lt)"))
                except Exception:
                    continue
                if best is None or bits > best[0]:
                    best = (bits, dict(fac), NN, eps)
    bits, fac, N, eps = best
    if verbose:
        print(f"   best: conductor {N}, sign {eps:+d}, factors at searched primes "
              f"{ {p: fac[p] for p in unknown} }, functional equation {bits} bits (short check)", flush=True)
    an = coeffs(M, fac, B)
    pari(f"an={an}")
    pari(f"L=lfuncreate([an,0,[-1,0,0,1],4,{N},{eps}])")
    full = -int(pari("lfuncheckfeq(L)"))
    if verbose:
        print(f"   with {B} coefficients: functional equation {full} bits", flush=True)
    return N, eps, full


def test(M, pari):
    N, eps, bits = build(M, pari)
    mp.mp.dps = 45
    y, ty = P.periods(mp.mpf(1) / M ** 2, N=1500)
    W02 = y[0] * ty[2] - y[2] * ty[0]
    g = lambda s: mp.mpf(str(pari(s)).replace(" E", "e"))
    if eps == 1:
        L2 = g("lfun(L,2)")
        r = L2 / (mp.pi ** 2 * W02)
        print(f"   L(2) = {mp.nstr(L2, 25)};  L(2) / (pi^2 W02) = {mp.nstr(r, 30)} = {mp.identify(r)}", flush=True)
    else:
        print(f"   sign -: L(2) = 0 (not in the family of the M = 32 identity)", flush=True)


if __name__ == "__main__":
    import cypari
    pari = cypari.pari
    pari.allocatemem(4 * 10 ** 9)
    pari.default("realprecision", 45)
    import os
    SHORT = int(os.environ.get("SHORT", 4000))
    for M in map(int, sys.argv[1:] or ["9"]):
        test(M, pari)
