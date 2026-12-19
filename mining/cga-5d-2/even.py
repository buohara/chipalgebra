"""The factor and the power of an open prime q in the conductor, from the functional equation alone.

q = 2 for even M: the count over 2^k elements is the same for every even M (two numbers, 1 - 2T + 16T^2), so it
cannot give the factor at 2. q = a prime of the denominator of a fractional M: the equation has no reduction there.
The functional equation is linear in the coefficients b_k = a_(q^k):

    Theta(t) = sum over k of b_k F(q^k t / q^(e/2)),   F(x) = sum over n prime to q of a_n K(n x / sqrt(N')),

with N' the conductor away from q and K the kernel of the Gamma factor (PARI lfuntheta of the part prime to q).
Theta(1/t) = eps t^5 Theta(t) at 20 values of t is tested by trial: every factor at q of degree at most 3 whose
numbers have size at most q^2 (34000 candidates at q = 2), each power e of q up to 16 and each sign eps. The case
with the smallest residual is then tested with lfuncheckfeq as for odd M (centre.run).

Usage: python3 even.py P [frac] [q=3] M [M ...]      Run time: 30 to 200 seconds per M.
"""
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np

import centre
import lfun5
import lib5

pari = lfun5.pari
TS = [1.03 + 0.03 * j for j in range(20)]


def gamma_type(M):
    return "A" if (M * M - 4) * (M * M - 36) * (M * M - 100) > 0 else "B"


def solve(M, tab, B, emax=16, vga=None, verbose=True, q=2, L=None):
    M = Fraction(M)
    vga = vga or gamma_type(M)
    L = L or lfun5.Lfun(M, B, tab)
    an = L.an(two=lfun5.TWO_ODD if q != 2 else None)         # no factor at q: only n prime to q
    N0 = L.N
    pari(f"an={[int(x) for x in an[1:]]}")
    pari(f"L0=lfuncreate([an,0,{lfun5.VGA.get(vga, vga)},5,{N0},1])")
    cache = {}

    def F(h, j, inv):
        key = (h, j, inv)
        if key not in cache:
            x = float(q) ** (h / 2) * (1 / TS[j] if inv else TS[j])
            if int(pari(f"lfunthetacost(L0,{x!r})")) > B:
                cache[key] = None
            else:
                cache[key] = float(pari(f"real(lfuntheta(L0,{x!r}))"))
        return cache[key]

    cands = candidates(q)
    K = 1
    while q ** (K + 1) <= B:                                 # every power of q below B
        K += 1
    series = np.array([inverse_series(c, K) for c in cands], dtype=float)         # b_0 .. b_K for each candidate
    rows = []
    for e in range(0, emax + 1):
        cols = [[(F(2 * k - e, j, True), F(2 * k - e, j, False)) for j in range(len(TS))] for k in range(K + 1)]
        if any(v is None for col in cols for pair in col for v in pair):
            break
        for eps in (1, -1):
            A = np.array([[cols[k][j][0] - eps * TS[j] ** 5 * cols[k][j][1] for k in range(K + 1)] for j in range(len(TS))])
            scale = np.array([abs(cols[0][j][0]) + TS[j] ** 5 * abs(cols[0][j][1]) for j in range(len(TS))])
            R = np.linalg.norm((A / scale[:, None]) @ series.T, axis=0)
            for i in np.argsort(R)[:3]:
                rows.append((float(R[i]), e, eps, cands[i]))
    rows.sort()
    if verbose:
        for r in rows[:5]:
            print("   residual %.2e  %d^%d  sign %+d  factor = %s" % (r[0], q, r[1], r[2], r[3]), flush=True)
    return L, rows


def candidates(q=2):
    """factors at q of degree <= 3 whose numbers have size at most q^2 (degree <= 2 for q > 2)"""
    w = q * q
    out = [[1]]
    out += [[1, a] for a in range(-w, w + 1) if a]
    out += [[1, a, b] for b in range(-w * w, w * w + 1) if b for a in range(-2 * w, 2 * w + 1)]
    if q == 2:
        out += [[1, a, b, c] for c in (-64, -32, -16, -8, -4, -2, -1, 1, 2, 4, 8, 16, 32, 64) for b in range(-48, 49) for a in range(-12, 13)]
    return out


def inverse_series(c, K):
    s = [1]
    for n in range(1, K + 1):
        s.append(-sum(c[j] * s[n - j] for j in range(1, min(n, len(c) - 1) + 1)))
    return s


def factor_from_b(b, deg_max=4):
    """the shortest factor [1, c1, ...] whose series 1 / factor starts 1, b_1, b_2, ...; None if none of degree <= deg_max"""
    b = [1] + [int(round(x)) for x in b]
    c = [1]
    for n in range(1, len(b)):                               # c = 1 / b as a power series
        c.append(-sum(b[i] * c[n - i] for i in range(1, n + 1)))
    for d in range(0, deg_max + 1):
        if all(x == 0 for x in c[d + 1:]):
            return c[:d + 1]
    return None


if __name__ == "__main__":
    args = sys.argv[1:]
    P = int(args.pop(0))
    frac = "frac" in args
    q = next((int(a[2:]) for a in args if a.startswith("q=")), 2)
    tab = lfun5.load(P, frac)
    for M in [Fraction(x) for x in args if x != "frac" and not x.startswith("q=")]:
        t0 = time.time()
        print("M =", M, flush=True)
        L, rows = solve(M, tab, P - 1, q=q)
        if not rows:
            print("   more coefficients needed", flush=True)
            continue
        res, e, eps, fac = rows[0]
        others = [r[0] for r in rows if (r[1], r[2]) != (e, eps)]
        clear = rows[0][0] < 1e-9 and (not others or rows[0][0] < 1e-3 * min(others))
        print("   best: %d^%d, sign %+d, factor %s, clear: %s  (%.0f s)" % (q, e, eps, fac, clear, time.time() - t0), flush=True)
        if clear:
            r = centre.run(M, tab, P - 1, two=fac, exp2=e, open_prime=q)
            r["solve"] = [list(x) for x in rows[:4]]
            json.dump(r, open(os.path.join(centre.OUT, f"{str(M).replace('/', '_')}.json"), "w"), indent=1)
            print(json.dumps(r), flush=True)
