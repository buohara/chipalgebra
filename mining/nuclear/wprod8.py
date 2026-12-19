"""By value, for the threshold card of the free pair on the 4D mesh (8D band edge E = 16, six numbers).
Run time: about 6 minutes for the solutions (stage P), 1 minute for the search (stage match).

A six-number piece has three periods of each kind, so its values are expected to be 3 x 3 cross-products
(triple products) of solutions. With j of the eight directions evanescent,
    P_j(M) = integral_0^oo exp(-M t) I0(2t)^(8-j) K0(2t)^j dt   at M = 16,   ' = d/dM,
    W_jk  = P_j P_k' - P_j' P_k,
    W_jkl = the triple product of the rows (P, P', P'') of the solutions j, k, l.
P_0 is the Green function G_8(16), the reciprocal of the binding threshold of a pair on the 8D mesh.
Tested: L(3), L(5), L'(4) of the L-function of lfun8_check.py against W pi^a, a = -10..10, as fractions with
numerator and denominator below 20000, to 22 digits. One solution alone and pairs are tried as controls.

Usage: python3 wprod8.py P | match
"""
import json
import sys
from fractions import Fraction
from itertools import combinations

import mpmath as mp

mp.mp.dps = 34
N, M = 8, 16
HERE = __file__.rsplit("/", 1)[0]


def tail(power_t, S, terms=140):
    """integral_S^oo t^power_t (exp(-2t) I0(2t))^N dt by the asymptotic series"""
    a = [mp.mpf(1)]
    for k in range(1, terms):
        a.append(a[-1] * (2 * k - 1) ** 2 / (8 * k))
    b = [mp.mpf(1)] + [mp.mpf(0)] * (terms - 1)
    for _ in range(N):
        b = [sum(b[i] * a[k - i] for i in range(k + 1)) for k in range(terms)]
    total, best = mp.mpf(0), None
    for k in range(terms):
        e = mp.mpf(power_t) - k - mp.mpf(N) / 2
        term = b[k] * mp.mpf(2) ** (-k) * (4 * mp.pi) ** (-mp.mpf(N) / 2) * (-(S ** (e + 1)) / (e + 1))
        if best is not None and abs(term) > best:
            break
        best = abs(term)
        total += term
    return total


def P(j, power_t):
    f = lambda t: t ** power_t * (mp.besseli(0, 2 * t) * mp.exp(-2 * t)) ** (N - j) * (mp.besselk(0, 2 * t) * mp.exp(2 * t)) ** j * mp.exp(-4 * j * t)
    if j == 0:
        S = 60
        return mp.quad(f, [0, 0.5, 1, 2, 4, 8, 16, 32, S]) + tail(power_t, S)
    return mp.quad(f, [0, mp.mpf(10) ** -6, mp.mpf(10) ** -3, 0.05, 0.25, 0.5, 1, 2, 4, 8, 16, 32, 64 / j + 8])


def simple(x, bound=20000, tol=mp.mpf(10) ** -22):
    if x == 0:
        return None
    sign = 1 if x > 0 else -1
    x = abs(x)
    h0, h1, k0, k1, y = 0, 1, 1, 0, x
    for _ in range(40):
        a = int(mp.floor(y))
        h0, h1, k0, k1 = h1, a * h1 + h0, k1, a * k1 + k0
        if k1 > bound or h1 > bound:
            return None
        if abs(x - mp.mpf(h1) / k1) < tol * x:
            return Fraction(sign * h1, k1)
        if y == a:
            return None
        y = 1 / (y - a)
    return None


if __name__ == "__main__":
    if sys.argv[1] == "P":
        out = {}
        for j in range(N + 1):
            out[str(j)] = [mp.nstr(P(j, 0), 32), mp.nstr(-P(j, 1), 32), mp.nstr(P(j, 2), 32)]
            print(j, out[str(j)], flush=True)
            json.dump(out, open(f"{HERE}/wprod8_P.json", "w"), indent=1)
    else:
        Pj = {int(j): [mp.mpf(v) for v in vs] for j, vs in json.load(open(f"{HERE}/wprod8_P.json")).items()}
        L = json.load(open(f"{HERE}/lfun8.json"))
        vals = {k: mp.mpf(L[k]) for k in ("L3", "L5", "L'4")}
        periods = {}
        for j in Pj:
            for d, nm in enumerate(("", "'", "''")):
                periods[f"P_{j}{nm}"] = (1, Pj[j][d])
        for j, k in combinations(sorted(Pj), 2):
            periods[f"W_{j}{k}"] = (2, Pj[j][0] * Pj[k][1] - Pj[j][1] * Pj[k][0])
            periods[f"W''_{j}{k}"] = (2, Pj[j][0] * Pj[k][2] - Pj[j][2] * Pj[k][0])
            periods[f"W'''_{j}{k}"] = (2, Pj[j][1] * Pj[k][2] - Pj[j][2] * Pj[k][1])
        for j, k, l in combinations(sorted(Pj), 3):
            periods[f"W_{j}{k}{l}"] = (3, mp.det(mp.matrix([Pj[j], Pj[k], Pj[l]])))
        tried, hits = {1: 0, 2: 0, 3: 0}, []
        for name, v in vals.items():
            for nm, (size, w) in periods.items():
                for a in range(-10, 11):
                    tried[size] += 1
                    fr = simple(v / (w * mp.pi ** a))
                    if fr is not None:
                        hits.append([name, nm, a, str(fr), size])
                        print(f"{name} = {fr} pi^{a} {nm}    ({nm} = {mp.nstr(w, 15)})")
        print("tried", tried, " hits", len(hits))
        json.dump({"tried": tried, "hits": hits}, open(f"{HERE}/wprod8.json", "w"), indent=1)
