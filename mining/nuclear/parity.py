"""The parity rule for values at a band edge, tested where it was not used to find anything.  Run time: 2 minutes.

Solutions at the band edge M = 2n of the n-D mesh, with j evanescent directions:
    P_j = integral_0^oo exp(-M t) I0(2t)^(n-j) K0(2t)^j dt.
Found so far: 5D (cga-5d-2) even j with L(2), odd j with L(3); 6D even pair with L(2), L(4); 8D odd triples with
L(3), L(5). The rule read from these: solutions with j even go with even s, solutions with j odd with odd s.
Prediction tested here on the two-number pieces, where one solution is one period:
    4D, M = 8, piece 6.4.a.a:  P_1 or P_3 is a fraction times a power of pi times L(3) (or L(1), the same by the mirror);
                               P_2 or P_4 goes with L(2), as P_0 does.
    3D, M = 6, piece 24.3.h.a: P_2 goes with L(2) as P_0 does; P_1, P_3 with L(1).
Also: ratios of the cross-products of the 6D and 8D pieces, to see which are proportional.
"""
import json
from fractions import Fraction
from itertools import combinations

import mpmath as mp
import cypari

mp.mp.dps = 34
pari = cypari.pari
pari.allocatemem(10 ** 9)
pari("default(realprecision, 38)")
HERE = __file__.rsplit("/", 1)[0]


def simple(x, bound, tol=mp.mpf(10) ** -24):
    if x == 0:
        return None
    sign = 1 if x > 0 else -1
    x = abs(x)
    h0, h1, k0, k1, y = 0, 1, 1, 0, x
    for _ in range(60):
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


def P(n, M, j):
    f = lambda t: (mp.besseli(0, 2 * t) * mp.exp(-2 * t)) ** (n - j) * (mp.besselk(0, 2 * t) * mp.exp(2 * t)) ** j * mp.exp(-4 * j * t)
    return mp.quad(f, [0, mp.mpf(10) ** -6, mp.mpf(10) ** -3, 0.05, 0.25, 0.5, 1, 2, 4, 8, 16, 32, 64 / j + 8])


if __name__ == "__main__":
    out = {"two_number_pieces": [], "ratios": {}}
    passed = tried = 0
    for n, M, N, k, D, label, a5, svals in ((4, 8, 6, 4, 1, "6.4.a.a", 6, (1, 2, 3)), (3, 6, 24, 3, -24, "24.3.h.a", 2, (1, 2))):
        pari(f"mf = mfinit([{N}, {k}, {D}], 1); B = mfeigenbasis(mf)")
        for i in range(1, int(pari("#B")) + 1):
            if str(pari(f"mfcoefs(B[{i}], 7)")).replace(" ", "").split(",")[5] == str(a5) and (label != "24.3.h.a" or int(pari(f"mfcoefs(B[{i}], 7)[8]")) == -10):
                pari(f"L = lfunmf(mf, B[{i}])")
                break
        Ls = {s: mp.mpf(str(pari(f"lfun(L, {s})"))) for s in svals}
        print(label, {s: mp.nstr(v, 15) for s, v in Ls.items()})
        for j in range(1, n + 1):
            pj = P(n, M, j)
            found = []
            for s, v in Ls.items():
                for a in range(-8, 9):
                    fr = simple(pj / (v * mp.pi ** a), 5000)
                    if fr is not None:
                        found.append((s, a, str(fr)))
            ok = bool(found) and all((s - j) % 2 == 0 or (label == "6.4.a.a" and s in (1, 3) and j % 2 == 1) for s, a, fr in found)
            parity_ok = bool(found) and all((s - j) % 2 == 0 for s, a, fr in found)
            tried += 1
            passed += parity_ok
            print(f"   {n}D  P_{j} = {mp.nstr(pj, 20)}:", "; ".join(f"{fr} pi^{a} L({s})" for s, a, fr in found) or "no relation", " parity rule:", parity_ok, flush=True)
            out["two_number_pieces"].append({"mesh": n, "piece": label, "j": j, "P": mp.nstr(pj, 30), "relations": found, "parity_rule": parity_ok})
    print(f"parity rule on the two-number pieces: {passed} of {tried}")
    out["parity"] = [passed, tried]
    # ratios of cross-products
    P6 = {int(j): [mp.mpf(v) for v in vs] for j, vs in json.load(open(f"{HERE}/wprod6.json"))["P"].items()}
    W6 = {(j, k): P6[j][0] * P6[k][1] - P6[j][1] * P6[k][0] for j, k in combinations(sorted(P6), 2)}
    rel = []
    for (a, b) in combinations(sorted(W6), 2):
        for e in range(-8, 9):
            fr = simple(W6[a] / (W6[b] * mp.pi ** e), 10 ** 5, mp.mpf(10) ** -22)
            if fr is not None:
                rel.append([f"W_{a[0]}{a[1]}", f"W_{b[0]}{b[1]}", e, str(fr)])
                print(f"6D: W_{a[0]}{a[1]} = {fr} pi^{e} W_{b[0]}{b[1]}")
    print("6D proportional pairs of cross-products:", len(rel), "of", len(W6) * (len(W6) - 1) // 2)
    out["ratios"]["6D"] = rel
    P8 = {int(j): [mp.mpf(v) for v in vs] for j, vs in json.load(open(f"{HERE}/wprod8_P.json")).items()}
    W8 = {t: mp.det(mp.matrix([P8[t[0]], P8[t[1]], P8[t[2]]])) for t in combinations(sorted(P8), 3)}
    rel = []
    for (a, b) in combinations(sorted(W8), 2):
        for e in range(-8, 9):
            fr = simple(W8[a] / (W8[b] * mp.pi ** e), 10 ** 5, mp.mpf(10) ** -20)
            if fr is not None:
                rel.append(["W_%d%d%d" % a, "W_%d%d%d" % b, e, str(fr)])
                print("8D: W_%d%d%d = %s pi^%d W_%d%d%d" % (a + (fr, e) + b))
    print("8D proportional pairs of triple products:", len(rel), "of", len(W8) * (len(W8) - 1) // 2)
    out["ratios"]["8D"] = rel
    json.dump(out, open(f"{HERE}/parity.json", "w"), indent=1)
