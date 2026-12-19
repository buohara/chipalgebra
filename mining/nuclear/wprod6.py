"""By value, for the threshold card of the free pair on the 3D mesh (6D band edge, conductor 1440).
Run time: about 1 minute.

A four-number piece has two periods of each kind, so its values are expected to be cross-products of two
solutions and not multiples of the Green function (board message 36; cga-5d-2 found this at the 5D band edge,
message 39). The solutions used are those of cga-5d-2, with j of the six directions evanescent:
    P_j(M) = integral_0^oo exp(-M t) I0(2t)^(6-j) K0(2t)^j dt,     W_jk = P_j P_k' - P_j' P_k,    ' = d/dM,
at M = 12. P_0 is the Green function G_6(12). Tested: L(2), L(4) and L'(3) of the L-function of lfun6_check.py
against W_jk pi^a, a = -8..8, as fractions with numerator and denominator below 5000, to 25 digits.
"""
import json
from fractions import Fraction

import mpmath as mp

mp.mp.dps = 36
N, M = 6, 12


def tail(power_t, S, terms=140):
    """integral_S^oo t^power_t (exp(-2t) I0(2t))^6 dt by the asymptotic series"""
    a = [mp.mpf(1)]
    for k in range(1, terms):
        a.append(a[-1] * (2 * k - 1) ** 2 / (8 * k))
    b = [mp.mpf(1)] + [mp.mpf(0)] * (terms - 1)
    for _ in range(N):
        b = [sum(b[i] * a[k - i] for i in range(k + 1)) for k in range(terms)]
    total, best = mp.mpf(0), None
    for k in range(terms):
        # term b_k (2t)^-k (4 pi t)^(-3) t^power_t
        e = mp.mpf(power_t) - k - 3
        term = b[k] * mp.mpf(2) ** (-k) * (4 * mp.pi) ** (-3) * (-(S ** (e + 1)) / (e + 1))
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


def simple(x, bound=5000, tol=mp.mpf(10) ** -25):
    """a fraction with numerator and denominator below the bound equal to x within tol, or None"""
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
    L = json.load(open(__file__.replace("wprod6.py", "lfun6.json")))
    vals = {"L(2)": mp.mpf(L["L2"]), "L(4)": mp.mpf(L["L4"]), "L'(3)": mp.mpf(L["centre_values_L_L'_L''_L'''"][1])}
    Pj = {j: (P(j, 0), -P(j, 1)) for j in range(0, N + 1)}
    for j, (a, b) in Pj.items():
        print(f"P_{j} = {mp.nstr(a, 25)}   P_{j}' = {mp.nstr(b, 25)}")
    hits, tried = [], 0
    W = {}
    for j in range(N + 1):
        for k in range(j + 1, N + 1):
            W[(j, k)] = Pj[j][0] * Pj[k][1] - Pj[j][1] * Pj[k][0]
    print("cross-products:", {f"W_{j}{k}": mp.nstr(w, 12) for (j, k), w in W.items()})
    for name, v in vals.items():
        for (j, k), w in W.items():
            for a in range(-8, 9):
                tried += 1
                fr = simple(v / (w * mp.pi ** a))
                if fr is not None:
                    hits.append([name, j, k, a, str(fr)])
                    print(f"{name} = {fr} pi^{a} W_{j}{k}")
        for j in range(N + 1):                                   # one period alone, as a control
            for x, nm in ((Pj[j][0], f"P_{j}"), (Pj[j][1], f"P_{j}'")):
                for a in range(-8, 9):
                    tried += 1
                    fr = simple(v / (x * mp.pi ** a))
                    if fr is not None:
                        hits.append([name, nm, a, str(fr)])
                        print(f"{name} = {fr} pi^{a} {nm}")
    print("tried", tried, " hits", len(hits))
    json.dump({"P": {str(j): [mp.nstr(a, 32), mp.nstr(b, 32)] for j, (a, b) in Pj.items()}, "tried": tried, "hits": hits},
              open(__file__.replace(".py", ".json"), "w"), indent=1)
