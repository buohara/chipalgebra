"""By value at the three massless points M = 10, 6, 2: the critical values L(2), L(3) of the four-number piece
against cross-products of two periods of the mesh.

Periods: P_j(M) = integral_0^inf exp(-M t) I_0(2t)^(5-j) K_0(2t)^j dt, j = 0 .. 4.
Meaning: 1 / (M - u1 - .. - u5) integrated over waves with 5 - j propagating directions (step factor a phase,
I_0(2t) = mean of exp(2t cos k)) and j evanescent directions (step factor real and negative, u <= -2,
K_0(2t) = integral of exp(-2t cosh x) over x >= 0). P_0 = G, the Green function of the mesh at the origin.
Sign and limit: P_0(M) is positive for M >= 10 and M P_0(M) -> 1 for large M; P_0(10) = 0.1156308... is the known
Watson integral of the 5D mesh. P_j(M) converges for M > 10 - 4j, so j = 0..4 at M = 10, j = 2..4 at M = 6 and
j = 3, 4 at M = 2. P_j' is the derivative in M (the same integral with -t).
Cross-products: W_jk = P_j P_k' - P_j' P_k.
Test: L(s) / (X pi^a), s = 2, 3 (the two critical values) and 5/2, a = -8 .. 8, X a cross-product or a single
period or derivative; the ratio or its square against fractions with numerator and denominator below 2000, to 20
digits. L at 38 digits from the factors of special.json.
Run time: 2 minutes. Writes values.json.
"""
import json
from fractions import Fraction

import mpmath as mp

import lfun5
import value10

mp.mp.dps = 34
pari = lfun5.pari


def period(M, j, power_t):
    if j == 0:
        assert M == 10
        return value10.green(power_t)
    rate = M - 10 + 4 * j                                    # the integrand decays like exp(-rate t)
    f = lambda t: t ** power_t * (mp.besseli(0, 2 * t) * mp.exp(-2 * t)) ** (5 - j) * (mp.besselk(0, 2 * t) * mp.exp(2 * t)) ** j * mp.exp(-rate * t)
    T = mp.mpf(120) / rate
    return mp.quad(f, [0, mp.mpf(1) / 100, mp.mpf(1) / 10, 0.5, 1, 2, 4, 8, T / 4, T / 2, T])


if __name__ == "__main__":
    tab = lfun5.load(60000)
    special = {x["M"]: x for x in json.load(open("special.json"))}
    out = {}
    for M in (10, 6, 2):
        r = special[M]
        L = lfun5.Special(M, 59999, tab)
        an = L.an(two=r["factor_2"])
        pari("default(realprecision, 38)")
        bits = lfun5.check(an, r["N"], r["sign"], "[-1,0,0,1]")
        vals = {s: mp.mpf(str(pari(f"lfun(L,{s})"))) for s in ("2", "5/2", "3")}
        pari("default(realprecision, 19)")
        js = [j for j in range(5) if M > 10 - 4 * j or (M == 10 and j == 0)]
        P = {j: period(M, j, 0) for j in js}
        dP = {j: -period(M, j, 1) for j in js}
        X = {f"W_{j}{k}": P[j] * dP[k] - dP[j] * P[k] for j in js for k in js if j < k}
        X.update({f"P_{j}": P[j] for j in js})
        X.update({f"P_{j}'": dP[j] for j in js})
        hits, tried = [], 0
        for s, Lv in vals.items():
            for name, x in X.items():
                for a in range(-8, 9):
                    ratio = Lv / (x * mp.pi ** a)
                    for label, z in (("", ratio), ("squared", ratio * ratio)):
                        tried += 1
                        fr = Fraction(str(mp.nstr(z, 30))).limit_denominator(2000)
                        err = abs(z - mp.mpf(fr.numerator) / fr.denominator) / abs(z)
                        if abs(fr.numerator) < 2000 and err < mp.mpf(10) ** -20:
                            hits.append({"s": s, "X": name, "power_of_pi": a, "form": label, "fraction": str(fr),
                                         "digits": int(-mp.log10(err)) if err else 34})
        print(f"M = {M}: conductor {r['N']}, functional equation {bits} bits at 38 digits; L(2) = {mp.nstr(vals['2'], 30)}, L(3) = {mp.nstr(vals['3'], 30)}")
        for j in js:
            print(f"   P_{j} = {mp.nstr(P[j], 30)}   P_{j}' = {mp.nstr(dP[j], 30)}")
        print(f"   simple fractions: {len(hits)} of {tried}")
        for h in hits:
            print(f"      L({h['s']}){'^2' if h['form'] else ''} = {h['fraction']} x (pi^{h['power_of_pi']} {h['X']}){'^2' if h['form'] else ''}   ({h['digits']} digits)")
        out[M] = {"N": r["N"], "feq_bits": bits, "L": {k: str(v) for k, v in vals.items()}, "P": {j: str(v) for j, v in P.items()},
                  "dP": {j: str(v) for j, v in dP.items()}, "tried": tried, "hits": hits}
    # generic masses between the massless points 6 and 10 (Gamma_R(s-1): s = 2 and s = 3 are critical values)
    import centre  # noqa: F401
    ftab = lfun5.load(60000, True)
    for M in ("8", "7", "9", "13/2"):
        r = json.load(open(f"centre/{M.replace('/', '_')}.json"))
        Mq = Fraction(M)
        t = ftab if "/" in M else tab
        L = lfun5.Lfun(Mq, 59999, t)
        two = r["factor_open"] if r["open_prime"] == 2 else lfun5.TWO_ODD
        an = L.an(two=two)
        digits = 38
        pari("default(realprecision, 38)")
        bits = lfun5.check(an, r["N"], 1, "B")
        if bits is None:
            digits = 19
            pari("default(realprecision, 19)")
            bits = lfun5.check(an, r["N"], 1, "B")
        vals = {s: mp.mpf(str(pari(f"lfun(L,{s})"))) for s in ("2", "5/2", "3")}
        pari("default(realprecision, 19)")
        js = [1, 2, 3, 4]
        P = {j: period(Mq, j, 0) for j in js}
        dP = {j: -period(Mq, j, 1) for j in js}
        d2P = {j: period(Mq, j, 2) for j in js}
        X = {f"W_{j}{k}": P[j] * dP[k] - dP[j] * P[k] for j in js for k in js if j < k}
        for a_, b_, c_ in ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4)):
            X[f"D_{a_}{b_}{c_}"] = mp.det(mp.matrix([[P[a_], dP[a_], d2P[a_]], [P[b_], dP[b_], d2P[b_]], [P[c_], dP[c_], d2P[c_]]]))
        tol = mp.mpf(10) ** (-20 if digits == 38 else -13)
        hits, tried = [], 0
        for s, Lv in vals.items():
            for name, x in X.items():
                for a in range(-8, 9):
                    ratio = Lv / (x * mp.pi ** a)
                    for label, z in (("", ratio), ("squared", ratio * ratio)):
                        tried += 1
                        fr = Fraction(str(mp.nstr(z, 30))).limit_denominator(5000)
                        err = abs(z - mp.mpf(fr.numerator) / fr.denominator) / abs(z)
                        if abs(fr.numerator) < 5000 and err < tol:
                            hits.append({"s": s, "X": name, "power_of_pi": a, "form": label, "fraction": str(fr),
                                         "digits": int(-mp.log10(err)) if err else 34})
        print(f"M = {M}: conductor {r['N']}, functional equation {bits} bits at {digits} digits; L(2) = {mp.nstr(vals['2'], 25)}, L(3) = {mp.nstr(vals['3'], 25)}")
        print(f"   simple fractions: {len(hits)} of {tried}")
        for h in hits:
            print(f"      L({h['s']}){'^2' if h['form'] else ''} = {h['fraction']} x (pi^{h['power_of_pi']} {h['X']}){'^2' if h['form'] else ''}   ({h['digits']} digits)")
        out[M] = {"N": r["N"], "feq_bits": bits, "digits": digits, "L": {k: str(v) for k, v in vals.items()}, "P": {j: str(v) for j, v in P.items()},
                  "dP": {j: str(v) for j, v in dP.items()}, "d2P": {j: str(v) for j, v in d2P.items()}, "tried": tried, "hits": hits}
    json.dump(out, open("values.json", "w"), indent=1)
