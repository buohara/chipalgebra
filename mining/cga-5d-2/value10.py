"""By value, at the band edge M = 10: is the Green function of the 5D mesh a simple multiple of a value of the
four-number L-function found there (conductor 120)? The 4D analogue holds (board 32: G(8) = 3 L(6.4.a.a, 2)/pi^2).

G(M) = integral over the 5D zone of 1 / (M - 2 sum cos k_i) = integral_0^inf exp(-M t) I_0(2t)^5 dt (sign: positive
for M >= 10; limit: M G(M) -> 1 for large M). G'(M) is the same integral with -t. Tail beyond T = 60 by the
asymptotic series of I_0. Tested: L(s) / (X pi^a), s = 2, 3, a = -6..6, X in {G, G', G^2, G G', G'^2}, and its
square (to allow a square root), against fractions with numerator and denominator below 2000.
Run time: 1 minute. Writes value10.json.
"""
import json
from fractions import Fraction

import mpmath as mp

import lfun5
import lib5

mp.mp.dps = 34
pari = lfun5.pari


def tail_series(T, power_t, terms=30):
    """integral_T^inf t^power_t (exp(-2t) I_0(2t))^5 dt by the asymptotic series in 1/(2t)"""
    c = [mp.mpf(1)]
    for k in range(1, terms):
        c.append(c[-1] * (2 * k - 1) ** 2 / (8 * k))          # I_0(x) exp(-x) sqrt(2 pi x) = sum c_k x^-k
    ser = [mp.mpf(1)] + [mp.mpf(0)] * (terms - 1)
    for _ in range(5):
        ser = [sum(ser[i] * c[k - i] for i in range(k + 1)) for k in range(terms)]
    tot = mp.mpf(0)
    for k in range(terms):
        # term: ser_k (2t)^-k (4 pi t)^(-5/2) t^power_t
        e = mp.mpf(power_t) - k - mp.mpf(5) / 2
        tot += ser[k] * mp.mpf(2) ** (-k) * (4 * mp.pi) ** (-mp.mpf(5) / 2) * (-(T ** (e + 1)) / (e + 1))
    return tot


def green(power_t, T=60):
    f = lambda t: t ** power_t * (mp.besseli(0, 2 * t) * mp.exp(-2 * t)) ** 5
    pts = [0, 0.5, 1, 2, 4, 8, 16, 32, T]
    return mp.quad(f, pts) + tail_series(mp.mpf(T), power_t)


if __name__ == "__main__":
    G, G1 = green(0), -green(1)
    print("G(10) =", G, "   G'(10) =", G1, "   check with T = 90:", mp.nstr(green(0, 90) - G, 5))
    # the L-function at M = 10 (special.json), at 38 digits
    r = next(x for x in json.load(open("special.json")) if x["M"] == 10)
    tab = lfun5.load(60000)
    L = lfun5.Special(10, 59999, tab)
    an = L.an(two=r["factor_2"])
    pari("default(realprecision, 38)")
    bits = lfun5.check(an, r["N"], r["sign"], "[-1,0,0,1]")
    vals = {s: mp.mpf(str(pari(f"lfun(L,{s})"))) for s in (2, 3)}
    vals["5/2"] = mp.mpf(str(pari("lfun(L,5/2)")))
    pari("default(realprecision, 19)")
    print("functional equation at 38 digits:", bits, "bits;  L(2) =", vals[2], " L(3) =", vals[3], " L(5/2) =", vals["5/2"])
    hits, tried = [], 0
    X = {"G": G, "G'": G1, "G^2": G * G, "G G'": G * G1, "G'^2": G1 * G1}
    for s, Lv in vals.items():
        for name, x in X.items():
            for a in range(-6, 7):
                ratio = Lv / (x * mp.pi ** a)
                for label, z in (("", ratio), ("squared", ratio * ratio)):
                    tried += 1
                    fr = Fraction(str(mp.nstr(z, 30))).limit_denominator(2000)
                    if abs(fr.numerator) < 2000 and abs(z - mp.mpf(fr.numerator) / fr.denominator) < mp.mpf(10) ** -20 * abs(z):
                        hits.append({"s": str(s), "X": name, "power_of_pi": a, "form": label, "fraction": str(fr)})
    print("simple fractions found:", len(hits), "of", tried, hits)
    json.dump({"G10": str(G), "G10_prime": str(G1), "L": {str(k): str(v) for k, v in vals.items()}, "feq_bits_38_digits": bits,
               "tried": tried, "hits": hits}, open("value10.json", "w"), indent=1)
