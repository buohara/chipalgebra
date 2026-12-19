"""The value relation below the massless point 2: M = 1 and M = 0 (Gamma_R(s-1), so L(2) and L(3) are critical).
Only P_3 and P_4 converge there (M > 10 - 4j), so the one cross-product is W_34 = P_3 P_4' - P_3' P_4.
Test as in values.py: L(s) / (X pi^a), s = 2, 5/2, 3, a = -8 .. 8, X in {W_34, P_3, P_4, P_3', P_4'}, plain and
squared, against fractions with numerator and denominator below 5000, to 20 digits.
Run time: 1 minute. Writes values_low.json.
"""
import json
from fractions import Fraction

import mpmath as mp

import lfun5
import values

mp.mp.dps = 34
pari = lfun5.pari
tab = lfun5.load(60000)
out = {}
for M in ("1", "0"):
    r = json.load(open(f"centre/{M}.json"))
    Mq = Fraction(M)
    L = lfun5.Lfun(Mq, 59999, tab)
    two = r["factor_open"] if r["exp_open"] else lfun5.TWO_ODD
    an = L.an(two=two)
    pari("default(realprecision, 38)")
    bits = lfun5.check(an, r["N"], 1, "B")
    vals = {s: mp.mpf(str(pari(f"lfun(L,{s})"))) for s in ("2", "5/2", "3")}
    pari("default(realprecision, 19)")
    P = {j: values.period(Mq, j, 0) for j in (3, 4)}
    dP = {j: -values.period(Mq, j, 1) for j in (3, 4)}
    X = {"W_34": P[3] * dP[4] - dP[3] * P[4], "P_3": P[3], "P_4": P[4], "P_3'": dP[3], "P_4'": dP[4]}
    hits, tried = [], 0
    for s, Lv in vals.items():
        for name, x in X.items():
            for a in range(-8, 9):
                ratio = Lv / (x * mp.pi ** a)
                for label, z in (("", ratio), ("squared", ratio * ratio)):
                    tried += 1
                    fr = Fraction(str(mp.nstr(z, 30))).limit_denominator(5000)
                    err = abs(z - mp.mpf(fr.numerator) / fr.denominator) / abs(z)
                    if abs(fr.numerator) < 5000 and err < mp.mpf(10) ** -20:
                        hits.append({"s": s, "X": name, "power_of_pi": a, "form": label, "fraction": str(fr)})
    print(f"M = {M}: conductor {r['N']}, functional equation {bits} bits at 38 digits; L(2) = {mp.nstr(vals['2'], 25)}; simple fractions: {len(hits)} of {tried}", hits, flush=True)
    out[M] = {"N": r["N"], "feq_bits": bits, "L": {k: str(v) for k, v in vals.items()}, "P": {j: str(v) for j, v in P.items()},
              "dP": {j: str(v) for j, v in dP.items()}, "tried": tried, "hits": hits}
json.dump(out, open("values_low.json", "w"), indent=1)
