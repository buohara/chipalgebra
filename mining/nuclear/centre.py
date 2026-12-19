"""The band centre E = 0 of the 6D and 8D free field: the numbers there, by counting.  Run time: about 1 minute.

Literature (one search): at E = 0 the sum over the mesh is a moment of Kloosterman sums, and the L-functions of
these moments are known (Broadhurst and Roberts; Fresan, Sabbah and Yu): the 6th moment is the form 6.4.a.a and
the 8th moment the form 6.6.a.a. The step-factor form gives the sum over squares only, so a second piece twisted
by (./p) is expected beside each. Test: the numbers at E = 0 from counts over p^k with no mirror assumed, and
whether p * (numbers of 6.4.a.a) or p * (numbers of 6.6.a.a) are among them.
"""
import json
import sys
from fractions import Fraction

import numpy as np
import sympy as sp
import cypari

sys.path.insert(0, __file__.rsplit("/mining/", 1)[0])
from route import count                                          # noqa: E402
from pair_free import s_powers                                   # noqa: E402
from lfun6 import newton                                         # noqa: E402

pari = cypari.pari
x = sp.Symbol("x")


def t_all(F, E=0):
    q, e = F.q, F.num(E)
    S = s_powers(F)
    idx = F.sub(np.full(q, e, dtype=np.int64), np.arange(q, dtype=np.int64))
    S2, S4 = int(S[2][e]), int(S[4][e])
    S6 = int(np.dot(S[4].astype(object), S[2][idx].astype(object)))
    S8 = int(np.dot(S[4].astype(object), S[4][idx].astype(object)))
    z = q - 1 if e == 0 else -1
    t2 = -S2 + z
    t4 = -S4 - 3 * q * t2 - 3 + 2 * q * z
    t6 = -S6 - 5 * q * t4 - 5 - 9 * q * q * t2 - 9 * q + 5 * q * q * z
    t8 = -S8 - 7 * q * t6 - 7 - 20 * q * q * t4 - 20 * q - 28 * q ** 3 * t2 - 28 * q * q + 14 * q ** 3 * z
    return {4: t4, 6: t6, 8: t8}


if __name__ == "__main__":
    pari("mf4 = mfinit([6,4],0); f4 = mfeigenbasis(mf4)[1]; mf6 = mfinit([6,6],0); f6 = mfeigenbasis(mf6)[1]; mf8 = mfinit([8,4],0); f8 = mfeigenbasis(mf8)[1]")
    out = {}
    for p, K in ((5, 9), (7, 8), (11, 6)):
        sums = {n: [] for n in (4, 6, 8)}
        for k in range(1, K + 1):
            t = t_all(count.Field(p, k))
            for n in sums:
                sums[n].append(t[n])
        a4, a6, a8 = int(pari(f"mfcoef(f4,{p})")), int(pari(f"mfcoef(f6,{p})")), int(pari(f"mfcoef(f8,{p})"))
        for n in (4, 6, 8):
            e = newton(sums[n])
            deg = max(k for k in range(len(e)) if e[k] != 0)
            poly = sp.factor(sum((-1) ** k * e[k] * x ** (deg - k) for k in range(deg + 1)))
            note = ""
            if n == 6:
                note = f"   p*6.4.a.a would give x^2 - {p * a4}x + {p ** 5}"
            if n == 8:
                note = f"   p*6.6.a.a would give x^2 - {p * a6}x + {p ** 7}"
            if n == 4:
                note = f"   8.4.a.a would give x^2 - {a8}x + {p ** 3}"
            print(f"p = {p}, {n}D, E = 0: degree {deg} of {K} sums: {poly}{note}", flush=True)
            out[f"{p},{n}"] = {"degree": deg, "sums": K, "equation": str(poly), "expected": note.strip()}
    json.dump(out, open(__file__.replace(".py", ".json"), "w"), indent=1)
