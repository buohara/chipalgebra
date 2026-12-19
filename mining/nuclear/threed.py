"""The 3D band edge: a prediction from the 4D result, then its check.  Run time: about 1 minute.

Prediction (written before the check, from G_4(8) = 3 L(6.4.a.a, 2) / pi^2): the 3D threshold 1 / V = G_3(6) is a
simple multiple of a critical value of the piece that the free 3D field has at its band edge M = 6.
Step 1 finds that piece by counting: t_3(6; p) = S_3(6) - 2 p s(6) - 2 for the primes below 200, matched against
the forms of weight 3 and small level. Step 2 looks for the relation with G_3(6) (Watson's integral over 6).
"""
import json
import sys

import numpy as np
import scipy.fft
import sympy as sp
import cypari

sys.path.insert(0, __file__.rsplit("/mining/", 1)[0])
from route import count                                          # noqa: E402

pari = cypari.pari
pari.allocatemem(2 * 10 ** 9)
pari("default(realprecision, 50)")
LD = np.longdouble


def t3(p, M):
    F = count.Field(p, 1)
    s = (F.c - 1).astype(LD)
    S3 = np.rint(scipy.fft.ifft(scipy.fft.fft(s) ** 3).real).astype(np.int64)
    m = M % p
    return int(S3[m]) - 2 * p * int(F.c[m] - 1) - 2


if __name__ == "__main__":
    primes = [int(p) for p in sp.primerange(5, 200)]
    tr = {p: t3(p, 6) for p in primes}
    print("t_3(6; p):", tr)
    G3 = json.load(open(__file__.replace("threed.py", "green.json")))["3"]
    pari(f"G = {G3}")
    hits = []
    for N in (8, 12, 16, 24, 32, 36, 48, 72, 96, 144):
        for D in (-3, -4, -8, -24):
            if N % abs(D):
                continue
            try:
                pari(f"mf = mfinit([{N}, 3, {D}], 1); B = mfeigenbasis(mf)")
            except Exception:
                continue
            for i in range(1, int(pari("#B")) + 1):
                if int(pari(f"poldegree(mfparams(B[{i}])[4])")) != 1:
                    continue
                co = pari(f"mfcoefs(B[{i}], 200)")
                for name, twist in (("1", lambda p: 1), ("(-1/p)", lambda p: int(sp.legendre_symbol(-1, p))),
                                    ("(2/p)", lambda p: int(sp.legendre_symbol(2, p))), ("(-2/p)", lambda p: int(sp.legendre_symbol(-2, p))),
                                    ("(3/p)", lambda p: int(sp.legendre_symbol(3, p))), ("(-3/p)", lambda p: int(sp.legendre_symbol(-3, p))),
                                    ("(6/p)", lambda p: int(sp.legendre_symbol(6, p))), ("(-6/p)", lambda p: int(sp.legendre_symbol(-6, p)))):
                    diffs = {p: tr[p] - twist(p) * int(co[p]) for p in primes}
                    kinds = {(d, ) for d in diffs.values()}
                    # the difference should be one more number: eps p or eps
                    okp = sum(1 for p in primes if abs(diffs[p]) == p)
                    ok1 = sum(1 for p in primes if abs(diffs[p]) == 1)
                    ok0 = sum(1 for p in primes if diffs[p] == 0)
                    if max(okp, ok1, ok0) >= len(primes) - 2:
                        hits.append((N, D, i, name, okp, ok1, ok0, len(primes)))
                        print(f"level {N} character {D} form {i} twist {name}: difference = +-p at {okp}, +-1 at {ok1}, 0 at {ok0} of {len(primes)} primes")
                        print("    signs of the difference:", {p: diffs[p] // p if abs(diffs[p]) == p else diffs[p] for p in primes[:14]})
                        pari(f"L = lfunmf(mf, B[{i}]); L1 = lfun(L, 1); L2 = lfun(L, 2)")
                        print("    L(1) =", pari("L1"), " L(2) =", pari("L2"))
                        for a in range(-3, 4):
                            for Ln in ("L1", "L2"):
                                for sq in ("1", "sqrt(2)", "sqrt(3)", "sqrt(6)"):
                                    v = pari(f"lindep([G, {Ln} * Pi^{a} * {sq}], 30)")
                                    if len(v) == 2 and max(abs(int(c)) for c in v) < 10 ** 5:
                                        print(f"    relation: {int(v[0])} G + {int(v[1])} {Ln} pi^{a} {sq} = 0")
    json.dump({"t3": tr, "hits": hits}, open(__file__.replace(".py", ".json"), "w"))
