"""The 3D mesh at its saddle M = 2: the piece there, and the Green function against its values.
Also a wider search for the one 4D value that was not matched, rho_4(4).  Run time: about 1 minute.

R_3 and rho_3 come from the plane functions of saddles.py by one integral over the third direction,
    R_3(M) = (1/pi) integral_0^pi R_2(M - 2 cos t) dt,     rho_3(M) = (1/pi) integral_0^pi rho_2(M - 2 cos t) dt.
Check: R_3(6) equals Watson's integral over 6.
"""
import json
import sys

import mpmath as mp
import sympy as sp
import cypari

from saddles import R2, rho2
from threed import t3

mp.mp.dps = 40
pari = cypari.pari
pari.allocatemem(2 * 10 ** 9)
pari("default(realprecision, 50)")


def breaks(M):
    pts = {mp.mpf(0), mp.pi}
    for v in (0, 4, -4):
        c = (M - v) / mp.mpf(2)
        if -1 < c < 1:
            pts.add(mp.acos(c))
    return sorted(pts)


def R3(M):
    return mp.quad(lambda t: R2(M - 2 * mp.cos(t)), breaks(M)) / mp.pi


def rho3(M):
    return mp.quad(lambda t: rho2(M - 2 * mp.cos(t)), breaks(M)) / mp.pi


if __name__ == "__main__":
    G3 = mp.mpf(json.load(open(__file__.replace("special3d.py", "green.json")))["3"])
    print("R_3(6) - Watson/6 =", mp.nstr(R3(6) - G3, 5))
    vals = {"R3(2)": R3(2), "rho3(2)": rho3(2), "rho3(0)": rho3(0)}
    for k, v in vals.items():
        print(k, "=", mp.nstr(v, 32))
    primes = [int(p) for p in sp.primerange(5, 200)]
    tr = {p: t3(p, 2) for p in primes}
    print("t_3(2; p):", tr)
    twists = {"1": 1, "(-1/p)": -1, "(2/p)": 2, "(-2/p)": -2, "(3/p)": 3, "(-3/p)": -3, "(6/p)": 6, "(-6/p)": -6}
    for N in (8, 12, 16, 24, 32, 36, 48, 64, 72, 96, 144):
        for D in (-3, -4, -8, -24):
            if N % abs(D):
                continue
            pari(f"mf = mfinit([{N}, 3, {D}], 1); B = mfeigenbasis(mf)")
            for i in range(1, int(pari("#B")) + 1):
                if int(pari(f"poldegree(mfparams(B[{i}])[4])")) != 1:
                    continue
                co = pari(f"mfcoefs(B[{i}], 200)")
                for name, d in twists.items():
                    tw = (lambda p: 1) if d == 1 else (lambda p, d=d: int(sp.legendre_symbol(d, p)))
                    diffs = {p: tr[p] - tw(p) * int(co[p]) for p in primes}
                    okp = sum(1 for p in primes if abs(diffs[p]) == p)
                    ok0 = sum(1 for p in primes if diffs[p] == 0)
                    if max(okp, ok0) >= len(primes) - 2:
                        print(f"level {N} character {D} form {i} twist {name}: difference 0 at {ok0}, +-p at {okp} of {len(primes)};"
                              f" a_5, a_7, a_11, a_13, a_17 = {[int(co[p]) for p in (5, 7, 11, 13, 17)]}")
                        if okp:
                            print("    sign of the extra number:", {p: diffs[p] // p for p in primes[:16]})
                        pari(f"L = lfunmf(mf, B[{i}]); L1 = lfun(L, 1); L2 = lfun(L, 2)")
                        for vname, v in vals.items():
                            pari(f"x = {mp.nstr(v, 36)}")
                            for a in range(-3, 4):
                                for Ln in ("L1", "L2"):
                                    for sq in ("1", "sqrt(2)", "sqrt(3)", "sqrt(6)"):
                                        w = pari(f"lindep([x, {Ln} * Pi^{a} * {sq}], 28)")
                                        if len(w) == 2 and max(abs(int(c)) for c in w) < 10 ** 4:
                                            print(f"    {vname}: {int(w[0])} x + {int(w[1])} {Ln} pi^{a} {sq} = 0")
    # the unmatched 4D value
    v4 = json.load(open(__file__.replace("special3d.py", "saddles.json")))
    pari(f"x = {v4['rho4']}")
    pari("mf = mfinit([12, 4], 1); f = mfeigenbasis(mf)[1]; L = lfunmf(mf, f); L1 = lfun(L, 1); L2 = lfun(L, 2)")
    extra = {"Catalan": "Catalan", "zeta(3)": "zeta(3)", "1": "1", "log(2)": "log(2)", "sqrt(3)": "sqrt(3)", "log(3)": "log(3)"}
    n = 0
    for a in range(-4, 3):
        for name, e in extra.items():
            for b in range(-4, 3):
                for Ln in ("L1", "L2"):
                    n += 1
                    w = pari(f"lindep([x, {Ln} * Pi^{a}, {e} * Pi^{b}], 28)")
                    if len(w) == 3 and max(abs(int(c)) for c in w) < 500 and int(w[0]) != 0:
                        print(f"rho_4(4): {w} with {Ln} pi^{a} and {name} pi^{b}")
    print("rho_4(4): three-term searches tried:", n)
