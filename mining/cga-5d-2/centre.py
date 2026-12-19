"""The centre of the free 5D cards: conductor, sign of the mirror symmetry and order of the zero at s = 5/2.

Usage: python3 centre.py P [frac] M [M ...]     (P = the bound of the table cache/ap_P.npz; writes centre/M.json)
Run time: 2 to 60 seconds per M.

For odd M the prime 2 is good with the factor of two.py. The conductor predicted is the product over odd p of
p^(number of special values that M meets modulo p to an odd power). Each case is tested with both signs and both
Gamma factors. Controls: one prime of the conductor removed, one good prime added, the plain rule without the
even-power exception, and the other sign of the number given back at an even-power prime.
"""
import json
import os
import sys
import time
from fractions import Fraction

import lfun5
import lib5

pari = lfun5.pari
PASS = 40
OUT = os.path.join(lib5.HERE, "centre")


def best(an, N, vgas=("A", "B")):
    res = []
    for vga in vgas:
        for eps in (1, -1):
            b = lfun5.check(an, N, eps, vga)
            res.append((b if b is not None else -999, eps, vga))
    return max(res)


def run(M, tab, B, two=None, exp2=0, open_prime=2):
    t0 = time.time()
    M = Fraction(M)
    L = lfun5.Lfun(M, B, tab)
    L.N *= open_prime ** exp2
    odd = M.numerator % 2 == 1 and M.denominator % 2 == 1
    rep = None
    if open_prime != 2:                                      # the open prime is in the denominator; 2 is good
        rep, two = {open_prime: two}, lfun5.TWO_ODD
    elif odd and two is None:
        two = lfun5.TWO_ODD
    an = L.an(two=two, replace=rep)
    res = {"M": str(M), "B": B, "N": L.N, "N_factored": str(pari(f"factor({L.N})")).replace("Mat", ""),
           "need": lfun5.cost(L.N), "even_power": {str(p): v for p, v in L.notes.items()},
           "factor_3": L.fac.get(3), "factor_5": L.fac.get(5), "factor_2": two,
           "open_prime": open_prime, "factor_open": (rep or {}).get(open_prime, two), "exp_open": exp2}
    D = (M * M - 4) * (M * M - 36) * (M * M - 100)
    light = res["need"] > 30000                              # large conductor: the Gamma factor of the rule only, fewer controls
    res["light"] = light
    bits, eps, vga = best(an, L.N, ("A" if D > 0 else "B",) if light else ("A", "B"))
    res.update({"bits": bits, "sign": eps, "gamma": vga, "established": bits >= PASS})
    if 25 <= bits < PASS:                                   # near the limit of 19 digits: test again at 38 digits
        pari("default(realprecision, 38)")
        b38 = lfun5.check(an, L.N, eps, vga)
        pari("default(realprecision, 19)")
        res["bits_at_38_digits"] = b38
        res["established"] = b38 is not None and b38 >= 60
    if res["established"]:
        ctl = {}
        if not light:
            for p in [int(x) for x in pari(f"factor({L.N})[,1]")]:
                ctl[f"/{p}"] = best(an, L.N // p, (vga,))[0]
            g = next(q for q in lib5.primes(7, 100) if L.N % q and not lib5.met(M, q) and M.denominator % q)
            ctl[f"x{g}"] = best(an, L.N * g, (vga,))[0]
            ctl["other_gamma"] = best(an, L.N, tuple(v for v in ("A", "B") if v != vga))[0]
        if L.notes:
            L0 = lfun5.Lfun(M, B, tab, even_rule=False)
            ctl["plain_rule"] = best(L0.an(two=two, replace=rep), L0.N * open_prime ** exp2, (vga,))[0]
            for p, note in L.notes.items():
                c = lib5.polmul(L0.fac[p], [1, note["fifth"] * p * p])
                ctl[f"other_fifth_{p}"] = best(L.an(two=two, replace={**(rep or {}), p: c}), L.N, (vga,))[0]
        res["controls"] = ctl
        res["controls_fail"] = all(v < PASS // 2 for v in ctl.values() if v != -999)        # -999: not testable with the coefficients at hand
        lfun5.check(an, L.N, eps, vga)
        vals = [float(pari(f"lfun(L,5/2,{d})")) if d else float(pari("lfun(L,5/2)")) for d in range(4)]
        res["centre"] = vals
        res["order"] = next((d for d in range(4) if abs(vals[d]) > 1e-9), None)
        res["L3"] = float(pari("lfun(L,3)"))
        res["L2"] = float(pari("lfun(L,2)"))
        res["L4"] = float(pari("lfun(L,4)"))
    res["seconds"] = round(time.time() - t0, 1)
    os.makedirs(OUT, exist_ok=True)
    json.dump(res, open(os.path.join(OUT, f"{str(M).replace('/', '_')}.json"), "w"), indent=1)
    return res


if __name__ == "__main__":
    P = int(sys.argv[1])
    frac = "frac" in sys.argv
    tab = lfun5.load(P, frac)
    for M in [Fraction(x) for x in sys.argv[2:] if x != "frac"]:
        r = run(M, tab, P - 1)
        print(json.dumps(r), flush=True)
