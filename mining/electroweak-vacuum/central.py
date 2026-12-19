"""Task 4, check of the rank: the central value L(2) for sign +, by a direct sum that needs no PARI L-function code.

Usage: python3 central.py                   every sign + M (needs feq.json and cache/; writes central.json)
       python3 central.py --pari 39         every term in PARI at 38 digits, for the M listed (writes central_pari.json)
Run time: about 3 minutes; with --pari about 90 seconds for M = 39 alone.

With the completed function Lambda(s) = N^(s/2) Gamma_C(s-1) Gamma_C(s) L(s) = sign x Lambda(4 - s) and sign = +1,
splitting the Mellin integral of the theta series at t = 1 gives

    L(2) = (16 pi^2 / sqrt N) sum over n of (a_n / n) K_2(4 pi sqrt(n) / N^(1/4)),

K_2 the Bessel function. (Inverse Mellin transform of Gamma(s-1) Gamma(s) is 2 y^(-1/2) K_1(2 sqrt y), and the
integral of u^2 K_1(a u) from x to infinity is x^2 K_2(a x) / a.) The terms fall off as exp(-4 pi sqrt(n) / N^(1/4)),
so the 345000 cached coefficients give L(2) to at least 28 digits for every conductor below 10^8.
The terms with 4 pi sqrt(n) / N^(1/4) <= 30 are summed in PARI at 38 digits. The later terms are below 10^-9 and
are summed in extended precision (19 digits) with the series of K_2 at large argument, which keeps the total good to
about 10^-27. Check: the sum agrees with PARI's lfun (19 digits) at every sign + M.
A value below 10^-25 is recorded as a zero; with sign + the order of vanishing is then at least 2.
"""
import json
import os
import sys

import cypari
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import feq  # noqa: E402
import tp_table  # noqa: E402

pari = cypari.pari
LD = np.longdouble


def k2_large(x):
    """K_2(x) for x >= 30 in extended precision: sqrt(pi / 2x) exp(-x) (1 + 15/(8x) + 15 x 7 / (2 (8x)^2) + ...)"""
    x = np.asarray(x, dtype=LD)
    term, total = np.ones_like(x), np.ones_like(x)
    for k in range(1, 31):
        term = term * (16 - (2 * k - 1) ** 2) / (8 * k * x)
        total = total + term
    return np.sqrt(LD("3.14159265358979323846264338327950288") / (2 * x)) * np.exp(-x) * total


if __name__ == "__main__":
    pari.allocatemem(2 * 10 ** 9)
    pari.default("realprecision", 38)
    ps, table = tp_table.load()
    B = int(ps[-1])
    t2 = feq.e2_table(int(B ** 0.5) + 2)
    rows = json.load(open(os.path.join(HERE, "feq.json")))
    out, agree, tries = [], 0, 0
    print("  M   conductor   terms    last term     L(2) by the direct sum                     PARI lfun (19 digits)")
    allpari = "--pari" in sys.argv
    only = [int(a) for a in sys.argv[1:] if a.isdigit()]
    for r in rows:
        if not r.get("established") or r["sign"] != 1 or (only and r["M"] not in only):
            continue
        M, N = r["M"], r["conductor"]
        an = feq.Coefficients(M, B, ps, table, t2).full(r["factor_at_2"])
        terms = min(B, int((90 * N ** 0.25 / (4 * 3.14159265)) ** 2) + 10)        # exp(-90) = 10^-39
        c = 4 * np.pi / N ** 0.25
        n0 = terms if allpari else min(terms, int((30 / c) ** 2) + 1)             # PARI up to here
        pari(f"an={[int(x) for x in an[1:n0 + 1]]}")
        pari(f"c=4*Pi/sqrtn({N},4)")
        head = pari(f"sum(n=1,{n0},an[n]/n*besselk(2,c*sqrt(n)))")
        n = np.arange(n0 + 1, terms + 1)
        cL = 4 * LD("3.14159265358979323846264338327950288") / LD(N) ** LD(0.25)
        tail_terms = an[n0 + 1:terms + 1].astype(LD) / n.astype(LD) * k2_large(cL * np.sqrt(n.astype(LD))) if len(n) else np.zeros(0, dtype=LD)
        tail = tail_terms.sum()
        tail_text = f"+({np.format_float_scientific(tail, precision=20)})" if len(n) else ""
        val = pari(f"16*Pi^2/sqrt({N})*(({head}){tail_text})")
        last = float(abs(tail_terms[-1]) * 16 * np.pi ** 2 / N ** 0.5) if len(n) else float(pari(f"abs(an[{terms}])/{terms}*besselk(2,c*sqrt({terms}))*16*Pi^2/sqrt({N})"))
        zero = abs(float(val)) < 1e-25
        tries += 1
        agree += abs(float(val) - r["central"][0]) < 1e-12
        out.append({"M": M, "conductor": N, "terms": terms, "last_term": last, "L2": str(val), "zero": zero})
        print(f"  {M:2d}  {N:10d}  {terms:6d}   {last:.1e}      {str(val):42s} {r['central'][0]:.15f}{'   ZERO' if zero else ''}", flush=True)
    print(f"\ndirect sum agrees with PARI to 12 digits: {agree} of {tries}")
    print("L(2) = 0 to 25 digits with sign +:", [o["M"] for o in out if o["zero"]])
    json.dump(out, open(os.path.join(HERE, "central_pari.json" if allpari or only else "central.json"), "w"), indent=1)
