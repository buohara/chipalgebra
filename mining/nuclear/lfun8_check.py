"""Fourth stage of lfun8.py: the functional equation of the candidate of lfun8_two.py, controls, the centre.
Run time: about 2 minutes.  Writes lfun8.json.     Usage: python3 lfun8_check.py B

Candidate: factor 1/(1 - 8T)^2 at 2, conductor 315 * 2^5 = 10080 = 2^5 * 3^2 * 5 * 7, sign -.
"""
import json
import sys

import numpy as np

import lfun8
from lfun8 import pari, coefficients, check, load
from lfun8_solve import bad_factors

B = int(sys.argv[1])
pari.allocatemem(6 * 10 ** 9)
pari("default(realprecision, 19)")
factors, bad = load(B)
bf = bad_factors()
factors.update(bf)
out = {"piece": "six numbers of size p^(7/2) at the band edge E = 16 of the 8D free field", "coefficients_to": B,
       "gamma": "Gamma_C(s) Gamma_C(s-1) Gamma_C(s-2), s <-> 8 - s", "factor_3": bf[3], "factor_5": bf[5], "factor_7": bf[7],
       "precision_digits": 19, "tests": []}
Q = [1, -16, 64]
for two, N, eps, name in ((Q, 10080, -1, "candidate"), (Q, 10080, 1, "other sign"), ([1], 10080, -1, "no factor at 2"),
                          ([1, -8], 10080, -1, "factor 1 - 8T once"), ([1, 16, 64], 10080, -1, "factor (1 + 8T)^2"),
                          (Q, 5040, -1, "conductor / 2"), (Q, 20160, -1, "conductor x 2"), (Q, 3360, -1, "conductor / 3"),
                          (Q, 30240, -1, "conductor x 3"), (Q, 2016, -1, "conductor / 5"), (Q, 1440, -1, "conductor / 7")):
    f = dict(factors)
    f[2] = two
    an = coefficients(B, f)
    bits = check(an, N, eps)
    print(f"{name:20s} factor at 2 {two}, N = {N}, sign {eps:+d}: lfuncheckfeq = {bits}", flush=True)
    out["tests"].append({"name": name, "factor_2": two, "N": N, "sign": eps, "bits": bits})
    if name == "candidate":
        out.update({"N": N, "N_factored": "2^5 * 3^2 * 5 * 7", "sign": eps, "factor_2": two, "bits": bits,
                    "L4": str(pari("lfun(L,4)")), "L'4": str(pari("lfun(L,4,1)")), "L''4": str(pari("lfun(L,4,2)")),
                    "L'''4": str(pari("lfun(L,4,3)")), "L3": str(pari("lfun(L,3)")), "L5": str(pari("lfun(L,5)")),
                    "a_n": [int(x) for x in an[1:31]]})
        print("   L(4), L'(4), L''(4), L'''(4) =", out["L4"], out["L'4"], out["L''4"], out["L'''4"])
        print("   L(3) =", out["L3"], " L(5) =", out["L5"], flush=True)
    json.dump(out, open(f"{lfun8.HERE}/lfun8.json", "w"), indent=1)
