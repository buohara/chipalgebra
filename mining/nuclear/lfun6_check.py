"""Third stage: the functional equation of the candidate found by lfun6_solve.py, controls, and the centre.
Run time: about 1 minute.  Writes lfun6.json.

lfun6_solve.py finds that (odd part) x (1 + 16T) at 2 satisfies the functional equation with conductor 45 * 2^7 and
sign -1 (and the same with a further factor 1 +- 8T and one more power of 2). A factor Q(T) can be moved in and
out of an L-function with s <-> 6 - s only if its numbers come in pairs x, 64/x. The number -16 pairs with -4, so
the factor at 2 is 1 / (1 + 4T) and the conductor is 45 * 2^7 / 4 = 1440.
"""
import json
import numpy as np
import lfun6
from lfun6 import pari, coefficients, check, VGA

pari.allocatemem(4 * 10 ** 9)
pari("default(realprecision, 38)")
tr = np.load(__file__.replace("_check.py", "_traces.npy"))
small = {int(p): f for p, f in json.load(open(__file__.replace("_check.py", "_factors.json"))).items()}
B = int(tr[-1, 0])
factors = {int(p): [1, -int(a)] for p, a in tr}
factors.update(small)
factors[3] = [1, 0, -81]
factors[5] = [1, 65, 875, -78125]
out = {"piece": "four numbers of size p^(5/2) at the band edge E = 12 of the 6D free field", "coefficients_to": B,
       "gamma": "Gamma_C(s) Gamma_C(s-1), s <-> 6 - s", "factor_3": factors[3], "factor_5": factors[5], "tests": []}
best = None
for two, N, eps, name in (([1, 4], 1440, -1, "candidate"), ([1, 4], 1440, 1, "other sign"), ([1], 1440, -1, "no factor at 2"),
                          ([1, -4], 1440, -1, "factor 1 - 4T"), ([1, 4], 720, -1, "conductor / 2"), ([1, 4], 2880, -1, "conductor x 2"),
                          ([1, 4], 480, -1, "conductor / 3"), ([1, 4], 4320, -1, "conductor x 3"), ([1, 4], 288, -1, "conductor / 5"),
                          ([1, 4], 7200, -1, "conductor x 5"), ([1, 4], 10080, -1, "conductor x 7")):
    f = dict(factors)
    f[2] = two
    an = coefficients(B, f)
    bits = check(an, N, eps)
    print(f"{name:16s} factor at 2 {two}, N = {N}, sign {eps:+d}: lfuncheckfeq = {bits}", flush=True)
    out["tests"].append({"name": name, "factor_2": two, "N": N, "sign": eps, "bits": bits})
    if name == "candidate":
        vals = [str(pari("lfun(L,3)"))] + [str(pari(f"lfun(L,3,{d})")) for d in (1, 2, 3)]
        out.update({"N": N, "N_factored": "2^5 * 3^2 * 5", "sign": eps, "factor_2": two, "bits": bits, "centre_values_L_L'_L''_L'''": vals,
                    "L2": str(pari("lfun(L,2)")), "L4": str(pari("lfun(L,4)")), "a_n": [int(x) for x in an[1:31]]})
        print("   L(3), L'(3), L''(3), L'''(3) =", vals)
        print("   L(2) =", out["L2"], " L(4) =", out["L4"])
    json.dump(out, open(__file__.replace("_check.py", ".json"), "w"), indent=1)
