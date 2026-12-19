"""Second stage of lfun6.py: the factor and the power of 2, the functional equation, and the centre.
Run time: about 2 minutes.  Reads lfun6_traces.npy and lfun6_factors.json.

Odd bad primes, from lfun6.py: at 3 the numbers are 9, -9, -9 and at 5 they are 25, 25 and the roots of
x^2 + 90x + 3125. The number (-1/p) p^2 is taken out (-9 at 3, 25 at 5). That leaves the factors
(1 - 9T)(1 + 9T) at 3 and (1 - 25T)(1 + 90T + 3125T^2) at 5, of degree 2 and 3, so the conductor away from 2 is
expected to be 3^2 * 5 = 45. Other powers of 3 and 5 are tried as controls.
"""
import json
import sys
import time

import numpy as np

import lfun6
from lfun6 import pari, coefficients, theta_solver, check, series

if __name__ == "__main__":
    t0 = time.time()
    pari.allocatemem(4 * 10 ** 9)
    pari("default(realprecision, 38)")
    tr = np.load(__file__.replace("_solve.py", "_traces.npy"))
    small = {int(p): f for p, f in json.load(open(__file__.replace("_solve.py", "_factors.json"))).items()}
    B = int(tr[-1, 0])
    factors = {int(p): [1, -int(a)] for p, a in tr}
    factors.update(small)
    factors[3] = [1, 0, -81]
    factors[5] = [1, 65, 875, -78125]                            # (1 - 25T)(1 + 90T + 3125T^2)
    an_odd = coefficients(B, factors)
    print("coefficients to", B, " a_7, a_11, a_13 =", an_odd[7], an_odd[11], an_odd[13], flush=True)
    out = {"B": B, "factor_3": factors[3], "factor_5": factors[5], "solve": {}}
    best = None
    for N0 in (45, 15, 135, 225, 675, 9, 5):
        rows = [r for r in theta_solver(an_odd, N0, B) if r[0] is not None]
        rows.sort(key=lambda r: r[0])
        out["solve"][str(N0)] = rows[:4]
        print(f"N0 = {N0}: best residuals", [(f"{r[0]:.1e}", f"2^{r[1]}", r[2], r[3]) for r in rows[:3]], round(time.time() - t0), "s", flush=True)
        if rows and (best is None or rows[0][0] < best[1][0]):
            best = (N0, rows[0])
        json.dump(out, open(__file__.replace("_solve.py", ".json"), "w"), indent=1)
    print("best:", best)
