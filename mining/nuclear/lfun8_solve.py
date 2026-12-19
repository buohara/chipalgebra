"""Second stage of lfun8.py: the factor and the power of 2 from the functional equation.  Run time: 2 to 5 minutes.

Odd bad primes, from `lfun8.py B bad` with the number p^3 taken out:
  3:  (1 - 27T)(1 + 27T)(1 + 52T + 2187T^2)                                       degree 4
  5:  (1 - 125T)(1 + 108T - 64850T^2 + 8437500T^3 + 5^14 T^4)                      degree 5
  7:  (1 + 343T)(1 - 168T - 811538T^2 - 138355224T^3 + 7^14 T^4)                   degree 5
so the conductor away from 2 is expected to be 3^2 * 5 * 7 = 315. Other values are tried as controls.
"""
import json
import sys
import time

import numpy as np
import sympy as sp

import lfun8
from lfun8 import pari, coefficients, theta_solver, load

T = sp.Symbol("T")
BAD = {3: (1 - 729 * T ** 2) * (1 + 52 * T + 2187 * T ** 2),
       5: (1 - 125 * T) * (1 + 108 * T - 64850 * T ** 2 + 8437500 * T ** 3 + 5 ** 14 * T ** 4),
       7: (1 + 343 * T) * (1 - 168 * T - 811538 * T ** 2 - 138355224 * T ** 3 + 7 ** 14 * T ** 4)}


def bad_factors():
    return {p: [int(c) for c in reversed(sp.Poly(sp.expand(f), T).all_coeffs())] for p, f in BAD.items()}


if __name__ == "__main__":
    B = int(sys.argv[1])
    t0 = time.time()
    pari.allocatemem(6 * 10 ** 9)
    pari("default(realprecision, 38)")
    factors, bad = load(B)
    factors.update(bad_factors())
    an_odd = coefficients(B, factors)
    print("coefficients to", B, " a_3, a_5, a_7, a_11 =", an_odd[3], an_odd[5], an_odd[7], an_odd[11], flush=True)
    out = {}
    for N0 in [int(x) for x in sys.argv[2:]] or [315]:
        rows = theta_solver(an_odd, N0, B)
        short = [r[1] for r in rows if r[0] is None]
        rows = sorted([r for r in rows if r[0] is not None], key=lambda r: r[0])
        out[str(N0)] = rows[:6]
        print(f"N0 = {N0}: powers of 2 out of reach: {short}", round(time.time() - t0), "s")
        for r in rows[:6]:
            print(f"    residual {r[0]:.1e}  2^{r[1]}  sign {r[2]:+d}  b = {r[3]}", flush=True)
        json.dump(out, open(f"{lfun8.HERE}/lfun8_solve.json", "w"), indent=1)
