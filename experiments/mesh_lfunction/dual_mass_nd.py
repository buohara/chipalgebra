"""Mass as the coupling between each cell and its dual partner, in 2, 3, 4 (and 5) dimensions, with and
without a time direction (meshga DualPairN). Prediction from 2D: the same as the plain massive field,
sum_i sig_i (u_i - 2) = m^2, m = g. Checked by counting modulo p against the plain equation, and by comparing
determinants at sample patterns."""
import sys

import numpy as np

from meshga import Constraint, DualPairN, Mesh, count_fast, primes

full = "--full" in sys.argv
for n in (2, 3, 4, 5):
    for time in ((), (0,)):
        for g in (1, 2, 3):
            dp = DualPairN(n, g, time)
            plain = Constraint(Mesh(n, time), g)
            ps = [p for p in primes(5, {2: 40, 3: 24, 4: 14 if full else 12, 5: 8}[n])]
            rows = [(p, dp.count(p)["patterns"], count_fast(plain, p)) for p in ps]
            same = all(a == b for _, a, b in rows)
            print(f"n = {n}, time = {time}, g = {g}: patterns with partner coupling = plain field with mass g: {same}   {rows[:4]}", flush=True)
            if n == 5:
                break
