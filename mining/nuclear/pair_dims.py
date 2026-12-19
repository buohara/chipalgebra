"""The free pair on the mesh of 1, 2 and 3 dimensions: its count twisted by the exchange of the two particles,
against the prediction from the characters of the exchange.  Run time: about 20 seconds.

The pair on the n-dimensional mesh has the equation of the free field in 2n dimensions at M = E. The exchange is
a product of n transpositions in the group S_2n of its step factors. Its characters in the two-row diagrams are
    n = 1:  1, -1          n = 2:  1, -1, 2          n = 3:  1, -1, 3, -3          n = 4:  1, -1, 4, -4, 6
and the count twisted by the exchange (X in the field of p^2 elements, trace of u_1 + .. + u_n equal to E) is
    n = 1:   t2 - 1
    n = 2:  -t4 + p t2 + 1 - 2p
    n = 3:   t6 - p t4 + 3 p^2 t2 - 1 + 3p - 3p^2
with t_k the sum of the k numbers of the k-dimensional free field at E over the field of p elements.
The case n = 4 is in pair_free.py.
"""
import json
import sys

import numpy as np

sys.path.insert(0, __file__.rsplit("/mining/", 1)[0])
from route import count                                          # noqa: E402
from pair_free import s_powers, t_at                             # noqa: E402

if __name__ == "__main__":
    res = {1: [0, 0], 2: [0, 0], 3: [0, 0]}
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        F1, F2 = count.Field(p, 1), count.Field(p, 2)
        v = np.arange(F2.q, dtype=np.int64)
        tr = F2.add(v, F2.pow(v, p))
        S = s_powers(F2, ns=(1, 2, 3))
        for E in range(1, p):
            t = t_at(F1, E)
            sel = tr == E
            direct = {n: int(S[n][sel].astype(object).sum()) for n in (1, 2, 3)}
            pred = {1: t["t2"] - 1, 2: -t["t4"] + p * t["t2"] + 1 - 2 * p,
                    3: t["t6"] - p * t["t4"] + 3 * p * p * t["t2"] - 1 + 3 * p - 3 * p * p}
            for n in res:
                res[n][1] += 1
                res[n][0] += direct[n] == pred[n]
    for n, (a, b) in res.items():
        print(f"pair on the {n}D mesh: exchange-twisted count equals the prediction at {a} of {b} pairs (p, E)")
    # hand case: p = 5, E = 1, n = 1
    json.dump(res, open(__file__.replace(".py", ".json"), "w"))
