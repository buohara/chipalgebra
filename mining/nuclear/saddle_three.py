"""Three-term search at the 4D saddle M = 4: the two unmatched numbers there against the form 12.4.a.a.
Run time: 20 seconds.
    rho = density of states at M = 4 = 0.0568750762143...   (unmatched, section 4)
    P_1 = integral_0^oo exp(-4t) I0(2t)^3 K0(2t) dt         (no two-term relation, saddle_parity.py)
Search: whole numbers (c1, c2, c3), each below 1000, with c1 X + c2 Y pi^a + c3 Z pi^b = 0 to 22 digits, for the
triples made of rho, P_1, L(1), L(2), L(3) and 1.
"""
import json
from itertools import combinations

import mpmath as mp
import cypari

from saddle_parity import P

mp.mp.dps = 30
pari = cypari.pari
pari.allocatemem(10 ** 9)
pari("default(realprecision, 38)")
pari("mf = mfinit([12, 4, 1], 1); L = lfunmf(mf, mfeigenbasis(mf)[1])")
vals = {"rho": mp.mpf("0.05687507621430339415148"), "P_1": P(4, 4, 1), "L(1)": mp.mpf(str(pari("real(lfun(L,1))"))),
        "L(2)": mp.mpf(str(pari("real(lfun(L,2))"))), "one": mp.mpf(1)}
print({k: mp.nstr(v, 22) for k, v in vals.items()})
mp.mp.dps = 22
hits, tried = [], 0
for x, y, z in combinations(vals, 3):
    if "rho" not in (x, y, z) and "P_1" not in (x, y, z):
        continue
    for a in range(-4, 5):
        for b in range(-4, 5):
            tried += 1
            v = mp.pslq([vals[x], vals[y] * mp.pi ** a, vals[z] * mp.pi ** b], maxcoeff=1000, maxsteps=10000)
            if v is not None and all(c != 0 for c in v):
                hits.append([x, y, a, z, b, [int(c) for c in v]])
                print(f"{v[0]} {x} + {v[1]} pi^{a} {y} + {v[2]} pi^{b} {z} = 0")
print("tried", tried, "three-term searches; hits", len(hits))
json.dump({"tried": tried, "hits": hits}, open(__file__.replace(".py", ".json"), "w"), indent=1)
