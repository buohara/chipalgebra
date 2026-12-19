"""The band centre E = 0 against forms, at every prime 5 <= p < 200.  Run time: 5 seconds.
    4D:  t4(0; p) = p + a_p(8.4.a.a)
    6D:  t6(0; p) = p^2 + p a_p(6.4.a.a) + a_p(g),  g the form of weight 6 and level 24 with a_5, a_7, a_11 = -34, -240, -124
    8D:  t8(0; p) = p^3 + p a_p(6.6.a.a) + (the sum of four further numbers; printed, not tested)
"""
import json
import sys

import sympy as sp
import cypari

sys.path.insert(0, __file__.rsplit("/mining/", 1)[0])
from route import count                                          # noqa: E402
from centre import t_all                                         # noqa: E402

pari = cypari.pari
pari.allocatemem(10 ** 9)
pari("f84 = mfeigenbasis(mfinit([8,4],0))[1]; f64 = mfeigenbasis(mfinit([6,4],0))[1]; f66 = mfeigenbasis(mfinit([6,6],0))[1]; g = mfeigenbasis(mfinit([24,6],0))[3]")
assert [int(pari(f"mfcoef(g,{p})")) for p in (5, 7, 11)] == [-34, -240, -124]
ok4 = ok6 = n = 0
rest = {}
for p in sp.primerange(5, 200):
    t = t_all(count.Field(int(p), 1))
    a84, a64, a66, ag = (int(pari(f"mfcoef({f},{p})")) for f in ("f84", "f64", "f66", "g"))
    n += 1
    ok4 += t[4] == p + a84
    ok6 += t[6] == p * p + p * a64 + ag
    rest[int(p)] = t[8] - p ** 3 - p * a66
print(f"4D centre = p + 8.4.a.a: {ok4} of {n};   6D centre = p^2 + p x 6.4.a.a + (24, weight 6): {ok6} of {n}")
print("a_p of the weight-6 form, p = 2..19:", [int(pari(f"mfcoef(g,{p})")) for p in (2, 3, 5, 7, 11, 13, 17, 19)])
print("8D centre, sum of the four further numbers / p^3.5:", {p: round(v / p ** 3.5, 3) for p, v in list(rest.items())[:10]})
json.dump({"4D": [int(ok4), n], "6D": [int(ok6), n], "8D_rest": rest}, open(__file__.replace(".py", ".json"), "w"), indent=1)
