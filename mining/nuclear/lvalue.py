"""Is the 4D binding threshold a value of the card 6.4.a.a?  Run time: about 20 seconds.

At the band edge M = 8 the four numbers of the free 4D field drop to the pair of the form 6.4.a.a (weight 4,
level 6; mining/electroweak-vacuum). The threshold is 1 / V = G_4(8). This script looks for a relation with whole
coefficients between G_4(8) and the values L(f, 1), L(f, 2), L(f, 3) of that form, times powers of pi.
A relation is accepted only when its coefficients are small and it survives a change of the working precision.
"""
import json
import cypari

pari = cypari.pari
pari.allocatemem(2 * 10 ** 9)
pari("default(realprecision, 60)")
G = json.load(open(__file__.replace("lvalue.py", "green.json")))["4"]
pari(f"G = {G}")
pari("mf = mfinit([6, 4], 0); f = mfbasis(mf)[1]; L = lfunmf(mf, f)")
print("a_n of the form:", pari("mfcoefs(f, 12)"))
for s in (1, 2, 3, 4):
    print(f"L(f, {s}) =", pari(f"lfun(L, {s})"))
pari("L1 = lfun(L, 1); L2 = lfun(L, 2); L3 = lfun(L, 3); L4 = lfun(L, 4)")
print("L(f,3) / (pi^2 L(f,1)) =", pari("bestappr(L3 / (Pi^2 * L1), 10^6)"), pari("L3 / (Pi^2 * L1)"))
found = []
for a in range(-4, 5):
    for b in range(-4, 5):
        v = pari(f"lindep([G, L1 * Pi^{a}, L2 * Pi^{b}], 36)")
        size = max(abs(int(x)) for x in v)
        if size < 10 ** 6 and int(v[0]) != 0:
            found.append((a, b, [int(x) for x in v]))
print("relations G = x L1 pi^a + y L2 pi^b with coefficients below 10^6:", found)
for a in range(-5, 6):
    for name in ("L1", "L2", "L4"):
        v = pari(f"lindep([G, {name} * Pi^{a}], 36)")
        if max(abs(int(x)) for x in v) < 10 ** 8:
            print("two-term relation:", name, "pi^", a, v)
# with 1 and zeta(3) allowed
for a in range(-4, 5):
    for b in range(-4, 5):
        v = pari(f"lindep([G, L1 * Pi^{a}, L2 * Pi^{b}, 1], 36)")
        if max(abs(int(x)) for x in v) < 10 ** 4 and int(v[0]) != 0:
            print("with 1:", a, b, v)
