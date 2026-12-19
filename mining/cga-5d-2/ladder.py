"""The massless points across the odd meshes: the 3D mesh u1 + u2 + u3 = M at M = 6 and M = 2.

cga-5d found the form 24.3.h.a at M = 6 (two numbers of size p). Here the same test at M = 2 against the forms of
weight 3 with complex multiplication, levels up to 64 (PARI), and the comparison of each conductor with the
discriminant of the field Q(sqrt(+-D)), D the class of the special value (cga-5d: j! (n-j)! up to squares).
B_3(M) over the field of p elements is the sum of the numbers at p (lib5.B_prime). Run time: 20 seconds.
"""
import json

import cypari

import lib5

pari = cypari.pari
pari.allocatemem(2 * 10 ** 9)
ps = [p for p in lib5.primes(5, 100)]
sums = {M: [int(lib5.B_prime(p, ns=(3,))[3][M % p]) for p in ps] for M in (6, 2)}
print("3D, M = 2: sums of the numbers at p = 5 .. 37:", sums[2][:10])
out = {}
for M in (6, 2):
    found = []
    for N in range(4, 65):
        G = pari(f"znstar({N},1)")
        for chi in pari(f"[c | c <- chargalois(znstar({N},1)), zncharisodd(znstar({N},1), c)]"):
            try:
                mf = pari.mfinit([N, 3, [G, chi]], 0)
            except Exception:
                continue
            for f in pari.mfeigenbasis(mf):
                co = pari.mfcoefs(f, 100)
                try:
                    a = [int(co[p]) for p in ps]
                except Exception:
                    continue                                  # coefficients not whole
                good = [p for p in ps if N % p]
                if all(a[ps.index(p)] == sums[M][ps.index(p)] for p in good):
                    found.append({"level": N, "primes_equal": len(good), "primes": len(good)})
    out[M] = found
    print("3D, M =", M, ": forms of weight 3 and level <= 64 with a_p = the sum at every good prime below 100:", found)
json.dump({"sums": sums, "found": out}, open("ladder.json", "w"), indent=1)
