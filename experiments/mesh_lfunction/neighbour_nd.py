"""Neighbour coupling (each cell to the dual cells of its kind half a diagonal away, averaged) in 2D and 4D.
Reduced equation: sum_i (u_i - 2) = prod_i (2 + u_i) / 4^n. Field count (meshga) against the reduced equation,
then the counts at many primes, to look for the quarter-turn pattern found in 2D."""
import numpy as np
import cypari

from meshga import NeighbourPairN, primes

pari = cypari.pari
for n, ps in ((2, (5, 7, 11, 13)), (4, (5, 7))):
    nb = NeighbourPairN(n)
    print(f"n = {n}: field count = reduced-equation count:", all(nb.count(p)["patterns"] == nb.count_fast(p) for p in ps), ps)

nb = NeighbourPairN(4)
P = primes(5, 62)
rows = [(p, nb.count_fast(p)) for p in P]
A = np.array([[p ** 3, p ** 2, p, 1] for p, _ in rows], dtype=float)
coef = np.linalg.lstsq(A, np.array([c for _, c in rows], dtype=float), rcond=None)[0]
print("4D counts N_p:", rows)
print("least-squares cubic in p:", np.round(coef, 3))
for p, c in rows:
    print(f"   p = {p:2d} (mod 4 = {p % 4}, mod 8 = {p % 8}):  N_p - p^3 = {c - p ** 3:7d}   N_p - (p^3 - 4p^2) = {c - p ** 3 + 4 * p * p:6d}")

print("pieces: sums over the equation of prod_{i in S} chi(u_i^2 - 4), by size of S (|S| = 4 is the 4D piece)")
from itertools import combinations


def pieces(p, n=4):
    t = np.full(p, -1, dtype=np.int64)
    for a in range(1, p):
        t[a * a % p] = 1
    t[0] = 0
    uu = np.arange(p, dtype=np.int64)
    chi = t[(uu * uu - 4) % p]
    g2 = pow(16 ** 2, -1, p)                     # g = 1/16
    grids = np.meshgrid(*[uu] * n, indexing="ij")
    S = sum(G - 2 for G in grids) % p
    Pr = np.ones_like(S)
    for G in grids:
        Pr = Pr * (2 + G) % p
    on = (S - g2 * Pr) % p == 0
    out = {}
    for k in range(n + 1):
        tot = 0
        for sub in combinations(range(n), k):
            w = np.ones_like(S)
            for i in sub:
                w = w * chi[grids[i]]
            tot += int((w * on).sum())
        out[k] = tot
    return out


for p in primes(5, 48):
    pc = pieces(p)
    print(f"   p = {p:2d} (mod 4 = {p % 4}): " + "  ".join(f"|S|={k}: {v:6d}" for k, v in pc.items()))
