"""Are the equations of the two-loop count the ones the mesh gives? Two checks, 4D, signs + - - -.

A. Sign of the mass. Plain equation sum_i sig_i (u_i - 2) = c. An electron needs c = -m^2 (energy^2 = mass^2 +
   momentum^2 for slow waves); two_loop_count.py at first used c = +m^2.
B. The photon after the DSTA paper: F one number per face, interior sum = 0 on every volume, boundary sum = 0 on
   every edge. Patterns with a nonzero F against the plain equation with c = 0.

Usage: python3 consistency.py     (a few seconds)
"""
import itertools, sys
import numpy as np
from meshga import Mesh, all_patterns, rank_mod, primes
me = Mesh(4, time=(1, 2, 3))                       # signs + - - -
SIG = (1, -1, -1, -1)
W = [me.interior(i) for i in range(4)]; C = [me.boundary(i) for i in range(4)]
G = lambda g: [a for a in range(16) if me.grade(a) == g]
print("A. sign of the mass in the plain equation, sum sig (u - 2) = c")
for p in primes(5, 12):
    X, Xi = all_patterns(4, p)
    lhs = sum(s * (X[:, i] + Xi[:, i] - 2) for i, s in enumerate(SIG)) % p
    print(f"   p = {p}: c = +1 (first used in the two-loop count): {int((lhs == 1).sum())};  c = -1 (energy^2 = mass^2 + momentum^2): {int((lhs == p - 1).sum())};  c = 0: {int((lhs == 0).sum())}")
print("B. DSTA's photon: F on faces, interior sum = 0 on volumes, boundary sum = 0 on edges; patterns with a nonzero F")
for p in primes(5, 12):
    X, Xi = all_patterns(4, p)
    K = np.zeros((len(X), 16, 16), dtype=np.int64)
    for i in range(4):
        K += ((X[:, i] - 1) % p)[:, None, None] * W[i][None] + ((1 - Xi[:, i]) % p)[:, None, None] * C[i][None]
    K = (K % p)[:, G(1) + G(3), :][:, :, G(2)]
    null = 6 - rank_mod(K, p)
    lhs = sum(s * (X[:, i] + Xi[:, i] - 2) for i, s in enumerate(SIG)) % p
    same = bool(((null > 0) == (lhs == 0)).all())
    vals, cnt = np.unique(null[null > 0], return_counts=True)
    print(f"   p = {p}: patterns {int((null > 0).sum())}; the same set as the plain equation with c = 0: {same}; independent F per pattern: {dict(zip(vals.tolist(), cnt.tolist()))}")
