"""One mesh operator read three ways: as waves (count of solutions), as paths, and as checks.

A. Paths and waves.  a_p of the free constraint X + 1/X + Y + 1/Y = M equals, modulo p, the sum
   over closed paths on the mesh shorter than p:   a_p = sum_{k < p} w_k / M^k  (mod p),
   w_k = number of closed paths of k steps from a site back to itself.
B. Waves and checks.  The number of solutions N_p equals the number of independent fields that
   satisfy the mesh equation K phi = 0 modulo p on a periodic mesh with p - 1 sites on a side.
C. Checks.  Bits on the edges of a periodic square mesh, one check per vertex (boundary sum) and
   one per face (coboundary sum), arithmetic modulo 2: the two families are compatible and leave
   2 free bits. The same with values on the faces of a four-dimensional mesh, checked by its
   edges and volumes (the mesh form of Maxwell's equation), leaves 6.
"""
import itertools
from math import comb

import numpy as np

M = 5
PRIMES = (7, 11, 13, 17, 19, 23, 29, 31)


def n_solutions(p):
    inv = [0] + [pow(a, -1, p) for a in range(1, p)]
    return sum((X + inv[X] + Y + inv[Y]) % p == M % p for X in range(1, p) for Y in range(1, p))


def rank_mod(A, p):
    A = A.copy() % p
    r = 0
    for c in range(A.shape[1]):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        A[[r, r + nz[0]]] = A[[r + nz[0], r]]
        A[r] = (A[r] * pow(int(A[r, c]), -1, p)) % p
        others = np.nonzero(A[:, c])[0]
        others = others[others != r]
        A[others] = (A[others] - np.outer(A[others, c], A[r])) % p
        r += 1
        if r == A.shape[0]:
            break
    return r


print("A. a_p from counting solutions, and from closed paths shorter than p (mod p)")
for p in PRIMES:
    a = p - 3 - n_solutions(p)
    Minv = pow(M, -1, p)
    paths = sum(comb(k, k // 2) ** 2 * pow(Minv, k, p) for k in range(0, p, 2)) % p
    print(f"   p = {p:2d}   a_p = {a:3d}   paths: {paths:2d}   {'same' if (a - paths) % p == 0 else 'DIFFERENT'}")

print("\nB. solutions N_p, and free fields of K phi = 0 mod p on a (p-1) x (p-1) periodic mesh")
for p in (7, 11, 13):
    L = p - 1
    n = L * L
    K = np.zeros((n, n), dtype=np.int64)
    for x in range(L):
        for y in range(L):
            i = x * L + y
            K[i, i] += M
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                K[i, ((x + dx) % L) * L + (y + dy) % L] -= 1
    print(f"   p = {p:2d}   N_p = {n_solutions(p):2d}   free fields: {n - rank_mod(K, p)}")


def torus_complex(dim, L):
    """Incidence (mod 2) between the k-cells of a periodic cubic mesh. A k-cell is (site, axes)."""
    sites = list(itertools.product(range(L), repeat=dim))
    cells = {k: [(s, ax) for ax in itertools.combinations(range(dim), k) for s in sites] for k in range(dim + 1)}
    index = {k: {c: i for i, c in enumerate(cells[k])} for k in cells}
    shift = lambda s, a: tuple((s[i] + (i == a)) % L for i in range(dim))
    d = {}
    for k in range(dim):
        D = np.zeros((len(cells[k + 1]), len(cells[k])), dtype=np.int64)
        for (s, ax), row in index[k + 1].items():
            for a in ax:                                   # the two faces of the cell across axis a
                rest = tuple(b for b in ax if b != a)
                D[row, index[k][(s, rest)]] ^= 1
                D[row, index[k][(shift(s, a), rest)]] ^= 1
        d[k] = D                                           # d[k]: values on k-cells -> (k+1)-cells
    return d


print("\nC. checks from the boundary and coboundary sums, arithmetic mod 2")
d = torus_complex(2, 4)
print("   2D, bits on edges:  boundary of a boundary =", int((d[1] @ d[0] % 2).max()),
      f"  bits {d[0].shape[0]}, free bits {d[0].shape[0] - rank_mod(d[0].T, 2) - rank_mod(d[1], 2)}")
d = torus_complex(4, 3)
print("   4D, bits on faces:  boundary of a boundary =", int((d[2] @ d[1] % 2).max()),
      f"  bits {d[1].shape[0]}, free bits {d[1].shape[0] - rank_mod(d[1].T, 2) - rank_mod(d[2], 2)}")
