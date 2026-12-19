"""The label of the five-number piece under the symmetry group of the free 5D equation.

The group: the 120 permutations of the five directions and the five mirrors X_i -> 1/X_i (3840 elements; the
symmetries of the 5D cube). A count twisted by a symmetry g counts the waves with g(X) = X^p; by the rule of
su2-background (kb/COUNTING.md) it gives the trace of g on each piece.

    swap of directions 1 and 2:  X2 = X1^p, X1 in the field of p^2 elements, u1 + u2 = trace of (X1 + 1/X1)
    mirror of direction 1:       X1^p = 1/X1, X1 on the circle of p + 1 elements, u1 = X1 + X1^p

Formulas tested for every M modulo p (B_n = the piece new in n dimensions, q = p):
    plain:   N = ((q-1)^5 + 1)/q + 5q + 4 + B5 + 4 q B3 + 5 q^2 B1
    swap:    N = ((q^2-1)(q-1)^3 - (q+1)^2)/q  - B5 - 2 q B3 -   q^2 B1
    mirror:  N = ((q+1)(q-1)^4 - 1)/q - 5q - 4  - B5 - 4 q B3 - 5 q^2 B1
The multiplicities 1, 4, 5 are the dimensions of the representations of the permutation group with diagrams
[1^5], [2,1^3], [2^2,1], and -1, -2, -1 are their traces at a swap. A mirror acts as -1 on all of them.
Run time: 2 seconds.
"""
import numpy as np

import lib5
from route import count

ok_swap = ok_mirror = tries = 0
for p in (5, 7, 11, 13):
    F1, F2 = count.Field(p, 1), count.Field(p, 2)
    q = p
    B = lib5.B_prime(p, ns=(1, 3, 5))
    c = F1.c
    N3 = count.convolve(F1, [c, c, c])
    N4 = count.convolve(F1, [c, c, c, c])
    # swap: X1 in the field of p^2 elements, t = trace of X1 + 1/X1
    X = np.arange(1, F2.q)
    w = F2.add(X, F2.inv(X))
    t = F2.add(w, F2.pow(w, p))
    assert t.max() < p                                       # the trace lies in the prime field
    c2 = np.bincount(t, minlength=p)
    # mirror: X1 with X1^(p+1) = 1, u = X1 + X1^p
    circle = X[F2.pow(X, p + 1) == 1]
    u = F2.add(circle, F2.pow(circle, p))
    assert len(circle) == p + 1 and u.max() < p
    cm = np.bincount(u, minlength=p)
    for M in range(p):
        tries += 1
        swap = sum(int(c2[s]) * int(N3[(M - s) % p]) for s in range(p))
        pred = ((q * q - 1) * (q - 1) ** 3 - (q + 1) ** 2) // q - int(B[5][M]) - 2 * q * int(B[3][M]) - q * q * int(B[1][M])
        ok_swap += swap == pred
        mirror = sum(int(cm[s]) * int(N4[(M - s) % p]) for s in range(p))
        pred = ((q + 1) * (q - 1) ** 4 - 1) // q - 5 * q - 4 - int(B[5][M]) - 4 * q * int(B[3][M]) - 5 * q * q * int(B[1][M])
        ok_mirror += mirror == pred
        if p == 5 and M == 0:
            print("p = 5, M = 0: B5, B3, B1 =", B[5][M], B[3][M], B[1][M], "; swap count", swap, "; mirror count", mirror)
print(f"swap of two directions: trace -1 on the five-number piece, -2 q B3, -q^2 B1: {ok_swap} of {tries}")
print(f"mirror of one direction: trace -1 on the five-number piece, -4 q B3, -5 q^2 B1: {ok_mirror} of {tries}")
