"""Background A (octahedral: quarter turns of the cube about x, y, z on directions 1, 2, 3) on the 4D mesh.

Equations (equations.py), with s = M - u4:
    vertex block (named check)   (s - u1)(s - u2)(s - u3) + sum_i (s - u_i)(u_i^2 - 4) = 0
    all cells (the field)        the polynomial of degree 12 in s in all_cells_A.txt

1. Both equations against the operator itself (singular 3 x 3 and 48 x 48 arrays) and plain enumeration, p = 5, 7.
2. A faster route for the vertex block: sum over u_i with the weight c(u_i), then one transform for direction 4.
3. Comparison with the SU(2) equation of su2_mesh.py, (M - u1 - u2 - u3 - u4)^2 + u1^2 + u2^2 + u3^2 = 12.

Run from the repository root:  python3 mining/strong-su3/count_A.py        (about 15 seconds)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import su3lib  # noqa: E402
from route import count  # noqa: E402

Rx = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]], dtype=np.int64)
Ry = np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]], dtype=np.int64)
Rz = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], dtype=np.int64)
ONE = np.eye(3, dtype=np.int64)
U = [Rx, Ry, Rz, ONE]
UI = [Rx.T, Ry.T, Rz.T, ONE]


def inv_table(p):
    return np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int64)


def FA(s, u1, u2, u3, p):
    return ((s - u1) * (s - u2) % p * (s - u3) + (s - u1) * (u1 * u1 - 4) + (s - u2) * (u2 * u2 - 4)
            + (s - u3) * (u3 * u3 - 4)) % p


def vertex_poly(p, M):
    inv = inv_table(p)

    def f(X1, X2, X3, X4):
        u = [(x + inv[x]) % p for x in (X1, X2, X3, X4)]
        return FA((M - u[3]) % p, u[0], u[1], u[2], p)
    return f


def su2_poly(p, M):
    inv = inv_table(p)

    def f(X1, X2, X3, X4):
        u = [(x + inv[x]) % p for x in (X1, X2, X3, X4)]
        return ((M - u[0] - u[1] - u[2] - u[3]) ** 2 + u[0] ** 2 + u[1] ** 2 + u[2] ** 2 - 12) % p
    return f


def vertex_fast(p):
    """N[M] for every M: weights c(u1) c(u2) c(u3) on the u-grid for each s, then one transform for direction 4"""
    F = count.Field(p)
    c = F.c
    u = np.arange(p)
    U1, U2, U3 = np.meshgrid(u, u, u, indexing="ij")
    wgt = c[U1] * c[U2] * c[U3]
    B = np.array([int(wgt[FA(s, U1, U2, U3, p) == 0].sum()) for s in range(p)], dtype=np.int64)
    return count.convolve(F, [B, c]), B


def cells_counts(p):
    """N[M] for every M from the polynomial of all_cells_A.txt, evaluated by PARI at every (X1, X2, X3, s)"""
    import cypari
    pari = cypari.pari
    pari.allocatemem(10 ** 9)
    for name in ("X1", "X2", "X3", "s"):
        pari(name)
    pari("d=" + open(os.path.join(HERE, "all_cells_A.txt")).read().strip() + ";")
    pari(f"dp=d*Mod(1,{p});")
    B = np.zeros(p, dtype=np.int64)                      # B[s] = number of (X1, X2, X3) on the equation at s
    for x1 in range(1, p):
        for x2 in range(1, p):
            for x3 in range(1, p):
                v = pari(f"lift(Vecrev(subst(subst(subst(dp,X1,{x1}),X2,{x2}),X3,{x3})))")
                coeffs = [int(t) for t in v]
                for sv in range(p):
                    if sum(cf * pow(sv, k, p) for k, cf in enumerate(coeffs)) % p == 0:
                        B[sv] += 1
    F = count.Field(p)
    return count.convolve(F, [B, F.c])


def main():
    print("1. The equations of background A against the operator and plain enumeration")
    for p in (5, 7):
        Nv, _ = vertex_fast(p)
        op = su3lib.singular_counts(p, U, UI, list(range(p)), "vertex")
        en = [count.torus_count(vertex_poly(p, M), p, 4) for M in range(p)]
        print(f"   p = {p}: vertex block: fast route = enumeration at {sum(int(Nv[M]) == en[M] for M in range(p))} of {p} "
              f"values of M, = singular 3 x 3 arrays at {sum(int(Nv[M]) == op[M] for M in range(p))} of {p}")
        Nc = cells_counts(p)
        opc = su3lib.singular_counts(p, U, UI, list(range(p)), "cells")
        print(f"           all cells: equation of degree 12 = singular 48 x 48 arrays at "
              f"{sum(int(Nc[M]) == opc[M] for M in range(p))} of {p} values of M")
        print(f"           counts N_p(M), M = 0..{p - 1}: vertex {[int(x) for x in Nv]}, all cells {[int(x) for x in Nc]}")

    print("\n2. Vertex block of A and the SU(2) equation: counts for every M")
    same = total = 0
    for p in (5, 7, 11, 13, 17, 19, 23):
        Nv, _ = vertex_fast(p)
        if p <= 13:
            su2 = [count.torus_count(su2_poly(p, M), p, 4) for M in range(p)]
        else:
            F = count.Field(p)
            u = np.arange(p)
            U1, U2, U3 = np.meshgrid(u, u, u, indexing="ij")
            wgt = F.c[U1] * F.c[U2] * F.c[U3]
            rhs = (12 - U1 * U1 - U2 * U2 - U3 * U3) % p        # (M - e1 - u4)^2 = rhs
            su2 = []
            for M in range(p):
                tot = 0
                for r in range(p):                                # r = M - e1 - u4
                    m = rhs == r * r % p
                    tot += int((wgt[m] * F.c[(M - U1[m] - U2[m] - U3[m] - r) % p]).sum())
                su2.append(tot)
        a, b = [int(x) for x in Nv], [int(x) for x in su2]
        total += 1
        same += sorted(a) == sorted(b)
        if p <= 11:
            print(f"   p = {p:2d}: A, vertex block {a}")
            print(f"           SU(2)           {b}")
        else:
            print(f"   p = {p:2d}: A at M = 8: {a[8 % p]},  SU(2) at M = 8: {b[8 % p]}")
    print(f"   the two lists of counts agree as sets at {same} of {total} primes")
    print("   SU(2) at M = 8, recorded in NOTES.md for p = 5, 7, 11, 13: 49, 119, 1143, 1249")


if __name__ == "__main__":
    main()
