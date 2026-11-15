"""How many multiplications does the Cl(4,1) geometric product need?

The textbook product multiplies every coefficient of a by every coefficient of b: 1024
multiplications. Cl(4,1) is isomorphic to the algebra of 4x4 complex matrices, so the same
product can be computed by converting to matrices, multiplying them, and converting back.
This script builds that isomorphism over the integers, counts the multiplications of several
matrix-product schemes, and proves each scheme correct for all integer inputs by running it on
symbols and comparing polynomials (chipalgebra.symbolic).

Run:  PYTHONPATH=src python3 experiments/cl41_product_schemes.py
"""
from __future__ import annotations

import random
import time

from chipalgebra.families.clifford import CliffordModel
from chipalgebra.symbolic import Poly

ALG = CliffordModel(4, 1, 0)
MULS = 0   # multiplications of two data-dependent scalars


def mul(x, y):
    global MULS
    MULS += 1
    return x * y


class Cx:
    """Complex number over any ring of scalars (integers or Poly)."""
    __slots__ = ("re", "im")
    karatsuba = False

    def __init__(self, re=0, im=0):
        self.re, self.im = re, im

    def __add__(self, o):
        return Cx(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        return Cx(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        if Cx.karatsuba:   # 3 multiplications
            p, q = mul(self.re, o.re), mul(self.im, o.im)
            r = mul(self.re + self.im, o.re + o.im)
            return Cx(p - q, r - p - q)
        return Cx(mul(self.re, o.re) - mul(self.im, o.im),
                  mul(self.re, o.im) + mul(self.im, o.re))

    def times_unit(self, u):
        """Multiply by a constant unit 1, -1, i, -i (given as (re, im)); no multiplier needed."""
        return {(1, 0): Cx(self.re, self.im), (-1, 0): Cx(-self.re, -self.im),
                (0, 1): Cx(-self.im, self.re), (0, -1): Cx(self.im, -self.re)}[u]


# ---- the isomorphism: five anticommuting 4x4 matrices squaring to +1, +1, +1, +1, -1 ---------
def kron(a, b):
    return [[cmul(a[i][j], b[k][l]) for j in range(2) for l in range(2)]
            for i in range(2) for k in range(2)]


def cmul(x, y):   # constant Gaussian integers as (re, im)
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def cmatmul(a, b):
    n = len(a)
    out = [[(0, 0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            s = (0, 0)
            for k in range(n):
                p = cmul(a[i][k], b[k][j])
                s = (s[0] + p[0], s[1] + p[1])
            out[i][j] = s
    return out


Z, O, I_, MI = (0, 0), (1, 0), (0, 1), (0, -1)
ONE2 = [[O, Z], [Z, O]]
SX = [[Z, O], [O, Z]]
SY = [[Z, MI], [I_, Z]]
SZ = [[O, Z], [Z, (-1, 0)]]
GENERATORS = [kron(SX, ONE2), kron(SZ, ONE2), kron(SY, SX), kron(SY, SZ),
              [[cmul(I_, x) for x in row] for row in kron(SY, SY)]]   # e1 e2 e3 e+ e-
IDENT4 = [[O if i == j else Z for j in range(4)] for i in range(4)]


def basis_matrix(mask):
    m = IDENT4
    for bit in range(5):
        if mask >> bit & 1:
            m = cmatmul(m, GENERATORS[bit])
    return m


BASIS = [basis_matrix(i) for i in range(32)]
for b in BASIS:   # every basis element maps to a matrix with one unit entry per row and column
    assert all(sum(1 for x in row if x != Z) == 1 for row in b)
    assert all(x in (Z, O, I_, MI, (-1, 0)) for row in b for x in row)


def encode(mv):
    """Multivector (32 scalars) -> 4x4 complex matrix. Additions only."""
    out = [[Cx() for _ in range(4)] for _ in range(4)]
    for coeff, mat in zip(mv, BASIS):
        for r in range(4):
            for c in range(4):
                if mat[r][c] != Z:
                    out[r][c] = out[r][c] + Cx(coeff, 0).times_unit(mat[r][c])
    return out


def decode_times_4(x):
    """4x4 complex matrix -> 4 * (multivector coefficients). Additions only.
    Coefficient I is Re tr(B_I^dagger X) / 4, because the B_I are orthogonal under the trace."""
    out = []
    for mat in BASIS:
        s = 0
        for r in range(4):
            for c in range(4):
                if mat[r][c] != Z:
                    conj = (mat[r][c][0], -mat[r][c][1])
                    s = s + x[r][c].times_unit(conj).re
        out.append(s)
    return out


# ---- matrix product schemes ---------------------------------------------------------------
def schoolbook(a, b):
    n = len(a)
    out = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            s = a[i][0] * b[0][j]
            for k in range(1, n):
                s = s + a[i][k] * b[k][j]
            out[i][j] = s
    return out


def strassen(a, b):
    """Strassen's seven-multiplication scheme, applied recursively; valid over any ring."""
    n = len(a)
    if n == 1:
        return [[a[0][0] * b[0][0]]]
    h = n // 2

    def blk(m, r, c):
        return [row[c * h:(c + 1) * h] for row in m[r * h:(r + 1) * h]]

    def add(x, y):
        return [[p + q for p, q in zip(u, v)] for u, v in zip(x, y)]

    def sub(x, y):
        return [[p - q for p, q in zip(u, v)] for u, v in zip(x, y)]

    a11, a12, a21, a22 = blk(a, 0, 0), blk(a, 0, 1), blk(a, 1, 0), blk(a, 1, 1)
    b11, b12, b21, b22 = blk(b, 0, 0), blk(b, 0, 1), blk(b, 1, 0), blk(b, 1, 1)
    m1 = strassen(add(a11, a22), add(b11, b22))
    m2 = strassen(add(a21, a22), b11)
    m3 = strassen(a11, sub(b12, b22))
    m4 = strassen(a22, sub(b21, b11))
    m5 = strassen(add(a11, a12), b22)
    m6 = strassen(sub(a21, a11), add(b11, b12))
    m7 = strassen(sub(a12, a22), add(b21, b22))
    c11 = add(sub(add(m1, m4), m5), m7)
    c12 = add(m3, m5)
    c21 = add(m2, m4)
    c22 = add(add(sub(m1, m2), m3), m6)
    return [r1 + r2 for r1, r2 in zip(c11, c12)] + [r1 + r2 for r1, r2 in zip(c21, c22)]


def textbook(a, b):
    out = [0] * 32
    for i in range(32):
        for j in range(32):
            out[i ^ j] = out[i ^ j] + ALG.sign[i][j] * mul(a[i], b[j])
    return [4 * c for c in out]


def via_matrices(matmul, karatsuba):
    def scheme(a, b):
        Cx.karatsuba = karatsuba
        return decode_times_4(matmul(encode(a), encode(b)))
    return scheme


SCHEMES = [
    ("textbook: every coefficient pair", textbook),
    ("4x4 complex matrices, schoolbook", via_matrices(schoolbook, False)),
    ("  + Karatsuba complex multiply", via_matrices(schoolbook, True)),
    ("4x4 complex matrices, Strassen twice", via_matrices(strassen, False)),
    ("  + Karatsuba complex multiply", via_matrices(strassen, True)),
]


def main():
    global MULS
    rng = random.Random(0)
    sym_a = [Poly.symbol(i) for i in range(32)]
    sym_b = [Poly.symbol(32 + i) for i in range(32)]
    exact = ALG.product(tuple(sym_a), tuple(sym_b), "gp")
    want = [4 * c for c in exact]
    wide, narrow = 1 << 18, 1 << 16

    print(f"{'scheme':<40}{'multiplications':>16}  proven for all integers   16-bit check")
    for name, scheme in SCHEMES:
        MULS = 0
        t0 = time.time()
        proven = all(g == w for g, w in zip(scheme(sym_a, sym_b), want))
        count, secs = MULS, time.time() - t0
        # Fixed width: work modulo 2^18, divide the result by 4, keep 16 bits.
        ok = True
        for _ in range(200):
            a = [rng.randrange(narrow) for _ in range(32)]
            b = [rng.randrange(narrow) for _ in range(32)]
            got = [((v % wide) // 4) % narrow for v in scheme(a, b)]
            ok &= got == list(CliffordModel(4, 1, 0, modulus=narrow).product(tuple(a), tuple(b), "gp"))
        print(f"{name:<40}{count:>16}  {'yes' if proven else 'NO':<3} ({secs:5.1f} s)"
              f"{'':>11}{'agrees' if ok else 'DISAGREES'}")


if __name__ == "__main__":
    main()
