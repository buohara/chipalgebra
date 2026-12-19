"""Background B, vertex block, a second mass: M = 2 at p = 7. A lower bound for the numbers per prime, no equation.

The piece a0 at a mass M is the sum over s of a0(s^3 - 6 s) a0(M - s) (euler_B.py part 5). M = 0 is the only mass
with the mirror s -> -s, so every other mass needs the whole piece. Computed from the special fibres (part 1
below, the rule 2 S - 8 with S the number of special values of s and infinity): 18 numbers at a general M, 16 at
M = 4, -4, 6, -6 and 14 at M = 2, -2, where two special values of s meet (s = 2 and s = -2). At p = 7 no further
special values meet M = 2, and every general M is special modulo 7.

Fourteen numbers need the sums over p .. p^7 and an eighth sum as the check. 7^8 = 5.8e6 elements is above what
the table-based field holds under 2 GB, so the equation is not confirmed. What is measured: with the seven sums,
no equation of degree 2 to 12 reproduces a further sum. The term q at a point where two nodes meet is not checked
on its own, so the test is made for every whole multiple c q, c = -2 .. 2, of that term.

Run from the repository root:  python3 mining/strong-su3/mass2_B.py        (about 10 seconds)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from su3lib import legendre_trace  # noqa: E402
from euler_B import accept  # noqa: E402
from route import count  # noqa: E402


def computed_degree(M):
    """2 S - 8: S counts the special values of s of a0(s^3 - 6 s) (nine), those of a0(M - s) (three) and infinity"""
    import sympy as sp
    s = sp.symbols("s")
    P = sp.Poly(s * (s ** 2 - 6) * (s ** 2 - 4) * (s ** 2 - 2 * s - 2) * (s ** 2 + 2 * s - 2), s)
    Q = sp.Poly((s - M) * (s - M - 4) * (s - M + 4), s)
    return 2 * (P.degree() + Q.degree() - sp.gcd(P, Q).degree() + 1) - 8


def main():
    print("1. Computed numbers per prime of the piece a0, vertex block: "
          + ", ".join(f"M = {M}: {computed_degree(M)}" for M in (0, 1, 2, 3, 4, 5, 6)))
    print("\n2. The sums at M = 2, p = 7")
    p, M, K = 7, 2, 7
    base, rule = [], []
    for k in range(1, K + 1):
        F = count.Field(p, k)
        A = legendre_trace(F)
        sv = np.arange(F.q)
        hat = A[F.mul(sv, sv)]
        g = F.sub(F.pow(sv, 3), F.mul(F.num(6), sv))
        Z = int(count.convolve(F, [hat[g], hat])[F.num(M)])
        base.append(Z + 1 + F.q)
        both = [s for s in (F.num(2), F.neg(F.num(2)))]                 # s = 2: nodes of both factors; s = -2 also
        rule.append(sum(int(hat[g[s]]) * int(hat[F.sub(F.num(M), s)]) for s in both))
        del F
    print(f"M = {M}, p = {p}: sums over p .. p^{K} before the terms of the two meeting points: {[-b for b in base]}")
    print(f"   product of the two node signs, summed over s = 2 and s = -2, in each field: {rule}")
    variants = {"rule (sign q at each meeting point)": [-(b + r * p ** (i + 1)) for i, (b, r) in enumerate(zip(base, rule))]}
    for c in range(-2, 3):
        variants[f"c = {c:+d}"] = [-(b + c * p ** (i + 1)) for i, b in enumerate(base)]
    for name, sums in variants.items():
        fits = [d for d in range(2, 13, 2) if accept(sums, d, p)]
        cand = [r for r in count.euler_factor(sums, degree=14, weight=3, p=p) if r["whole"] and r["sizes"]]
        print(f"   {name}: degrees 2..12 that reproduce a further sum: {fits or 'none'}; "
              f"candidates of degree 14 with whole coefficients and roots of size p^(3/2) (no check left): {len(cand)}")
    print("Measured: more than 12 numbers at M = 2, p = 7. Computed: 14.")


if __name__ == "__main__":
    main()
