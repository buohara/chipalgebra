"""The plane with mass: the L-function at s = 1 against exact waves with fraction step factors.

A wave X^i Y^j on the plane obeys  X + 1/X + Y + 1/Y = c  (c = 4 + m^2). Its curve: y^2 = x^3 + (c^2/4 - 2) x^2 + x.

A. For c = 5 .. 24: L(1), whether it vanishes, and the waves with fraction step factors found by search.
B. c = 13: combining one exact wave with itself (the curve's rule for adding points) gives new exact waves.

Usage: python3 plane_families.py      (needs cypari; about 10 s)
"""
from fractions import Fraction as F
from math import gcd, isqrt

import cypari

pari = cypari.pari


def is_sq(fr):
    n, d = fr.numerator, fr.denominator
    return n >= 0 and isqrt(n) ** 2 == n and isqrt(d) ** 2 == d


def waves(c, H):
    out = set()
    for b in range(1, H + 1):
        for a in range(-H, H + 1):
            if a == 0 or gcd(a, b) != 1:
                continue
            X = F(a, b)
            t = c - X - 1 / X
            if is_sq(t * t - 4):
                r = F(isqrt((t * t - 4).numerator), isqrt((t * t - 4).denominator))
                for Y in ((t + r) / 2, (t - r) / 2):
                    if Y != 0:
                        out.add((X, Y))
    return out


if __name__ == "__main__":
    print("A.  c   L(1)      zero at s = 1   waves with fraction step factors (numerators, denominators up to 60)")
    for c in range(5, 25):
        E = pari(f"ellinit([0, {c * c - 8}, 0, 16, 0])")
        L1 = float(pari.lfun(pari.lfuncreate(E), 1))
        zero = int(pari.ellanalyticrank(E)[0]) > 0
        w = waves(c, 60)
        ex = sorted(w, key=lambda s: max(abs(s[0].numerator), s[0].denominator, abs(s[1].numerator), s[1].denominator))[:2]
        print(f"   {c:2d}   {L1:8.5f}   {'yes' if zero else 'no ':3s}   {len(w):3d}   {'  '.join(f'X = {x}, Y = {y}' for x, y in ex)}")

    print("B.  c = 13: one exact wave combined with itself")
    c = 13
    E = pari(f"ellinit([0, {F(c * c, 4) - 2}, 0, 1, 0])")
    fr = lambda g: F(int(pari.numerator(g)), int(pari.denominator(g)))

    def to_wave(Pt, k):
        x, y = fr(Pt[0]), fr(Pt[1])
        d = 2 * x * (x - 1)
        return (k * x - 2 * y) / d, (k * x + 2 * y) / d

    ok = lambda X, Y: X != 0 and Y != 0 and X + 1 / X + Y + 1 / Y == c
    P = pari.ellrank(E)[3][0]
    K = c if ok(*to_wave(P, c)) else -c
    Q = P
    for n in range(1, 5):
        X, Y = to_wave(Q, K)
        print(f"   {n} x start:  X = {X},  Y = {Y},  obeys the equation: {ok(X, Y)}")
        Q = pari.elladd(E, Q, P)
