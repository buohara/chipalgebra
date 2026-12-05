"""Lattice electron: at which masses is the free energy a value of the constraint's L-function?

Constraint (see electron_lvalue.py):  (X^2 - mX + 1)(Y^2 - mY + 1) = ((m^2 - 8)/2) XY.
For each mass: PARI finds the elliptic curve and L'(E, 0); the wave integral is the average of
log(2 (u - m)(v - m) + 8 - m^2) over all waves; then a whole-number relation is sought among
[integral, L'(E, 0), log 2] with coefficients up to 10^5.

Measured: a relation exists at m = 2 and m = -2 only, integral = 3 L'(E, 0) + log 2 (conductor 24).
None at m = 1, -1, 3, 5, 6, 1/2 (conductors 210, 210, 42, 510, 840, 1302).

Needs cypari (PARI).
"""
from fractions import Fraction

import cypari
import mpmath as mp

pari = cypari.pari
pari.allocatemem(2 * 10 ** 9)
pari("default(realprecision, 38)")
mp.mp.dps = 40


def wave_integral(m):
    def inner(k):
        a = 2 * (2 * mp.cos(k) - m)
        A, B = 8 - m * m - a * m, 2 * a
        return mp.log((abs(A) + mp.sqrt(A * A - B * B)) / 2)

    return mp.quad(inner, mp.linspace(0, mp.pi, 17)) / mp.pi


print("   m   conductor   wave integral              L'(E,0)                    relation [integral, L'(0), log 2]")
for m in (Fraction(2), Fraction(-2), Fraction(1), Fraction(-1), Fraction(3), Fraction(5), Fraction(6), Fraction(1, 2)):
    c = (m * m - 8) / 2
    d = c.denominator * m.denominator ** 2
    eq = f"{d}*(x^2 - ({m})*x + 1)*(y^2 - ({m})*y + 1) - ({d * c})*x*y"
    pari(f"E = ellminimalmodel(ellinit(ellfromeqn({eq})))")
    N = int(pari("ellglobalred(E)[1]"))
    Lp0 = mp.mpf(str(pari("lfun(E, 0, 1)")))
    integral = wave_integral(mp.mpf(m.numerator) / m.denominator)
    rel = mp.pslq([integral, Lp0, mp.log(2)], maxcoeff=10 ** 5, maxsteps=10 ** 5)
    print(f"{str(m):>4s}   {N:6d}     {mp.nstr(integral, 22):26s} {mp.nstr(Lp0, 22):26s} {rel}")
