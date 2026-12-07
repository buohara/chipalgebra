"""Hestenes' equation with the mass term as one trivector:  nabla psi = m psi T,  T = g0 g1 g2,  psi even, 4D (+ - - -).

A. Cells labelled by their corner site, pattern factor x_i per whole step (the library's convention). Right
   multiplication by T is the slide S0 S1 S2 (slides.py).
B. Cells labelled by their centres, pattern factor y_i per half step (x_i = y_i^2): the value on a cell with
   directions a carries the extra factor prod_{j in a} y_j. Checks: in these variables nabla is
   sum_i (y_i - 1/y_i) g_i (left multiplication), a slide is plain right multiplication divided by y_j, and the
   mass term can be plain right multiplication by T.
"""
import sympy as sp

from meshga import Mesh
from slides import nabla, slide, slide_of

me = Mesh(4, time=(1, 2, 3))
EVEN = [a for a in range(16) if bin(a).count("1") % 2 == 0]
ODD = [a for a in range(16) if bin(a).count("1") % 2 == 1]
T = me.mul(me.mul({1: 1}, {2: 1}), {4: 1})                      # g0 g1 g2
m = sp.symbols("m")

if __name__ == "__main__":
    print("T =", me.show(T), "  T^2 =", me.show(me.mul(T, T)))
    X = sp.symbols("x0:4")
    Y = sp.symbols("y0:4")
    N = nabla(me, X)
    ST = slide_of(me, T, X)
    plain = sum(me.sig[i] * (X[i] + 1 / X[i] - 2) for i in range(4))

    print("\nA. corner labels, slide S_T")
    print("   S_T^2 =", sp.factor(sp.simplify((ST * ST)[0, 0])), " (a number times 1:",
          sp.simplify(ST * ST - (ST * ST)[0, 0] * sp.eye(16)) == sp.zeros(16), ")")
    KA = (N - m * ST).extract(ODD, EVEN)
    predA = plain + m ** 2 / (X[0] * X[1] * X[2])               # nabla^2 = m^2 S_T^2
    for vals in ((2, 3, 5, 7, 1), (3, 2, 7, 11, 2)):
        pt = dict(zip(list(X) + [m], vals))
        print(f"   x, m = {vals}: det K / (sum sig (u - 2) + m^2/(x0 x1 x2))^4 =", sp.nsimplify(KA.subs(pt).det() / predA.subs(pt) ** 4))

    print("\nB. centre labels, half-step factors y (x = y^2)")
    D = sp.diag(*[sp.prod([Y[j] for j in range(4) if a >> j & 1]) for a in range(16)])
    xy = {X[i]: Y[i] ** 2 for i in range(4)}
    Ny = sum(((Y[i] - 1 / Y[i]) * sp.Matrix(me.left({1 << i: 1})) for i in range(4)), sp.zeros(16))
    print("   nabla = sum (y_i - 1/y_i) g_i:", sp.simplify(D.inv() * N.subs(xy) * D - Ny) == sp.zeros(16))
    print("   slide S_j = (right multiplication by g_j) / y_j:",
          [sp.simplify(D.inv() * slide(me, j, X).subs(xy) * D - sp.Matrix(me.right({1 << j: 1})) / Y[j]) == sp.zeros(16) for j in range(4)])
    RT = sp.Matrix(me.right(T))
    KB = (Ny - m * RT).extract(ODD, EVEN)
    predB = sum(me.sig[i] * (Y[i] - 1 / Y[i]) ** 2 for i in range(4)) + m ** 2
    for vals in ((2, 3, 5, 7, 1), (3, 2, 7, 11, 2)):
        pt = dict(zip(list(Y) + [m], vals))
        print(f"   y, m = {vals}: det K / (sum sig (y - 1/y)^2 + m^2)^4 =", sp.nsimplify(KB.subs(pt).det() / predB.subs(pt) ** 4))
    print("   sum sig (y - 1/y)^2 = sum sig (u - 2) with u = x + 1/x:",
          sp.simplify(sum(me.sig[i] * (Y[i] - 1 / Y[i]) ** 2 for i in range(4)) - plain.subs(xy)) == 0)
