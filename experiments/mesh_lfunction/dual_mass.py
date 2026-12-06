"""Mesh and dual as two fields, mass as the coupling between them (meshga DualPair), plane.

partner coupling (each cell to its dual partner, same place) and neighbour coupling (each cell to the four dual
cells of its kind half a diagonal away). For each: the equation, the long-distance limit, counts modulo p,
and the free energy against L-values.
"""
import mpmath as mp
import numpy as np
import sympy as sp
import cypari

from meshga import Constraint, DualPair, Mesh, count, primes

pari = cypari.pari
pari.default("realprecision", 50)
mp.mp.dps = 40
u, v, gs = sp.symbols("u v g")
x, y = sp.symbols("x y")

print("A. equations")
for coup in ("partner", "neighbour"):
    dp = DualPair(1, coup)
    dp.g = gs
    M, X, Y = dp.matrix_sym()
    M = M.subs({X: x, Y: y})
    d = sp.factor(sp.simplify(M.det()))
    print(f"   {coup}: det = {d}")
print("   in u = x + 1/x, v = y + 1/y:  partner -> (u + v - 4 - g^2)^4;  neighbour -> (16(u + v - 4) - 16 g^2 (2+u)(2+v))^4 / 16^4")

print("B. partner coupling, g = 1: counts equal the plain mass-1 plane (two copies of the field)")
dp = DualPair(1, "partner")
plain = Constraint(Mesh(2), 1)
print("   ", all(dp.count(p)["patterns"] == count(plain, p)["patterns"] for p in primes(5, 60)), "(p = 5..59)")

print("C. neighbour coupling, g = 1/4: (u - 14)(v - 14) = 128")
dp = DualPair(0.25, "neighbour")
# the curve: v = 14 + 128/(u - 14); Y^2 = (u^2 - 4)((v^2 - 4)(u - 14)^2)
pari("E=ellinit(ellfromeqn(y^2-(x^2-4)*((14*(x-14)+128)^2-4*(x-14)^2)))")
Nc = int(pari("ellglobalred(E)[1]"))
print(f"   curve of conductor {Nc}, minimal model {pari('ellminimalmodel(E)[1..5]')}")
rows = [(p, dp.count(p)["patterns"], int(pari(f"ellap(E,{p})"))) for p in primes(5, 90) if Nc % p]
print("   p - patterns - a_p:", sorted(set(p - n - a for p, n, a in rows)), " rows:", rows[:8])
print("   long distance (u = 2 - a, v = 2 - b): 12(a + b) + ab + 16 = 0, so m^2 = 4/3")


def inner(t):
    w = 2 * mp.cos(t) - 14
    A, B = -14 * w + 128, -2 * w                    # (u-14)(v-14) - 128 = w (v - 14) - 128 with v = 2 cos s
    A = -(14 * w + 128)
    return mp.log((A + mp.sqrt(A * A - B * B)) / 2)


F = mp.quad(inner, [0, mp.pi / 2, mp.pi]) / mp.pi
th = (np.arange(512) + 0.5) * 2 * np.pi / 512
U = 2 * np.cos(th)
direct = np.mean(np.log((U[:, None] - 14) * (U[None, :] - 14) - 128))
print("   free energy avg log((u-14)(v-14) - 128) =", mp.nstr(F, 30), "  direct 512^2:", direct)
L2 = mp.mpf(str(pari("lfun(E,2)")).replace(" E", "e"))
print("   relation [F, L(E,2)/pi^2, log 2, log 3]:", mp.pslq([F, L2 / mp.pi ** 2, mp.log(2), mp.log(3)], maxcoeff=10 ** 5, maxsteps=10 ** 6))
