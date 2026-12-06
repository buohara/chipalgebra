"""Mass written with the volume element, on the plane (meshga Constraint kind="volume").

The constraint (interior + boundary + m I) psi = 0 reduces, for a pattern, to
    (u + v - 4)^2 - m^2 (u(u - 2) + v(v - 2)) + m^4 = 0;      at m = 1:  (u - 3)(v - 3) = 1/2.
With a = 2 - u, b = 2 - v (small at long wavelengths) this is (a + b + m^2)^2 - m^2 (a^2 + b^2): the plain mass
equation squared, plus a term that matters only at the mesh scale.
A. counts (field count from meshga) against an elliptic curve and the character (5/p)
B. free energy 1/2 average of log det K, against L-values
"""
import mpmath as mp
import numpy as np
import cypari
import sympy as sp

from meshga import Constraint, Mesh, count, primes

pari = cypari.pari
pari.default("realprecision", 50)
mp.mp.dps = 40
x, y, m = sp.symbols("x y m")
me = Mesh(2)
c0 = Constraint(me, 0, "volume")
N = sum((sp.Matrix(c0.W[i]) * (X - 1) + sp.Matrix(c0.C[i]) * (1 - 1 / X) for i, X in enumerate((x, y))), sp.zeros(4))
det = sp.simplify((N + m * sp.Matrix(me.left({me.I: 1}))).det())
u, v = x + 1 / x, y + 1 / y
print("det K = (u+v-4)^2 - m^2(u(u-2)+v(v-2)) + m^4:", sp.simplify(det - ((u + v - 4) ** 2 - m ** 2 * (u * (u - 2) + v * (v - 2)) + m ** 4)) == 0)

print("A. counts at m = 1")
con = Constraint(me, 1, "volume")
pari("E=ellinit(ellfromeqn(y^2-(x^2-4)*(20*(x-3)^2+12*(x-3)+1)))")
Nc = int(pari("ellglobalred(E)[1]"))
P = [p for p in primes(7, 160) if Nc % p and p != 5]
ok = all(count(con, p)["patterns"] == p - int(pari(f"ellap(E,{p})")) - 3 - 4 * int(pari(f"kronecker(5,{p})")) for p in P)
print(f"   patterns = p - a_p(E) - 3 - 4 (5/p), E of conductor {Nc} (minimal model {pari('ellminimalmodel(E)[1..5]')}), p = 7..157:", ok)

print("B. free energy")


def inner(t):
    w = 2 * mp.cos(t) - 3
    a, b = -6 * w - 1, -4 * w
    return mp.log((a + mp.sqrt(a * a - b * b)) / 2)


F = mp.quad(inner, [0, mp.pi / 2, mp.pi]) / mp.pi / 2
th = (np.arange(512) + 0.5) * 2 * np.pi / 512
U = 2 * np.cos(th)
print("   F =", mp.nstr(F, 30), "  direct sum on a 512^2 mesh:", 0.5 * np.mean(np.log(2 * (U[:, None] - 3) * (U[None, :] - 3) - 1)))
L2 = mp.mpf(str(pari("lfun(E,2)")).replace(" E", "e"))
phi = (1 + mp.sqrt(5)) / 2
print("   relation [F, L(E,2)/pi^2, log 2, log phi, log 3]:", mp.pslq([F, L2 / mp.pi ** 2, mp.log(2), mp.log(phi), mp.log(3)], maxcoeff=10 ** 4, maxsteps=10 ** 6))
