"""The plane, cell by cell: which L-values appear on vertices, edges and faces.

Each site of the square mesh carries one multivector: a number on the vertex, a vector (e1, e2) on
the two edges, a bivector (e12) on the face. The mesh derivative nabla (ga.py) moves values between
neighbouring cells; nabla^2 = u + v - 4 on every grade. With mass m = 1 the field equation is
(m + nabla) psi = source, and (m - nabla)(m + nabla) = 5 - u - v, the plane free field (c = 5).

A. Free energy per grade: the log det of 5 - u - v is the same on every grade (nabla^2 is grade-blind).
B. The propagator (m + nabla)^-1 = (m - nabla)/(5 - u - v): source on one cell, response on a cell
   of each grade at displacement (a, b). Every entry is a whole-number combination of the lattice
   Green values G(a, b) = average of cos(a t1) cos(b t2) / (5 - 2 cos t1 - 2 cos t2).
C. Which of these are L-values of the plane's curve E (conductor 15): L(E,1) and L(E,2).
"""
import mpmath as mp
import sympy as sp

import ga

mp.mp.dps = 40
X1, X2 = sp.symbols("X1 X2")
N = ga.nabla(2, [X1, X2])
print("nabla^2 = u + v - 4 on all four cells:",
      sp.simplify(N * N - (X1 + 1 / X1 + X2 + 1 / X2 - 4) * sp.eye(4)) == sp.zeros(4))
CELL = {0: "vertex", 1: "edge e1", 2: "edge e2", 3: "face e12"}

print("A. free energy per grade: identical on every grade, f = (45 / 2 pi^2) L(E,2)")


def Gval(a, b):
    """G(a,b): inner average done exactly, outer by quadrature"""
    def inner(t):
        A = 5 - 2 * mp.cos(t)
        r = mp.sqrt(A * A - 4)
        return mp.cos(a * t) * ((A - r) / 2) ** b / r
    return mp.quad(inner, [0, mp.pi / 2, mp.pi]) / mp.pi


cache = {}


def G(a, b):
    k = (abs(a), abs(b))
    if k not in cache:
        cache[k] = Gval(*k)
    return cache[k]


def entry(expr, a, b):
    """average over waves of expr * X1^a X2^b / (5 - u - v), expr a Laurent polynomial in X1, X2"""
    poly = sp.Poly(sp.expand(expr * X1 ** (a + 4) * X2 ** (b + 4)), X1, X2)
    tot, combo = mp.mpf(0), {}
    for (i, j), c in poly.terms():
        key = (abs(i - 4), abs(j - 4))
        combo[key] = combo.get(key, 0) + int(c)
        tot += int(c) * G(i - 4, j - 4)
    return tot, {k: v for k, v in combo.items() if v}


S = sp.eye(4) - N                                          # numerator of (m + nabla)^-1, m = 1
print("B. response on each cell to a unit source on the vertex or the face, displacement (a, b)")
rows = []
for src in (0, 3):
    for dst in range(4):
        for a, b in ((0, 0), (1, 0), (1, 1)):
            val, combo = entry(S[dst, src], a, b)
            if abs(val) > mp.mpf(10) ** -30:
                rows.append((CELL[src], CELL[dst], (a, b), val, combo))
                print(f"   {CELL[src]:8s} -> {CELL[dst]:8s} at {(a, b)}: {mp.nstr(val, 20):>24s}   = sum of G{combo}")

print("C. against L-values of E: y^2 + xy + y = x^3 + x^2 - 10x - 10 (conductor 15)")
import cypari
pari = cypari.pari
pari.default("realprecision", 45)
pari("E=ellinit([1,1,1,-10,-10])")
L1, L2 = mp.mpf(str(pari("lfun(E,1)"))), mp.mpf(str(pari("lfun(E,2)")))
pi = mp.pi
print("   L(E,1) =", mp.nstr(L1, 25), "  L(E,2) =", mp.nstr(L2, 25))
f = mp.quad(lambda t: mp.acosh((5 - 2 * mp.cos(t)) / 2), [0, mp.pi]) / mp.pi
print("   free energy f =", mp.nstr(f, 25), "  (45/2pi^2) L(E,2) =", mp.nstr(45 * L2 / (2 * pi ** 2), 25))
pari("Et=ellinit(elltwist(E,-4))")
Lt = mp.mpf(str(pari("lfun(Et,1)")))
eta = mp.mpf(str(pari("imag(E.eta[2])")))
print("   twist of E by -4 (the square mesh's quarter turn), conductor", pari("ellglobalred(Et)[1]"), ": L(E_-4,1) =", mp.nstr(Lt, 25))
print("   G(0,0) = L(E_-4,1)/(2 pi):", mp.nstr(G(0, 0), 25), mp.nstr(Lt / (2 * pi), 25))
print("   G(0,0) against L(E,1)/pi (the untwisted curve):", mp.pslq([G(0, 0), L1 / pi], maxcoeff=10 ** 6, maxsteps=10 ** 6))
print("   G(1,0) = (5 G(0,0) - 1)/4:", mp.almosteq(G(1, 0), (5 * G(0, 0) - 1) / 4, 1e-35))
for ab in ((1, 1), (2, 0)):
    print(f"   G{ab}: relation with 1, G(0,0), eta/pi (eta the second-kind period of E):",
          mp.pslq([G(*ab), 1, G(0, 0), eta / pi], maxcoeff=10 ** 5, maxsteps=10 ** 6))
