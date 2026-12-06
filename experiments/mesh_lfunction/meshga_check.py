"""Checks of meshga.py against results already known, then first runs of the new pieces.

A. Structure in 1 to 5 dimensions: K^2 for scalar mass and for volume-element mass; with a time direction.
B. Known counts recovered: line (c = 3), plane (c = 5), four dimensions massless (c = 8).
C. Counting modulo a multivector: plane, q = a + b e12 of norm p.
"""
import sys

import numpy as np

from meshga import Constraint, Mesh, count, primes, scale_turns
from mesh4d import T, chi_table, eta_product

quick = "--quick" in sys.argv

print("A. structure, by dimension: nabla^2; the volume element I; I carries nabla to the dual mesh (steps reversed)")
import sympy as sp
for n in (1, 2, 3, 4, 5):
    if quick and n == 5:
        continue
    for time in ((), (0,)):
        m = Mesh(n, time)
        con = Constraint(m, 0)
        X = sp.symbols(f"x1:{n + 1}")
        N = sp.zeros(m.size)
        for i in range(n):
            N += sp.Matrix(con.W[i]) * (X[i] - 1) + sp.Matrix(con.C[i]) * (1 - 1 / X[i])
        Nd = N.subs({x: 1 / x for x in X}, simultaneous=True)
        I = sp.Matrix(m.left({m.I: 1}))
        lap = sp.simplify((N * N)[0, 0] - sum(s * (x + 1 / x - 2) for s, x in zip(m.sig, X))) == 0
        sgn = [s for s in (1, -1) if (I * N - s * Nd * I).applyfunc(sp.simplify) == sp.zeros(m.size)]
        print(f"   n = {n}, time = {time}: nabla^2 = sum sig_i (u_i - 2): {lap};  I^2 = {int((I * I)[0, 0]):+d};  I nabla(X) = {'+' if sgn == [1] else '-' if sgn == [-1] else '?'} nabla(1/X) I")
x, y, ms = sp.symbols("x y m")
u, v = sp.symbols("u v")
for time in ((), (0,)):
    m = Mesh(2, time)
    con = Constraint(m, 0)
    N = sum((sp.Matrix(con.W[i]) * (X - 1) + sp.Matrix(con.C[i]) * (1 - 1 / X) for i, X in enumerate((x, y))), sp.zeros(4))
    I = sp.Matrix(m.left({m.I: 1}))
    s1, s2 = m.sig
    scal = ms ** 2 - s1 * (u - 2) - s2 * (v - 2)
    back = {u: x + 1 / x, v: y + 1 / y}
    print(f"   plane, time = {time}: scalar mass: det K = ({scal})^2: {sp.simplify((N + ms * sp.eye(4)).det() - scal.subs(back) ** 2) == 0}")
    dv = sp.simplify((N + ms * I).det())
    print(f"        volume-element mass: det K = {sp.factor(dv)}")
print("B. known counts")
ok = True
for p in primes(5, 30):
    c = count(Constraint(Mesh(1), 1), p)
    brute = sum(1 for x in range(1, p) if (x + pow(x, -1, p) - 3) % p == 0)
    ok &= c["patterns"] == brute
print("   line, x + 1/x = 3: patterns with a solution = brute count, p = 5..29:", ok)
ok, half = True, True
for p in primes(5, 30):
    c = count(Constraint(Mesh(2), 1), p)
    brute = sum(1 for x in range(1, p) for y in range(1, p) if (x + pow(x, -1, p) + y + pow(y, -1, p) - 5) % p == 0)
    ok &= c["patterns"] == brute
    half &= c["fields"] == 2 * brute
print("   plane, x + 1/x + y + 1/y = 5: patterns = brute count:", ok, "; two independent fields per pattern:", half)
f6 = eta_product([(1, 2), (2, 2), (3, 2), (6, 2)], 20)
E24 = eta_product([(2, 1), (4, 1), (6, 1), (12, 1)], 20)
ok = True
for p in primes(5, 8 if quick else 14):
    c = count(Constraint(Mesh(4), 0), p)
    law = p ** 3 - 4 * p * p + 3 * p - 7 - f6[p] - 3 * p * E24[p]
    ok &= c["patterns"] == law
    print(f"   4D massless, p = {p}: patterns {c['patterns']}, count law {law}, fields {c['fields']}")
print("   4D massless: patterns = p^3 - 4p^2 + 3p - 7 - a_p(f) - 3p a_p(E):", ok)

print("C. plane, modulo a multivector q = a + b e12 (q times its reverse = p)")
m = Mesh(2)
for kind in ("scalar", "volume"):
    con = Constraint(m, 1, kind)
    for p in (5, 13, 17):
        whole = count(con, p)
        seen = {}
        for q in scale_turns(m, p):
            c = count(con, p, q)
            seen.setdefault((c["patterns"], c["fields"], c["parts"]), []).append(m.show(q))
        print(f"   mass as {kind}, p = {p}: modulo p: {whole}")
        for (pt, fl, parts), qs in seen.items():
            print(f"        modulo q: patterns {pt}, fields {fl}, parts counted {parts}   for q in {qs[:4]}{' ...' if len(qs) > 4 else ''}")
