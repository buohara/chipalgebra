"""The mesh method (meshga.py) against independent references (references.py).

T1  Fields without interactions.
    a. Count of patterns carrying a solution: field count (rank of K modulo p) = fast count.
    b. The L-function coefficients read off the mesh counts = the known L-functions, all primes < 200.
    c. Values: the L-value formula against the average over patterns on the infinite mesh (Bessel
       integrals, no primes) and on a finite mesh (direct sum).
T2  4D one-loop tadpole: L-value formula against the published Z0.
T3  2D Ising: Onsager's formula against the mesh (plane, c = 2(s + 1/s), s = sinh 2K).
T4  2D gauge fields, T5  3D Ising: reference values (the mesh side is not built yet).
T6  One-loop two-point function: our B0 against published LoopTools output; then the bubble on the
    4D mesh, as the spacing shrinks, against the continuum B0 (differences, which need no regulator).
"""
import sys

import mpmath as mp
import cypari

import references as ref
from meshga import Constraint, Mesh, bessel_average, count, count_fast, mesh_average, primes
from mesh4d import eta_product

pari = cypari.pari
pari.allocatemem(2 * 10 ** 9)
pari.default("realprecision", 45)
mp.mp.dps = 30
quick = "--quick" in sys.argv
results = []


def report(name, ok, detail=""):
    results.append((name, ok))
    print(f"   [{'ok' if ok else 'FAIL'}] {name}  {detail}")


print("T1a. field count (rank of K) = fast count")
cases = [("line, mass 1", Mesh(1), 1), ("plane, mass 1", Mesh(2), 1), ("plane, massless", Mesh(2), 0),
         ("plane, mass 1, one time direction", Mesh(2, (0,)), 1), ("3D, mass 1", Mesh(3), 1),
         ("4D, massless", Mesh(4), 0), ("4D, mass 1, one time direction", Mesh(4, (0,)), 1)]
for name, mesh, m in cases:
    con = Constraint(mesh, m)
    ps = [5, 7, 11] if mesh.n < 4 else [5, 7]
    report(name, all(count(con, p)["patterns"] == count_fast(con, p) for p in ps), f"p = {ps}")

print("T1b. L-function coefficients from the mesh counts, primes 5..199")
P = primes(5, 200)
line = Constraint(Mesh(1), 1)
report("line c = 3: N_p - 1 = (5/p)", all(count_fast(line, p) - 1 == int(pari(f"kronecker(5,{p})")) for p in P))
plane = Constraint(Mesh(2), 1)
pari("E5=ellinit(ellfromeqn(x^2*y + y + x*y^2 + x - 5*x*y))")
report("plane c = 5: p - 3 - N_p = a_p of the curve (conductor %s; good primes)" % pari("ellglobalred(E5)[1]"),
       all(p - 3 - count_fast(plane, p) == int(pari(f"ellap(E5,{p})")) for p in P if 15 % p))
plane0 = Constraint(Mesh(2), 0)
report("plane c = 4 (massless): p - 3 - N_p = (-4/p)",
       all(p - 3 - count_fast(plane0, p) == int(pari(f"kronecker(-4,{p})")) for p in P))
f6 = eta_product([(1, 2), (2, 2), (3, 2), (6, 2)], 200)
c4, c2 = Constraint(Mesh(4), 0), Constraint(Mesh(2), 2)        # 2D with c = 8: m^2 = 4
ok = True
for p in (P[:12] if quick else P):
    aE = p - 3 - count_fast(c2, p)
    ok &= p ** 3 - 4 * p * p + 3 * p - 7 - 3 * p * aE - count_fast(c4, p) == f6[p]
report("4D massless: a_p from counts = coefficients of eta(t)^2 eta(2t)^2 eta(3t)^2 eta(6t)^2", ok)
from wzh_lfunction import bad, t as t_old
for name, M in (("W", 18), ("Z", 21), ("Higgs", 32)):
    cM, cE = Constraint(Mesh(4), (M - 8) ** 0.5), Constraint(Mesh(2), (M - 4) ** 0.5)
    good = [p for p in primes(5, 60) if p not in bad(M)]
    report(f"{name} (u1+..+u4 = {M}): mesh count = count law with the old t_p",
           all(count_fast(cM, p) == p ** 3 - 4 * p * p + 4 * p - 7 - t_old(p, 1, M) - 3 * p * (p - 3 - count_fast(cE, p)) for p in good),
           f"p = {good[0]}..{good[-1]}")

print("T1c. values: L-value formula, infinite mesh (Bessel), finite mesh (direct sum)")
L5 = mp.mpf(str(pari("lfun(lfuncreate(5),1)")))
LE2 = mp.mpf(str(pari("lfun(E5,2)")))
pari("Lf=lfuncreate(lfunetaquo([1,2;2,2;3,2;6,2]))")
Lf2, Lf4 = mp.mpf(str(pari("lfun(Lf,2)"))), mp.mpf(str(pari("lfun(Lf,4)")))
Lchi4 = mp.mpf(str(pari("lfun(lfuncreate(-4),2)")))
rows = [("line c = 3, free energy", line, "log", mp.sqrt(5) * L5, 4096),
        ("plane c = 5, free energy", plane, "log", 45 * LE2 / (2 * mp.pi ** 2), 512),
        ("plane c = 4, spanning-tree growth", plane0, "log", 4 * Lchi4 / mp.pi, 512),
        ("4D massless, spanning-tree growth", c4, "log", 162 * Lf4 / mp.pi ** 4 + 14 * mp.zeta(3) / (3 * mp.pi ** 2), 40),
        ("4D massless, tadpole Z0", c4, "inv", 3 * Lf2 / mp.pi ** 2, 40)]
for name, con, what, lval, Lmesh in rows:
    inf = bessel_average(con, what, dps=25)
    fin = mesh_average(con, Lmesh, what)
    digits = int(-mp.log10(abs(inf - lval) / abs(lval))) if inf != lval else 25
    report(name, digits >= 20, f"L-formula {mp.nstr(lval, 18)}  infinite mesh {mp.nstr(inf, 18)}  ({digits} digits)  {Lmesh}^{con.mesh.n} mesh {fin:.6f}")

print("T2. 4D tadpole against the published constant")
z0 = 3 * Lf2 / mp.pi ** 2
report("Z0 = (3/pi^2) L(f,2)", mp.nstr(z0, 18) == ref.Z0_PUBLISHED[:20], f"{mp.nstr(z0, 18)}  published {ref.Z0_PUBLISHED}")

print("T3. 2D Ising: Onsager against the mesh (plane free energy at c = 2(s + 1/s))")
for s, fc in ((2, 45 * LE2 / (2 * mp.pi ** 2)), (1, 4 * Lchi4 / mp.pi)):
    K = mp.asinh(s) / 2
    mesh_side = mp.log(2) + (mp.log(mp.mpf(s) / 2) + fc) / 2
    ons = ref.onsager(K).real
    report(f"sinh 2K = {s}", abs(mesh_side - ons) < mp.mpf(10) ** -20, f"mesh/L-value {mp.nstr(mesh_side, 18)}  Onsager {mp.nstr(ons, 18)}")
print(f"        (at the transition the published closed form is ln2/2 + 2G/pi = {mp.nstr(ref.onsager_critical(), 18)})")

print("T4. 2D gauge fields: rotors on the edges, Monte Carlo on a 16 x 16 periodic mesh, against the exact plaquette")
from meshga import GaugeConstraint, count_gauge, plaquette_average
for group, exact in (("U1", ref.plaquette_u1), ("SU2", ref.plaquette_su2)):
    for b in (1, 2, 4):
        mean, err = plaquette_average(2, 16, group, b, sweeps=800 if quick else 1500, burn=200, seed=b)
        ex = float(exact(b))
        report(f"{group} plaquette, beta = {b}", abs(mean - ex) < 3 * err + 1e-4, f"mesh {mean:.4f} +- {err:.4f}   exact {ex:.4f}")
print("T4b. the constraint in a background of turns on the edges (for counting): same array as ga.nabla")
import numpy as np
import sympy as sp
import ga
rot = lambda a: np.array(sp.Matrix(3, 3, lambda r, c: (1 if r == c == a else 0) + (1 if (r, c) == ((a + 2) % 3, (a + 1) % 3) else 0) - (1 if (r, c) == ((a + 1) % 3, (a + 2) % 3) else 0)).tolist(), dtype=np.int64)
gc = GaugeConstraint(Mesh(2), [rot(0), rot(1)], mass=1)
X1, X2 = sp.symbols("X1 X2")
ref_arr = ga.nabla(2, [X1, X2], turns=[sp.Matrix(rot(0)), sp.Matrix(rot(1))]) + sp.eye(12)
pt = (3, 5, 7)
Xn = np.array([[pt[0], pt[1]]]); Xin = np.array([[pow(pt[0], -1, 11), pow(pt[1], -1, 11)]])
mine = gc.K(Xn, Xin, 11)[0]
theirs = np.array(ref_arr.subs({X1: sp.Integer(pt[0]), X2: sp.Integer(pt[1])}).applyfunc(lambda e: sp.Rational(e).p * pow(int(sp.Rational(e).q), -1, 11) % 11).tolist(), dtype=np.int64)
report("K with turns = ga.nabla with turns + mass (mod 11, one pattern)", (mine % 11 == theirs % 11).all())
flat = GaugeConstraint(Mesh(2), [np.eye(3, dtype=np.int64)] * 2, mass=1)
report("no turns: counts = 3 x the plain counts", all(count_gauge(flat, p)["fields"] == 3 * count(Constraint(Mesh(2), 1), p)["fields"] for p in (5, 7, 11)))
print("        quarter turns about two different axes (flux through every face), mass 1:",
      {p: count_gauge(gc, p) for p in (5, 7, 11, 13)})
print("T5. 3D Ising transition (reference only): K_c = %.9f(5)" % ref.KC_3D_ISING[0])

print("T6. one-loop two-point function")
args, pub = ref.B0_LOOPTOOLS_EXAMPLE
ours = ref.B0(*args)
report("our B0 = LoopTools B0(1000, 50, 80)", abs(ours - pub) < 2e-3, f"{mp.nstr(ours, 8)} vs {pub}")
mp.mp.dps = 20
mW2, mZ2, mH2 = 10, 13, 24                                   # masses squared, in units fixed by the mesh at s = 1


def bubble(A, B):
    """16 pi^2 * average over patterns of 1/((A + D)(B + D)) on the 4D mesh, D = sum (2 - u_i)"""
    G = lambda m2: bessel_average(Constraint(Mesh(4), mp.sqrt(m2)), "inv", dps=18)
    return 16 * mp.pi ** 2 * (G(A) - G(B)) / (B - A)


cont = ref.B0(0, mW2, mH2).real - ref.B0(0, mZ2 + 1e-12, mZ2).real
print(f"        continuum B0(0; W, H) - B0(0; Z, Z) = {mp.nstr(cont, 10)}")
prev = None
for k in range(0, 10 if not quick else 4):
    a2 = mp.mpf(4) ** -k                                     # spacing squared, relative
    lat = bubble(mW2 * a2, mH2 * a2) - bubble(mZ2 * a2, mZ2 * a2 * (1 + mp.mpf(10) ** -8))
    print(f"        spacing^2 = 4^-{k}: mesh {mp.nstr(lat, 10)}   difference from continuum {mp.nstr(lat - cont, 4)}")
    prev = lat
report("mesh bubble -> continuum B0 as the spacing shrinks", abs(prev - cont) < (1e-1 if quick else 1e-3))

print("T7. the loop with two propagators from prime counts (plane, zero outside momentum)")
mp.mp.dps = 30
FRAC = {5: mp.mpf(1) / 2, 6: mp.mpf(1) / 2, 7: mp.mpf(1) / 4, 8: mp.mpf(1) / 2, 9: mp.mpf(1) / 4, 10: mp.mpf(1) / 8}


def tadpole_from_counts(c):
    """single-propagator loop at c = 4 + m^2: (fraction) L(E_c twisted by -4, 1)/pi, E_c the curve whose a_p are the counts"""
    pari(f"Ec=ellinit(ellfromeqn(x^2*y + y + x*y^2 + x - {c}*x*y))")
    N = int(pari("ellglobalred(Ec)[1]"))
    m2 = c - 4
    assert all(p - 3 - count_fast(Constraint(Mesh(2), m2 ** 0.5), p) == int(pari(f"ellap(Ec,{p})")) for p in primes(5, 100) if N % p)
    return FRAC[c] * mp.mpf(str(pari("lfun(ellinit(elltwist(Ec,-4)),1)"))) / mp.pi


for c in FRAC:
    G = bessel_average(Constraint(Mesh(2), mp.sqrt(c - 4)), "inv", dps=30)
    report(f"tadpole at c = {c}", abs(tadpole_from_counts(c) - G) < mp.mpf(10) ** -25, f"{mp.nstr(G, 15)}")
for c1, c2 in ((5, 7), (6, 9), (8, 10)):
    lval = (tadpole_from_counts(c1) - tadpole_from_counts(c2)) / (c2 - c1)
    Lm = 1024
    import numpy as np
    t_ = (np.arange(Lm) + 0.5) * 2 * np.pi / Lm
    uv = (2 * np.cos(t_)[:, None] + 2 * np.cos(t_)[None, :]).reshape(-1)
    direct = float(np.mean(1 / ((c1 - uv) * (c2 - uv))))
    report(f"loop with masses c = {c1}, {c2}", abs(float(lval) - direct) < 1e-10, f"from L-values {mp.nstr(lval, 15)}   direct sum on 1024^2 mesh {direct:.15f}")

print()
print(f"{sum(ok for _, ok in results)} of {len(results)} checks pass")
