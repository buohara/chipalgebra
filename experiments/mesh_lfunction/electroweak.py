"""The electroweak fields on the four-dimensional mesh, to second order about the Higgs vacuum.

Cells and what they carry (after the DSTA note: dF = 0 on volumes, delta F = J on edges):
    vertex   Higgs field phi: an even multivector 1, e2e3, e3e1, e1e2 of an internal 3D algebra
    edge     potentials: W, a bivector (three parts, turning phi from the left, strength g), and
             B, one number (turning phi from the right in the e1e2 plane, strength g')
    face     field strengths F = dW, dB: the flux of the potential round the face
    volume   the primal constraint dF = 0
    edge     the dual constraint delta F = J, with J the Higgs current (the leak)

A. The leak. On an edge phi changes by  d phi + (g/2) W phi - (g'/2) phi B e1e2.  At phi = v:
   which combinations of W and B leak (get a mass), and which does not (the photon).
B. The whole second-order action on a wave of the 4D mesh, as one array (16 potential parts on the
   edges and 4 Higgs parts on the vertex, per site): its eigenvalues are
   k^2 (photon), k^2 + M_W^2, k^2 + M_Z^2, k^2 + m_H^2, with k^2 = 8 - u1 - u2 - u3 - u4.
C. Whole-number masses: g^2 : g'^2 = 10 : 3 (sin^2 theta = 3/13), M_W^2 = 10, M_Z^2 = 13, m_H^2 = 24.
   The equations u1 + u2 + u3 + u4 = 8, 18, 21, 32 counted modulo p; closed walks against counts.
D. The energy of the vacuum to one loop: polarizations times half the free energy of each field.
"""
import math
from math import comb

import numpy as np
import sympy as sp

import ga
from mesh4d import T, eta_product, primes

print("A. the leak: phi -> (g/2) W phi - (g'/2) phi B e1e2 at phi = v")
g, gp, v = sp.symbols("g g' v", positive=True)
SIG = [1, 1, 1]
EVEN = [0b000, 0b110, 0b101, 0b011]                     # 1, e2e3, e3e1, e1e2
NAMES = ["1", "e2e3", "e3e1", "e1e2"]


def even_vec(mask, sign=1):
    out = sp.zeros(4, 1)
    out[EVEN.index(mask)] = sign
    return out


phi0 = 0b000
cols = []
for B_ in (0b110, 0b101, 0b011):                         # W1, W2, W3 act from the left
    s, m = ga.sign_mul(B_, phi0, SIG)
    cols.append(g / 2 * v * even_vec(m, s))
s, m = ga.sign_mul(phi0, 0b011, SIG)                      # B acts from the right, in the e1e2 plane
cols.append(-gp / 2 * v * even_vec(m, s))
D = sp.Matrix.hstack(*cols)                               # rows: parts of phi; columns: W1, W2, W3, B
mass2 = sp.simplify(D.T * D)
print("   mass-squared array on (W1, W2, W3, B):", mass2.tolist())
print("   eigenvalues:", {sp.factor(k): n for k, n in mass2.eigenvals().items()})
print("   no leak (photon) along (0, 0, g', g):", sp.simplify(mass2 * sp.Matrix([0, 0, gp, g])) == sp.zeros(4, 1))

print("B. the second-order action on a wave of the 4D mesh")
num = {g: math.sqrt(10), gp: math.sqrt(3), v: 2.0}
Dn = np.array(D.subs(num)).astype(float)
MW2, MZ2, mH2 = 10.0, 13.0, 24.0
rng = np.random.default_rng(1)
th = rng.uniform(0.3, 2.8, 4)
Xn = np.exp(1j * th)
grade = lambda k: [a for a in range(16) if ga.grade(a) == k]
cob = sum((np.array(ga.wedge(4, i)).astype(float) * (Xn[i] - 1) for i in range(4)), np.zeros((16, 16), dtype=complex))
d0 = cob[np.ix_(grade(1), grade(0))]                      # vertex -> edges   (4 x 1)
d1 = cob[np.ix_(grade(2), grade(1))]                      # edges -> faces    (6 x 4)
rows = []
for a in range(4):                                        # faces: flux of each potential
    blk = np.zeros((6, 20), dtype=complex)
    blk[:, 4 * a:4 * a + 4] = d1
    rows.append(blk)
for c in range(4):                                        # edges: change of each Higgs part, with the leak
    blk = np.zeros((4, 20), dtype=complex)
    for a in range(4):
        blk[:, 4 * a:4 * a + 4] = Dn[c, a] * np.eye(4)
    blk[:, 16 + c] = d0[:, 0]
    rows.append(blk)
h = np.zeros((1, 20), dtype=complex)
h[0, 16] = math.sqrt(mH2)
rows.append(h)                                            # vertex: the Higgs's own mass
Bm = np.vstack(rows)
ev = np.sort(np.linalg.eigvalsh(Bm.conj().T @ Bm))
k2 = float(np.sum(2 - 2 * np.cos(th)))
pred = np.sort([0] * 4 + [k2] * 3 + [k2 + MW2] * 8 + [k2 + MZ2] * 4 + [k2 + mH2])
print(f"   k^2 = {k2:.4f};  eigenvalues equal 0 (x4, choice of dials), k^2 (x3), k^2+10 (x8), k^2+13 (x4), k^2+24 (x1):", np.allclose(ev, pred))

print("C. counts modulo p:  N_p = p^3 - 4p^2 + 6p - 4 + T_p  for  u1 + u2 + u3 + u4 = M")
domb = lambda n: sum(comb(n, k) ** 2 * comb(2 * k, k) * comb(2 * n - 2 * k, n - k) for k in range(n + 1))
W = [0 if k % 2 else comb(k, k // 2) * domb(k // 2) for k in range(64)]
P = [p for p in primes(5, 62)]
f6 = eta_product([(1, 2), (2, 2), (3, 2), (6, 2)], 64)
for name, M in (("photon", 8), ("W", 18), ("Z", 21), ("Higgs", 32)):
    ps = [p for p in P if M % p]
    Ts = [T(p, M, 4) for p in ps]
    walks = all((-(t + 3) - sum(W[k] * pow(M, -k, p) for k in range(p))) % p == 0 for p, t in zip(ps, Ts))
    print(f"   {name:6s} M = {M:2d}:  T_p (p = {ps[0]}..{ps[5]}) = {Ts[:6]};   -(T_p + 3) = closed walks shorter than p, mod p: {walks}")
print("   photon: T_p = -3 - a_p(f) - 3p(1 + a_p(E)), f of weight 4 and level 6, E the curve u + v = 8:",
      all(T(p, 8, 4) == -3 - f6[p] - 3 * p * (-T(p, 8, 2)) for p in P))

print("D. vacuum energy to one loop, per site of the mesh")
import mpmath as mp
mp.mp.dps = 30


def f4(M):
    """average of log(M - u1 - u2 - u3 - u4), M > 8, from closed walks"""
    tot, n = mp.log(M), 1
    while True:
        term = mp.mpf(comb(2 * n, n) * domb(n)) / (2 * n * mp.mpf(M) ** (2 * n))
        tot -= term
        if term < mp.mpf(10) ** -28:
            return tot
        n += 1


photon = mp.mpf("1.999707644517312559687899304023")        # mesh4d.py
parts = {"photon (2 polarizations)": 2 * photon / 2, "W+ and W- (3 each)": 6 * f4(18) / 2, "Z (3)": 3 * f4(21) / 2, "Higgs (1)": f4(32) / 2}
for k, val in parts.items():
    print(f"   {k:26s} {mp.nstr(val, 15)}")
print(f"   f4(18) = {mp.nstr(f4(18), 20)}, f4(21) = {mp.nstr(f4(21), 20)}, f4(32) = {mp.nstr(f4(32), 20)}")
print("   total:", mp.nstr(sum(parts.values()), 15))
