"""The equation of a field in the SU(2) quarter-turn background on the 4D mesh, derived from the mesh (GA, GC).

Cells and field. The 4D mesh has 16 cells per site (1 vertex, 4 edges, 6 faces, 4 volumes, 1 four-cell), the
basis k-vectors of the mesh algebra. The field is a multivector on all 16 cells, and each part of it is a doublet:
an even multivector 1, i, j, k of an internal 3D algebra (a quaternion; i = e2e3, j = e3e1, k = e1e2 there).
The background puts a turn on every edge of direction a = 1, 2, 3, the rotor R_a = cos t + q_a sin t with
q_1, q_2, q_3 = i, j, k acting on the doublet from the left, and no turn on direction 4. The quarter-turn field
is t = pi/4:  R_a = (1 + q_a)/sqrt 2.

Operator. The mesh derivative of ga.py with turns, on a wave with step factors X_i:
    D = sum_i  wedge_i (X_i R_i - 1) + contract_i (1 - (X_i R_i)^-1).
The field equation is D^2 psi = mu psi (mu = mass squared; mu = 0 without mass).

What the script checks.
  A. The turns: two coboundary steps from a vertex to a face leave the commutator of the two turns (the flux),
     [R_a, R_b] = 2 sin^2 t q_c. The turns generate a group of 48 rotors (the binary octahedral group).
  B. Vertex field alone (the doublet on vertices with the vertex part of D^2, which is sum_i (T_i + T_i^-1 - 2)):
         K = lam + 6 - s cos t - (q.d) sin t,   lam = mu - w^2 (u4 - 2),   s = u1 + u2 + u3,  d_a = X_a - 1/X_a
         K K~ = (lam + 6 - s cos t)^2 + sin^2 t (d1^2 + d2^2 + d3^2).
     Limit t -> 0: (lam + 6 - s)^2, two copies of the free equation. Sign: K = M - hopping, so large M has no wave.
  C. The real field (all 16 cells). D^2 does not keep the vertex part to itself: the flux sends it to faces.
     On all cells D^2 has two blocks, each on half of the 64 parts:
         A:  (lam + 6 - 2 sin^2 t - s cos t)^2 + sin^2 t |d|^2 = 0
         B:  (lam + 6 + 2 sin^2 t - s cos t)^2 + sin^2 t |d|^2 = 16 sin^4 t
     Checked exactly modulo a prime at t = pi/4 (identity and multiplicities) and in floating point at other t.
     Block A is the vertex equation with lam raised by 2 sin^2 t (the flux shifts the mass). Block B is new.
  D. Whole-number forms at t = pi/4 (r = u1^2 + u2^2 + u3^2, so |d|^2 = r - 12):
     weighted, w^2 = 1/sqrt 2 (the form of the notes; the fourth direction has its own step weight):
         A: (M - s - u4)^2 + r = 12, M = sqrt2 (mu + 5) + 2;   B: (M - s - u4)^2 + r = 20, M = sqrt2 (mu + 7) + 2
         vertex field alone: (M - s - u4)^2 + r = 12 with M = sqrt2 (mu + 6) + 2.
     isotropic, w = 1 (all four directions alike), with step factors Y_a = X_a / sqrt 2, v_a = 2 Y_a + 1/Y_a:
         A: (2 (M - u4) - v1 - v2 - v3)^2 + sum v_a^2 = 24, M = mu + 7;   B: the same with 40, M = mu + 9.
  E. Where the equation degenerates (singular points on the torus), for the conductor part: the list of special M
     for c = 12 and c = 20, each verified by exhibiting the singular point, and the list compared with a search
     over all M modulo small primes.
  F. The band edge read from the list: the largest M with a wave of unit step factors is 2 + 4 sqrt 3 (c = 12),
     against a direct search on the mesh.

Run:  python3 mining/su2-background/equation.py        (about 10 seconds)
"""
import itertools
import os
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "experiments", "mesh_lfunction"))
sys.path.insert(0, HERE)
import ga  # noqa: E402
from meshga import rank_mod  # noqa: E402
from route import count  # noqa: E402
import su2count  # noqa: E402

# ---- the internal algebra: left multiplication by 1, i, j, k on a doublet with parts (1, i, j, k)
def left_mult(a):
    """4 x 4 whole-number array of q -> a q for the quaternion a = (a0, a1, a2, a3)"""
    a0, a1, a2, a3 = a
    return np.array([[a0, -a1, -a2, -a3], [a1, a0, -a3, a2], [a2, a3, a0, -a1], [a3, -a2, a1, a0]])


ONE = left_mult((1, 0, 0, 0))
Q = [left_mult((0, 1, 0, 0)), left_mult((0, 0, 1, 0)), left_mult((0, 0, 0, 1))]

print("A. the turns")
t = sp.Symbol("t", real=True)
Rs = [sp.cos(t) * sp.Matrix(ONE) + sp.sin(t) * sp.Matrix(q) for q in Q]
for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    comm = sp.simplify(Rs[a] * Rs[b] - Rs[b] * Rs[a] - 2 * sp.sin(t) ** 2 * sp.Matrix(Q[c]))
    print(f"   [R_{a + 1}, R_{b + 1}] = 2 sin^2 t q_{c + 1}: {comm == sp.zeros(4)}")
X = sp.symbols("X1:5")
R4 = [r.subs(t, sp.pi / 4) for r in Rs] + [sp.Matrix(ONE)]
cob = sum((sp.kronecker_product(ga.wedge(4, i), X[i] * R4[i] - sp.eye(4)) for i in range(4)), sp.zeros(64))
two = cob * cob
for a, b in ((0, 1), (0, 2), (1, 2), (0, 3)):
    face = (1 << a) | (1 << b)
    blk = sp.simplify(two[4 * face:4 * face + 4, 0:4] / (X[a] * X[b]))
    comm = sp.simplify(R4[a] * R4[b] - R4[b] * R4[a])
    name = "0" if comm == sp.zeros(4) else "a unit bivector q_c"
    print(f"   plane {a + 1}{b + 1}: vertex -> face by two coboundary steps = +-[R_a, R_b] X_a X_b:"
          f" {blk == comm or blk == -comm};  commutator = {name}")
gens = [np.array(r.evalf(), dtype=float) for r in R4[:3]]
group = [np.eye(4)]
grew = True
while grew:
    grew = False
    for g in list(group):
        for h in gens:
            n = g @ h
            if not any(np.allclose(n, e) for e in group):
                group.append(n)
                grew = True
face = gens[0] @ gens[1] @ gens[0].T @ gens[1].T
print(f"   the turns generate {len(group)} rotors; the rotor round a face has scalar part {face[0, 0]:.3f}"
      f" (a turn of 120 degrees)")

print("B. the vertex field alone")
u = [x + 1 / x for x in X]
d = [x - 1 / x for x in X]
s3 = u[0] + u[1] + u[2]
lam = sp.Symbol("lam")
D3 = ga.nabla(3, X[:3], turns=Rs)
D3sq_vertex = (D3 * D3)[0:4, 0:4].applyfunc(sp.simplify)
hop = sum((u[a] * sp.cos(t) * sp.Matrix(ONE) + d[a] * sp.sin(t) * sp.Matrix(Q[a]) for a in range(3)), sp.zeros(4))
print("   vertex part of D^2 = sum_a (T_a + T_a^-1 - 2) = s cos t + (q.d) sin t - 6:",
      (D3sq_vertex - (hop - 6 * sp.eye(4))).applyfunc(sp.simplify) == sp.zeros(4))
K = lam * sp.eye(4) - (hop - 6 * sp.eye(4))
Krev = lam * sp.eye(4) - (sum((u[a] * sp.cos(t) * sp.Matrix(ONE) - d[a] * sp.sin(t) * sp.Matrix(Q[a])
                                for a in range(3)), sp.zeros(4)) - 6 * sp.eye(4))
normA = (lam + 6 - s3 * sp.cos(t)) ** 2 + sp.sin(t) ** 2 * sum(x ** 2 for x in d[:3])
print("   K K~ = (lam + 6 - s cos t)^2 + sin^2 t |d|^2 (a number):",
      (K * Krev - normA * sp.eye(4)).applyfunc(sp.simplify) == sp.zeros(4))
print("   limit t -> 0: K K~ = (lam + 6 - s)^2, two copies of the free equation lam + 6 = s:",
      sp.simplify(normA.subs(t, 0) - (lam + 6 - s3) ** 2) == 0)
M = sp.Symbol("M")
r3 = sum(x ** 2 for x in u[:3])
# with w^2 = 1/sqrt 2: lam = mu - (u4 - 2)/sqrt 2 and M = sqrt2 (mu + 6) + 2, so sqrt2 (lam + 6) = M - u4
whole = sp.simplify(2 * normA.subs(t, sp.pi / 4).subs(lam, (M - u[3]) / sp.sqrt(2) - 6) - ((M - s3 - u[3]) ** 2 + r3 - 12))
print("   t = pi/4, fourth-direction weight 1/sqrt 2:  2 K K~ = (M - s - u4)^2 + r - 12:", whole == 0)
print("   sign: at X = 1 the equation reads (M - 8)^2 = 0. On unit step factors M = s + u4 +- 2 sqrt(sum sin^2 theta_a),",
      "which is at most 2 + 4 sqrt 3: no wave exists above that M (part F)")

print("C. the real field: all cells")
P = 10007                                                    # 10007 = 7 modulo 8, so 2 is a square
root2 = next(x for x in range(P) if x * x % P == 2)
inv = lambda x: pow(int(x), -1, P)
W4 = [np.array(ga.wedge(4, i)).astype(np.int64) for i in range(4)]
C4 = [np.array(ga.contract(4, i)).astype(np.int64) for i in range(4)]


def D_mod(x):
    """the mesh derivative of ga.py with the quarter turns on directions 1, 2, 3, modulo P, at steps x (4,)"""
    out = np.zeros((64, 64), dtype=np.int64)
    for i in range(4):
        if i < 3:
            T = x[i] * inv(root2) % P * (ONE + Q[i]) % P
            Ti = inv(x[i]) * inv(root2) % P * (ONE - Q[i]) % P
        else:
            T, Ti = x[i] * ONE % P, inv(x[i]) * ONE % P
        out += np.kron(W4[i], (T - ONE) % P) + np.kron(C4[i], (ONE - Ti) % P)
    return out % P


rng = np.random.default_rng(0)
okA = okB = okAB = True
nullA, nullB = set(), set()
for trial in range(40):
    x = rng.integers(2, P - 1, 4)
    Dm = D_mod(x)
    D2 = Dm @ Dm % P
    uu = [(int(v) + inv(v)) % P for v in x]
    s, r = sum(uu[:3]) % P, sum(v * v for v in uu[:3]) % P
    Id = np.eye(64, dtype=np.int64)
    # all four directions alike: lam = D^2 - (u4 - 2); 2 x block A = (sqrt2 (lam + 5) - s)^2 + r - 12
    L = (D2 - (uu[3] - 2) * Id) % P                          # D^2 = (its part in directions 1, 2, 3) + u4 - 2
    a1 = (root2 * (L + 5 * Id) - s * Id) % P
    b1 = (root2 * (L + 7 * Id) - s * Id) % P
    PA = (a1 @ a1 + (r - 12) * Id) % P
    PB = (b1 @ b1 + (r - 20) * Id) % P
    okAB &= not ((PA @ PB) % P).any()
    nullA.add(64 - int(rank_mod(PA[None], P)[0]))
    nullB.add(64 - int(rank_mod(PB[None], P)[0]))
print(f"   modulo {P}, 40 random waves: (block A)(block B) applied to D^2 is zero: {okAB};"
      f" parts obeying A: {sorted(nullA)}, obeying B: {sorted(nullB)}, of 64")
qi = np.array([[1j, 0], [0, -1j]]); qj = np.array([[0, 1], [-1, 0]], dtype=complex); qk = qi @ qj
W3 = [np.array(ga.wedge(3, i)).astype(float) for i in range(3)]
C3 = [np.array(ga.contract(3, i)).astype(float) for i in range(3)]
worst = 0.0
for th in (0.0, 0.2, 0.5, np.pi / 4, 1.0, np.pi / 2):
    for trial in range(5):
        x = rng.uniform(0.3, 3, 3) * rng.choice([-1, 1], 3)
        Dn = np.zeros((16, 16), dtype=complex)
        for i, q in enumerate((qi, qj, qk)):
            T = x[i] * (np.cos(th) * np.eye(2) + np.sin(th) * q)
            Dn += np.kron(W3[i], T - np.eye(2)) + np.kron(C3[i], np.eye(2) - np.linalg.inv(T))
        ev = np.linalg.eigvals(Dn @ Dn)
        uu, dd = x + 1 / x, x - 1 / x
        c, sn, d2 = np.cos(th), np.sin(th), (dd ** 2).sum()
        A = [c * uu.sum() - 6 + 2 * sn ** 2 + sg * np.sqrt(complex(-sn ** 2 * d2)) for sg in (1, -1)]
        B = [c * uu.sum() - 6 - 2 * sn ** 2 + sg * np.sqrt(complex(-sn ** 2 * d2 + 16 * sn ** 4)) for sg in (1, -1)]
        pred = np.array((A + B) * 4)
        for e in ev:
            k = int(np.argmin(np.abs(pred - e)))
            worst = max(worst, abs(pred[k] - e))
            pred = np.delete(pred, k)
print(f"   any turn angle (6 angles, 5 waves each): the 16 values of D^2 in three directions are the roots of A and"
      f" of B, four times each; largest error {worst:.1e}")
print("   t -> 0: both blocks become (lam + 6 - s)^2 = 0, the free equation on every cell")

print("D. whole-number forms at t = pi/4")
Y = sp.symbols("Y1:4")
v = [2 * y + 1 / y for y in Y]
mu = sp.Symbol("mu")
for name, shift, c0 in (("A", 2 * sp.sin(t) ** 2, 0), ("B", -2 * sp.sin(t) ** 2, 16 * sp.sin(t) ** 4)):
    blk = ((lam + 6 - shift - s3 * sp.cos(t)) ** 2 + sp.sin(t) ** 2 * sum(x ** 2 for x in d[:3]) - c0).subs(t, sp.pi / 4)
    const = {"A": 12, "B": 20}[name]
    Mw = sp.sqrt(2) * (mu + {"A": 5, "B": 7}[name]) + 2
    wtd = sp.simplify(2 * blk.subs(lam, mu - (u[3] - 2) / sp.sqrt(2)) - ((Mw - s3 - u[3]) ** 2 + r3 - const))
    Mi = mu + {"A": 7, "B": 9}[name]
    iso = 4 * blk.subs(lam, mu - (u[3] - 2)).subs({X[a]: sp.sqrt(2) * Y[a] for a in range(3)})
    iso = sp.simplify(iso - ((2 * (Mi - u[3]) - sum(v)) ** 2 + sum(x ** 2 for x in v) - 2 * const))
    print(f"   block {name}: weighted form (M - s - u4)^2 + r = {const} with M = sqrt2 (mu + {5 if name == 'A' else 7}) + 2:"
          f" {wtd == 0};  isotropic form (2 (M - u4) - sum v)^2 + sum v^2 = {2 * const} with M = mu +"
          f" {7 if name == 'A' else 9}: {iso == 0}")

print("E. where the equation degenerates")


def special_values(c):
    """special M of (M - s - u4)^2 + r = c: k step factors at +-1 (u = +-2), the others with u_a = sigma,
    X4 = +-1, sigma^2 = (c - 4k)/(4 - k); M = (4 - k) sigma + (sum of the +-2)"""
    out = {}
    for k in range(4):
        sig2 = sp.Rational(c - 4 * k, 4 - k)
        for sg in (1, -1):
            sigma = sg * sp.sqrt(sig2)
            for signs in itertools.product((2, -2), repeat=k + 1):
                Mv = sp.nsimplify(sp.expand((4 - k) * sigma + sum(signs)))
                uvals = list(signs[:k]) + [sigma] * (3 - k)
                # check: F = 0 and every derivative vanishes (u_a = sigma or X_a = +-1; X4 = +-1)
                F = (Mv - sum(uvals) - signs[k]) ** 2 + sum(x ** 2 for x in uvals) - c
                assert sp.simplify(F) == 0
                assert sp.simplify(Mv - sum(uvals) - signs[k] - sigma) == 0
                out.setdefault(k, set()).add(Mv)
    return out


def minpolys(c):
    Ms = sp.Symbol("M")
    polys = set()
    for k, vals in special_values(c).items():
        for val in vals:
            polys.add(sp.Poly(sp.minimal_polynomial(val, Ms), Ms))
    return sorted(polys, key=lambda f: (f.degree(), [int(x) for x in f.all_coeffs()]))


for c in (12, 20):
    sv = special_values(c)
    print(f"   c = {c}:")
    for k in (3, 2, 1, 0):
        vals = sorted(sv[k], key=lambda z: float(z))
        print(f"      {k} space step factors at +-1: M = " + ", ".join(str(z) for z in vals if float(z) >= 0) + "  (and negatives)")
print("   c = 12 has, for every M, 16 further double points: X_a = +-1 for a = 1, 2, 3 and u4 = M - 2 (sum of signs),"
      " where sigma = 0 (the two values of the doublet touch); c = 20 has none")


def singular_M(p, c):
    """all M modulo p for which the equation has a singular point with every X in the field of p elements,
    other than the 16 double points of c = 12 with sigma = 0, X4 not +-1"""
    inv_ = np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int64)
    x = np.arange(1, p)
    X1, X2, X3, X4 = (a.ravel() for a in np.meshgrid(x, x, x, x, indexing="ij"))
    U = [(a + inv_[a]) % p for a in (X1, X2, X3, X4)]
    Dd = [(a - inv_[a]) % p for a in (X1, X2, X3, X4)]       # zero where X = +-1
    out = set()
    for Mv in range(p):
        sig = (Mv - U[0] - U[1] - U[2] - U[3]) % p
        F = (sig * sig + U[0] ** 2 + U[1] ** 2 + U[2] ** 2 - c) % p
        ok = (F == 0) & ((sig * Dd[3]) % p == 0)
        for a in range(3):
            ok &= (((U[a] - sig) * Dd[a]) % p == 0)
        ok &= ~((sig == 0) & (Dd[3] != 0))                   # leave out the 16 standing double points
        if ok.any():
            out.add(Mv)
    return out


for c in (12, 20):
    polys = minpolys(c)
    agree, tried = 0, 0
    for p in (5, 7, 11, 13, 17, 19, 23):
        predicted = set()
        for f in polys:
            for Mv in range(p):
                if f.eval(Mv) % p == 0:
                    predicted.add(Mv)
        found = singular_M(p, c)
        tried += 1
        agree += found <= predicted
        missing = predicted - found
        print(f"      c = {c}, p = {p}: singular M found by search {sorted(found)};"
              f" all in the list: {found <= predicted}; in the list but not found over this field: {sorted(missing)}")
    print(f"   c = {c}: every singular M found by the search is a root of a listed special value modulo p at {agree} of {tried} primes")

print("F. the band edge")
th = np.linspace(0, np.pi, 181)
T1, T2, T3 = np.meshgrid(th, th, th, indexing="ij")
top = 2 * (np.cos(T1) + np.cos(T2) + np.cos(T3)) + 2 * np.sqrt(np.sin(T1) ** 2 + np.sin(T2) ** 2 + np.sin(T3) ** 2)
i = np.unravel_index(np.argmax(top), top.shape)
print(f"   largest M - u4 with a wave of unit step factors, search on a 181^3 mesh: {top.max():.6f} at angles"
      f" {np.degrees(th[i[0]]):.0f}, {np.degrees(th[i[1]]):.0f}, {np.degrees(th[i[2]]):.0f} degrees;"
      f"  4 sqrt 3 = {4 * np.sqrt(3):.6f}.  With u4 = 2: M = 2 + 4 sqrt 3 = {2 + 4 * np.sqrt(3):.6f}, a listed value")
print("   M = 8 (X = 1) is not the band edge: it is the end of the line of touching points, M in [4, 8]")
