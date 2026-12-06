"""Steps along any direction, and steps of prime size, for the field on all the cells of a square mesh.

A. No direction is special. Written out along x, the mesh equation (m + nabla) psi = 0 carries the
   field across one layer in two half steps, each of the form 1 + N with N N = 0 (so 1 + N = e^N):
       swept cells (x edges, faces)   <-  themselves + sums over the layer cells
       layer cells (vertices, y edges) <-  themselves + sums over the swept cells
   The step factor X of a wave is an eigenvalue of the layer map, and the characteristic equation
   of the layer map is the constraint. The same holds along y. With a direction whose unit vector
   squares to -1 the constraint changes one sign.
B. p steps are one step p sites long, modulo p. S = sum over the four neighbours on any periodic
   mesh: S^p = S(p), the sum over the four sites p away. Of the 4^p paths of p steps, all but the
   four straight ones fall into sets of p (turn the order of the steps round) with the same end.
C. On the mesh with p - 1 sites per side a step of p sites is a step of one site, so K^p = K for
   K = M - S, and K^(p-1) = (1 - S/M)^(p-1) is 1 on the fields that are not solutions and 0 on
   the solutions: rank(1 - K^(p-1)) = N_p.
D. The same for the first-order operator D = m + nabla on all the cells of that mesh:
   D^p = m + Q nabla with Q = (nabla^2)^((p-1)/2), Q = +1, -1 or 0 on each wave (0 where
   u + v = 4), and D^(p^2) = m + Q Q nabla, which is D wherever Q is not 0.
   Fields with D psi = 0 or (m - nabla) psi = 0: 2 N_p of each.
E. The layer map modulo p: T(Y)^p and T(Y^p) have the same characteristic polynomial.
F. Half a unit of flux through every face (steps carry signs and do not commute). p single steps
   are not one step p sites long. Taken in pairs they are: (S S)^p = S(p) S(p).
"""
import itertools
from collections import Counter

import numpy as np
import sympy as sp

# ---- A. the layer map ---------------------------------------------------------------------------
print("A. the mesh equation written out along one direction")
X, Y, m, lam = sp.symbols("X Y m lambda")
M = m ** 2 + 4
u, v = X + 1 / X, Y + 1 / Y


def nabla_wave(sx=1, sy=1):
    """nabla on a wave, on the cells (vertex, x edge, y edge, face). sx, sy = square of the unit vector."""
    E1 = sp.zeros(4); E1[1, 0] = 1; E1[3, 2] = 1          # coboundary hops along x
    E2 = sp.zeros(4); E2[2, 0] = 1; E2[3, 1] = -1         # coboundary hops along y
    return (X - 1) * E1 + sx * (1 - 1 / X) * E1.T + (Y - 1) * E2 + sy * (1 - 1 / Y) * E2.T


N = nabla_wave()
print("   nabla^2 on a wave = u + v - 4 on every cell:", sp.simplify(N * N - (u + v - 4) * sp.eye(4)) == sp.zeros(4))
print("   det(m + nabla) = (M - u - v)^2:", sp.simplify((m * sp.eye(4) + N).det() - (M - u - v) ** 2) == 0)


def layer_map(axis):
    """Half steps for stacking along x (axis 0) or y (axis 1). Cells: 0 vertex, 1 x edge, 2 y edge, 3 face."""
    s, t = (X, Y) if axis == 0 else (Y, X)           # s: factor across a layer, t: factor within it
    D = m * sp.eye(4) + nabla_wave()
    layer, swept = ((0, 2), (1, 3)) if axis == 0 else ((0, 1), (2, 3))
    # equations on the layer cells hold the swept cells here and one layer back (1 - 1/s):
    #    swept(here) = swept(back) - A layer(here)
    # equations on the swept cells hold the layer cells here and one layer on (s - 1):
    #    layer(next) = layer(here) - B swept(here)
    A = sp.zeros(2); B = sp.zeros(2)
    for a, row in enumerate(layer):
        coeff = [sp.simplify(D[row, c] / (1 - 1 / s)) for c in swept]      # which swept cell this equation steps
        k = next(i for i, c in enumerate(coeff) if c != 0 and sp.simplify(sp.diff(c, s)) == 0)
        for b, c in enumerate(layer):
            A[k, b] = sp.simplify(D[row, c] / coeff[k])
        rest = [sp.simplify(D[row, c]) for i, c in enumerate(swept) if i != k]
        assert all(sp.diff(r, s) == 0 for r in rest)
        for i, c in enumerate(swept):
            if i != k:
                A[k, 0] = A[k, 0]                                           # other swept cells do not enter (checked below)
                assert sp.simplify(D[row, c]) == 0
    for a, row in enumerate(swept):
        coeff = [sp.simplify(D[row, c] / (s - 1)) for c in layer]
        k = next(i for i, c in enumerate(coeff) if c != 0 and sp.simplify(sp.diff(c, s)) == 0)
        for b, c in enumerate(swept):
            B[k, b] = sp.simplify(D[row, c] / coeff[k])
        for i, c in enumerate(layer):
            if i != k:
                assert sp.simplify(D[row, c]) == 0
    Z, I = sp.zeros(2), sp.eye(2)
    N1 = sp.Matrix(sp.BlockMatrix([[Z, Z], [-A, Z]]))                       # (layer, swept) <- (layer, swept)
    N2 = sp.Matrix(sp.BlockMatrix([[Z, -B], [Z, Z]]))
    return N1, N2, t


for axis, name in ((0, "x"), (1, "y")):
    N1, N2, t = layer_map(axis)
    T = (sp.eye(4) + N2) * (sp.eye(4) + N1)
    char = sp.factor(sp.simplify((lam * sp.eye(4) - T).det()))
    target = (lam ** 2 - (M - (t + 1 / t)) * lam + 1) ** 2
    print(f"   along {name}: half steps square to zero: {N1 * N1 == sp.zeros(4) and N2 * N2 == sp.zeros(4)};"
          f"  det(lambda - T) = (lambda^2 - (M - {'v' if axis == 0 else 'u'}) lambda + 1)^2: {sp.simplify(char - target) == 0};"
          f"  det T = {sp.simplify(T.det())}")
Nm = nabla_wave(sx=-1)
print("   x direction with unit vector squaring to -1:  det(m + nabla) = (m^2 + (u - 2) - (v - 2))^2:",
      sp.simplify((m * sp.eye(4) + Nm).det() - (m ** 2 + (u - 2) - (v - 2)) ** 2) == 0)

# ---- B. p steps are one step of p sites, modulo p -------------------------------------------------
print("\nB. p steps = one step p sites long, modulo p")


def shifts(L, steps, p):
    n = L * L
    idx = np.arange(n).reshape(L, L)
    A = np.zeros((n, n), dtype=np.int64)
    for (a, b), c in steps.items():
        np.add.at(A, (idx.ravel(), np.roll(np.roll(idx, a, 0), b, 1).ravel()), c)
    return A % p


def matpow(A, e, p):
    R = np.eye(len(A), dtype=np.int64)
    while e:
        if e & 1:
            R = R @ A % p
        A = A @ A % p; e >>= 1
    return R


U1 = {(1, 0): 1, (-1, 0): 1, (0, 1): 1, (0, -1): 1}
for p in (3, 5, 7, 11, 13):
    L = 2 * p + 3                                           # any mesh will do; this one is not special
    S = shifts(L, U1, p)
    Sp = shifts(L, {(p * a, p * b): 1 for (a, b) in U1}, p)
    print(f"   p = {p:2d}, mesh {L} x {L}:  S^p = S(p): {np.array_equal(matpow(S, p, p), Sp)}")
p = 5
ends = Counter()
orbits = Counter()
for w in itertools.product(range(4), repeat=p):
    end = (sum((s == 0) - (s == 1) for s in w), sum((s == 2) - (s == 3) for s in w))
    ends[end] += 1
    orbits[len({w[i:] + w[:i] for i in range(p)})] += 1
print(f"   p = 5: of the {4 ** p} paths of 5 steps, {orbits[1]} are unchanged by turning the order of their steps and {orbits[p]} fall into sets of 5;")
print(f"          ends reached by a number of paths not divisible by 5: {sorted(e for e, c in ends.items() if c % p)}")

# ---- C. the mesh with p - 1 sites per side --------------------------------------------------------
print("\nC. mesh with p - 1 sites per side, K = M - S, M = 5")


def rank_mod(A, p):
    A = A.copy() % p; r = 0
    for c in range(A.shape[1]):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        A[[r, r + nz[0]]] = A[[r + nz[0], r]]
        A[r, c:] = (A[r, c:] * pow(int(A[r, c]), -1, p)) % p
        below = r + 1 + np.nonzero(A[r + 1:, c])[0]
        A[below, c:] = (A[below, c:] - np.outer(A[below, c], A[r, c:])) % p
        r += 1
        if r == A.shape[0]:
            break
    return r


def n_solutions(p, Mv):
    inv = [0] + [pow(a, -1, p) for a in range(1, p)]
    return sum((X + inv[X] + Y + inv[Y] - Mv) % p == 0 for X in range(1, p) for Y in range(1, p))


Mv = 5
for p in (7, 11, 13):
    L = p - 1
    I = np.eye(L * L, dtype=np.int64)
    S = shifts(L, U1, p)
    K = (Mv * I - S) % p
    step = (I - pow(Mv, -1, p) * S) % p                    # 1 - S/M
    Kp1 = matpow(K, p - 1, p)
    print(f"   p = {p:2d}:  K^p = K: {np.array_equal(Kp1 @ K % p, K)};  (1 - S/M)^(p-1) = K^(p-1): {np.array_equal(matpow(step, p - 1, p), Kp1)};"
          f"  rank(1 - K^(p-1)) = {rank_mod((I - Kp1) % p, p)},  N_p = {n_solutions(p, Mv)}")

# ---- D. the first-order operator on all the cells --------------------------------------------------
print("\nD. D = m + nabla on all the cells of the mesh with p - 1 sites per side, m = 1 (M = 5)")


def nabla_mesh(L, p):
    n = L * L
    vtx = lambda x, y: (x % L) * L + (y % L)
    d0 = np.zeros((2 * n, n), dtype=np.int64); d1 = np.zeros((n, 2 * n), dtype=np.int64)
    for x in range(L):
        for y in range(L):
            d0[vtx(x, y), vtx(x + 1, y)] += 1; d0[vtx(x, y), vtx(x, y)] -= 1
            d0[n + vtx(x, y), vtx(x, y + 1)] += 1; d0[n + vtx(x, y), vtx(x, y)] -= 1
            f = vtx(x, y)
            d1[f, n + vtx(x + 1, y)] += 1; d1[f, n + vtx(x, y)] -= 1
            d1[f, vtx(x, y + 1)] -= 1; d1[f, vtx(x, y)] += 1
    up = np.zeros((4 * n, 4 * n), dtype=np.int64); up[n:3 * n, :n] = d0; up[3 * n:, n:3 * n] = d1
    return (up - up.T) % p


mv = 1
for p in (7, 11, 13):
    L = p - 1
    nab = nabla_mesh(L, p)
    I = np.eye(len(nab), dtype=np.int64)
    D = (mv * I + nab) % p
    Dbar = (mv * I - nab) % p
    Q = matpow(nab @ nab % p, (p - 1) // 2, p)
    Dp = matpow(D, p, p)
    sq = (Q @ Q) % p
    print(f"   p = {p:2d}:  D^p = m + Q nabla: {np.array_equal(Dp, (mv * I + Q @ nab) % p)};  Q^3 = Q: {np.array_equal(sq @ Q % p, Q)};"
          f"  D^(p^2) = m + Q Q nabla: {np.array_equal(matpow(Dp, p, p), (mv * I + sq @ nab) % p)};"
          f"  fields with D psi = 0: {len(D) - rank_mod(D, p)}, with (m - nabla) psi = 0: {len(D) - rank_mod(Dbar, p)},  2 N_p = {2 * n_solutions(p, 4 + mv * mv)}")
    # on which waves is Q = +1, -1, 0: by the value of u + v - 4
    inv = [0] + [pow(a, -1, p) for a in range(1, p)]
    chi = Counter()
    for a in range(1, p):
        for b in range(1, p):
            c = (a + inv[a] + b + inv[b] - 4) % p
            chi[0 if c == 0 else (1 if pow(c, (p - 1) // 2, p) == 1 else -1)] += 1
    same = len(D) - rank_mod((Dp - D) % p, p)
    swapped = len(D) - rank_mod((Dp - Dbar) % p, p)
    print(f"            waves with u + v - 4 a square, not a square, zero: {chi[1]}, {chi[-1]}, {chi[0]};"
          f"  fields with D^p = D: {same} = 4 x {same // 4},  with D^p = m - nabla: {swapped} = 4 x {swapped // 4}")

# ---- E. the layer map modulo p ------------------------------------------------------------------
print("\nE. layer map modulo p: T(Y)^p against T(Y^p), m = 1")
N1, N2, _ = layer_map(0)
T = ((sp.eye(4) + N2) * (sp.eye(4) + N1)).subs(m, 1)
for p in (3, 5, 7):
    cp_pow = sp.Poly(sp.together(((T ** p).charpoly(lam).as_expr()) * Y ** (4 * p)), lam, Y, modulus=p)
    cp_sub = sp.Poly(sp.together((T.subs(Y, Y ** p).charpoly(lam).as_expr()) * Y ** (4 * p)), lam, Y, modulus=p)
    print(f"   p = {p}: same characteristic polynomial: {cp_pow == cp_sub}")

# ---- F. half a unit of flux ---------------------------------------------------------------------
print("\nF. half a unit of flux: S = neighbour sum with signs, S(p) = the same with steps p sites long")


def flux_sum(L, stride, p):
    n = L * L
    idx = np.arange(n).reshape(L, L)
    xs = np.repeat(np.arange(L), L)
    sgn = np.where(xs % 2 == 0, 1, -1)                     # sign on the steps along y, by the parity of x
    A = np.zeros((n, n), dtype=np.int64)
    for a in (stride, -stride):
        np.add.at(A, (idx.ravel(), np.roll(idx, a, 0).ravel()), 1)
        np.add.at(A, (idx.ravel(), np.roll(idx, a, 1).ravel()), sgn)   # an odd number of steps along y keeps the sign
    return A % p


for p in (3, 5, 7, 11):
    L = 2 * p + 4
    S, Sp = flux_sum(L, 1, p), flux_sum(L, p, p)
    one = np.array_equal(matpow(S, p, p), Sp)
    two = np.array_equal(matpow(S @ S % p, p, p), Sp @ Sp % p)
    print(f"   p = {p:2d}, mesh {L} x {L}:  S^p = S(p): {one};  (S S)^p = S(p) S(p): {two}")
