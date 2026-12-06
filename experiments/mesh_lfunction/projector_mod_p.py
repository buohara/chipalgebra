"""One operator, three readings, modulo p.

Write a constraint as an operator N = M' - S on the periodic mesh with p - 1 sites per side:
M' a whole number, S a sum of steps with whole-number weights. Working mod p,

    P  =  1 - N^(p-1)  =  1 - sum_{j<p} S^j / M'^j

is the projector onto the fields with N phi = 0. Its trace is the number of solutions N_p (waves),
its entries are sums over paths of fewer than p steps (paths), and it projects onto the fields
that pass every check (checks).

A. The projector as an explicit array, free field.
B. Closed-path sums against the count, four fields. For a field with a direction the steps are
   taken in pairs, one from K and one from its partner, so the weights are whole numbers.
C. Half a unit of flux: paths weighted by (-1)^(enclosed area), counted on a mesh.
D. Quantum codes from two operators A, B that commute: checks [A | B] and [B^T | -A^T].
   Protected systems = 2 x (number of waves on which A and B both vanish).
"""
import itertools
from math import comb

import numpy as np

PRIMES = (7, 11, 13, 17, 19, 23, 29, 31)
U1 = [(1, 0), (-1, 0), (0, 1), (0, -1)]            # steps to the four neighbours
U2 = [(2, 0), (-2, 0), (0, 2), (0, -2)]            # two steps straight on
UD = [(1, 1), (1, -1), (-1, 1), (-1, -1)]          # steps to the four diagonal neighbours


def constraint(kind, M):
    """(M', {step: weight}) with N = M' - S."""
    if kind == "free":
        return M, {s: 1 for s in U1}
    if kind == "electron":                        # K Kbar = M^2 + 8 - 2M(u + v) + 2uv
        return M * M + 8, {**{s: 2 * M for s in U1}, **{s: -2 for s in UD}}
    if kind == "turning":                         # K Kbar = M^2 - 2M(u + v) + 2(X^2 + ...) + 2uv
        return M * M, {**{s: 2 * M for s in U1}, **{s: -2 for s in U2}, **{s: -2 for s in UD}}


def count(p, Mp, S):
    """Solutions mod p of M' = S(X, Y), X and Y nonzero."""
    inv = [0] + [pow(a, -1, p) for a in range(1, p)]
    pw = lambda x, e: pow(x, e, p) if e >= 0 else pow(inv[x], -e, p)
    return sum((Mp - sum(c * pw(X, a) * pw(Y, b) for (a, b), c in S.items())) % p == 0
               for X in range(1, p) for Y in range(1, p))


def path_sum(p, Mp, S, size):
    """sum_{j<p} (closed paths of j steps) / M'^j mod p, on a periodic mesh of the given size."""
    A = np.zeros((size, size), dtype=np.int64); A[0, 0] = 1
    mi, t, w = pow(Mp, -1, p), 0, 1
    for _ in range(p):
        t = (t + w * int(A[0, 0])) % p
        A = sum(c * np.roll(np.roll(A, a, 0), b, 1) for (a, b), c in S.items()) % p
        w = w * mi % p
    return t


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


def mesh_operator(L, dim, terms, p):
    """Array of sum_c c * (shift by s) on a periodic mesh with L sites per side."""
    n = L ** dim
    idx = np.arange(n).reshape((L,) * dim)
    A = np.zeros((n, n), dtype=np.int64)
    for s, c in terms.items():
        np.add.at(A, (idx.ravel(), np.roll(idx, s, tuple(range(dim))).ravel()), c)
    return A % p


def matpow(A, e, p):
    R = np.eye(len(A), dtype=np.int64)
    while e:
        if e & 1:
            R = R @ A % p
        A = A @ A % p; e >>= 1
    return R


sym = lambda x, p: (x + p // 2) % p - p // 2

print("A. free field, M = 5, mesh with p - 1 sites per side:  P = 1 - N^(p-1) mod p")
for p in (7, 11, 13):
    L = p - 1
    N = mesh_operator(L, 2, {(0, 0): 5, **{s: -1 for s in U1}}, p)
    P = (np.eye(L * L, dtype=np.int64) - matpow(N, p - 1, p)) % p
    Np = count(p, *constraint("free", 5))
    print(f"   p = {p:2d}   P P = P: {np.array_equal(P @ P % p, P)}   N P = 0: {not (N @ P % p).any()}   "
          f"rank P = {rank_mod(P, p)}   solutions N_p = {Np}   P at one site = {int(P[0, 0])} = N_p mod p: {int(P[0, 0]) == Np % p}")
p = 7; L = p - 1
N = mesh_operator(L, 2, {(0, 0): 5, **{s: -1 for s in U1}}, p)
G = matpow(N, p - 2, p)
by_paths = sum((j + 1) * pow(pow(5, -1, p), j + 1, p) * matpow(mesh_operator(L, 2, {s: 1 for s in U1}, p), j, p) for j in range(p - 1)) % p
print(f"   p = 7: N^(p-2) = sum_j (j+1) S^j / M^(j+1): {np.array_equal(G, by_paths)};   N N^(p-2) = 1 - P: {np.array_equal(N @ G % p, (np.eye(L * L, dtype=np.int64) - (np.eye(L*L, dtype=np.int64) - matpow(N, p - 1, p))) % p)}")

print("\nB. closed paths of fewer than p (paired) steps, mod p")
print("   whole = on the periodic mesh with p - 1 sites per side;  open = paths that do not wrap round it")
def legendre(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
for kind, M in (("free", 5), ("free", 3), ("electron", 2), ("electron", 3), ("electron", 5), ("turning", 5), ("turning", 6)):
    Mp, S = constraint(kind, M)
    rows = []
    for p in PRIMES:
        if Mp % p == 0:
            rows.append((p, None)); continue
        Np = count(p, Mp, S)
        whole = path_sum(p, Mp, S, p - 1)
        open_ = path_sum(p, Mp, S, 4 * p + 3)
        # a_p = p + 1 - (all solutions): 4 at infinity for the free field, 4 (1 + chi(M^2 - 4)) for the electron
        a = {"free": p - 3 - Np, "electron": p - 3 - Np - 4 * legendre(M * M - 4, p), "turning": None}[kind]
        rows.append((p, Np, (1 - whole) % p == Np % p, sym(open_, p), a))
    cell = lambda r, i: f"{r[i]:4d}" if r[1] is not None else "   -"
    print(f"   {kind}, M = {M}:  M' = {Mp}")
    print("      p              " + " ".join(f"{r[0]:4d}" for r in rows))
    print("      N_p            " + " ".join(cell(r, 1) for r in rows))
    print("      1 - whole = N_p" + " ".join(("   y" if r[2] else "   N") if r[1] is not None else "   -" for r in rows))
    print("      open           " + " ".join(cell(r, 3) for r in rows))
    if kind != "turning":
        print("      a_p            " + " ".join(cell(r, 4) for r in rows))
        print("      open = a_p     " + " ".join(("   y" if (r[3] - r[4]) % r[0] == 0 else "   N") if r[1] is not None else "   -" for r in rows))

print("\nC. half a unit of flux through every face: closed paths weighted by (-1)^(enclosed area)")
L = 20
idx = np.arange(L * L).reshape(L, L)
H = np.zeros((L * L, L * L), dtype=object)
xs = np.repeat(np.arange(L), L)
H[idx.ravel(), np.roll(idx, 1, 0).ravel()] += 1; H[idx.ravel(), np.roll(idx, -1, 0).ravel()] += 1
sgn = np.where(xs % 2 == 0, 1, -1).astype(object)
H[idx.ravel(), np.roll(idx, 1, 1).ravel()] += sgn; H[idx.ravel(), np.roll(idx, -1, 1).ravel()] += sgn
v = np.zeros(L * L, dtype=object); v[0] = 1
measured = []
for k in range(17):
    measured.append(int(v[0])); v = H.dot(v)
w_free = [comb(k, k // 2) ** 2 if k % 2 == 0 else 0 for k in range(40)]
grouped = [sum(comb(k // 2, i) * 4 ** (k // 2 - i) * w_free[i] for i in range(k // 2 + 1)) if k % 2 == 0 else 0 for k in range(17)]
print(f"   counted on a {L} x {L} mesh, k = 0..16: {measured[::2]}")
print(f"   there-and-back pairs (4 of them) plus double steps counted as free paths: equal: {measured == grouped}")
T = lambda M, p: sum(w_free[k] * pow(pow(M, -1, p), k, p) for k in range(p)) % p
for M in (3, 5):
    ok = all(T(M * M - 4, p) == (p - 3 - count(p, M * M - 4, {s: 1 for s in U1})) % p for p in PRIMES if (M * M - 4) % p)
    print(f"   M = {M}: double-step paths shorter than p at mass M^2 - 4 = {M * M - 4} give a_p: {ok}")

print("\nD. quantum codes: checks [A | B] and [B^T | -A^T], systems with p levels")
def code(A, B, p):
    HX = np.hstack([A, B]) % p; HZ = np.hstack([B.T, -A.T]) % p
    assert not (HX @ HZ.T % p).any()
    return HX.shape[1], HX.shape[1] - rank_mod(HX, p) - rank_mod(HZ, p)
print("   the mesh derivative, A = X - 1, B = Y - 1, on a 6 x 6 mesh (systems on the 72 edges)")
for p in (2, 3, 5, 7):
    A = mesh_operator(6, 2, {(0, 0): -1, (1, 0): 1}, p); B = mesh_operator(6, 2, {(0, 0): -1, (0, 1): 1}, p)
    n, k = code(A, B, p)
    print(f"      p = {p}: systems {n}, protected {k}")
def layer(kind, M, p):
    Mp, S = constraint(kind, M)
    return {(0, 0, 0): Mp, **{(a, b, 0): -c for (a, b), c in S.items()}}
for kind, M, primes in (("free", 5, (7, 11, 13)), ("electron", 2, (7, 11, 13))):
    print(f"   the {kind} constraint in each layer of a stack, B = Z - 1, mesh (p-1)^3")
    for p in primes:
        A = mesh_operator(p - 1, 3, layer(kind, M, p), p)
        B = mesh_operator(p - 1, 3, {(0, 0, 0): -1, (0, 0, 1): 1}, p)
        n, k = code(A, B, p)
        print(f"      p = {p:2d}: systems {n}, protected {k},  2 N_p = {2 * count(p, *constraint(kind, M))}")
print("   the free constraint in two pairs of directions, A = 5 - u - v in (X, Y), B the same in (Z, W), mesh 6^4")
p = 7
A = mesh_operator(6, 4, {(0, 0, 0, 0): 5, (1, 0, 0, 0): -1, (-1, 0, 0, 0): -1, (0, 1, 0, 0): -1, (0, -1, 0, 0): -1}, p)
B = mesh_operator(6, 4, {(0, 0, 0, 0): 5, (0, 0, 1, 0): -1, (0, 0, -1, 0): -1, (0, 0, 0, 1): -1, (0, 0, 0, -1): -1}, p)
n, k = code(A, B, p)
print(f"      p =  7: systems {n}, protected {k},  2 N_p^2 = {2 * count(p, *constraint('free', 5)) ** 2}")

p, L = 7, 6
sols = [(X, Y) for X in range(1, p) for Y in range(1, p) if (X + pow(X, -1, p) + Y + pow(Y, -1, p) - 5) % p == 0]
a, b = np.meshgrid(np.arange(L), np.arange(L), indexing="ij")
waves = np.array([[pow(X, int(i), p) * pow(Y, int(j), p) % p for i, j in zip(a.ravel(), b.ravel())] for X, Y in sols])
best = min(int(np.count_nonzero(np.array(c) @ waves % p)) for c in itertools.product(range(p), repeat=len(sols)) if any(c))
print(f"   free fields mod 7 on the 6 x 6 mesh: {len(sols)} independent, fewest nonzero sites in one: {best} of 36")
