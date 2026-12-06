"""Sums over closed mesh paths, read modulo p, against the numbers a_p from counting solutions.

w_k = sum over closed paths of k steps from a site back to itself, each path weighted by the
ordinary-number part of the product of its step factors. T_p(M) = sum_{k < p} w_k / M^k (mod p).

A. Free field: T_p = a_p (mod p); and refining, with A_s = sum over paths shorter than p^s,
   A_2 / A_1 and A_3 / A_2 against the root alpha_p of T^2 - a_p T + p (mod p^2, p^3).
B. Half a unit of flux through every face: paths weighted by (-1)^(enclosed area).
C. Electron: step factors 1 -+ e1, 1 -+ e2.
D. Turning field: step factors 1 +- e2e3, 1 +- e3e1.
E. Counts over the field with p^2 elements, and free fields mod p on a (p^2 - 1)-periodic mesh.

Result: A and E hold. In B, C and D the sum taken one step at a time does NOT give a_p. The
steps have to be grouped in pairs first; projector_mod_p.py does that, and then the sums match.
"""
from math import comb

import numpy as np

PRIMES = (7, 11, 13, 17, 19, 23, 29, 31)
KMAX = 32


def chi_table(p):
    t = np.full(p, -1, dtype=np.int64); t[(np.arange(p, dtype=np.int64) ** 2) % p] = 1; t[0] = 0
    return t


def count_uv(p, f):
    """Solutions with X, Y nonzero mod p of a constraint written in u = X + 1/X, v = Y + 1/Y."""
    inv = [0] + [pow(a, -1, p) for a in range(1, p)]
    U = [(X + inv[X]) % p for X in range(1, p)]
    return sum(f(u, v) % p == 0 for u in U for v in U)


# ---- closed-path sums with ordinary-number weights, exact --------------------------------------
def shift(A, dx, dy):
    return np.roll(np.roll(A, dx, axis=0), dy, axis=1)

def times_s(A):          # s = X + 1/X + Y + 1/Y
    return shift(A, 1, 0) + shift(A, -1, 0) + shift(A, 0, 1) + shift(A, 0, -1)

def times_r(A):          # r = (X - 1/X)^2 + (Y - 1/Y)^2
    return shift(A, 2, 0) + shift(A, -2, 0) + shift(A, 0, 2) + shift(A, 0, -2) - 4 * A

def path_sums(sign):
    """w_k for step operator s - V (electron, V^2 = r: sign +1) or s + V (turning, V^2 = -r: sign -1)."""
    n = 2 * KMAX + 5
    A = np.zeros((n, n), dtype=object); B = np.zeros((n, n), dtype=object)
    A[0, 0] = 1                                   # arrays are periodic and large enough not to wrap
    w = []
    for _ in range(KMAX):
        w.append(int(A[0, 0]))
        A, B = times_s(A) + sign * times_r(B), A + times_s(B)
    return w

w_free = [comb(k, k // 2) ** 2 if k % 2 == 0 else 0 for k in range(KMAX)]
w_flux = [sum(comb(k // 2, i) * 4 ** (k // 2 - i) * w_free[i] for i in range(k // 2 + 1)) if k % 2 == 0 else 0 for k in range(KMAX)]
w_el, w_turn = path_sums(+1), path_sums(-1)
T = lambda w, M, p: sum(w[k] * pow(pow(M, -1, p), k, p) for k in range(p)) % p
sym = lambda x, p: (x + p // 2) % p - p // 2

print("first path sums w_0, w_1, ...")
print("   free    ", w_free[:9]); print("   flux 1/2", w_flux[:9]); print("   electron", w_el[:7]); print("   turning ", w_turn[:7])

print("\nA. free field, M = 5:   T_p   a_p")
for p in PRIMES:
    a = p - 3 - count_uv(p, lambda u, v: u + v - 5)
    print(f"   p = {p:2d}   {sym(T(w_free, 5, p), p):3d}   {a:3d}")
print("   refinement (primes where a_p is not 0 mod p):  A_2/A_1 - alpha (mod p^2),  A_3/A_2 - alpha (mod p^3)")
for p in (11, 13, 17, 19, 29):
    a = p - 3 - count_uv(p, lambda u, v: u + v - 5)
    q = p ** 3
    Mh = pow(5, p * p, q)                                         # the lift of 5 with M^p = M
    Minv = pow(Mh, -1, q)
    ws = lambda n: sum(comb(k, k // 2) ** 2 * pow(Minv, k, q) for k in range(0, n, 2)) % q
    A1, A2, A3 = ws(p), ws(p * p), ws(p ** 3)
    al = a % p
    for _ in range(3):                                            # Newton steps for T^2 - aT + p = 0
        al = (al - (al * al - a * al + p) * pow(2 * al - a, -1, q)) % q
    print(f"   p = {p:2d}   {(A2 * pow(A1, -1, q) - al) % (p * p):4d}   {(A3 * pow(A2, -1, q) - al) % q:6d}")

print("\nB. half a unit of flux:   T_p   a_p of the constraint u + v = M^2 - 4")
for M in (3, 5, 6):
    row = []
    for p in PRIMES:
        a = p - 3 - count_uv(p, lambda u, v: u + v - (M * M - 4))
        row.append(f"{sym(T(w_flux, M, p), p)}|{a}")
    print(f"   M = {M}:  " + "  ".join(row))

print("\nC. electron, M = 2:   T_p   a_p")
for p in (5,) + PRIMES:
    a = p - 3 - count_uv(p, lambda u, v: 2 * (u - 2) * (v - 2) + 4)
    print(f"   p = {p:2d}   {sym(T(w_el, 2, p), p):3d}   {a:3d}")

print("\nD. turning field, M = 5:   T_p   a_p  b_p   T^2 - a T + b (mod p)   a'_p")
ab = {7: (0, 14), 11: (2, 14), 13: (2, 18), 17: (-4, 22), 19: (2, 14), 23: (0, -18), 29: (2, 18), 31: (0, 30)}
for p in PRIMES:
    chi = chi_table(p); s = np.arange(p, dtype=np.int64)
    q2 = (2 * s * s - 14 * s + 25) % p; q3 = (2 * s * s - 6 * s + 25) % p
    a1 = -1 - int(chi[q2 * q3 % p].sum())
    t = T(w_turn, 5, p); a, b = ab[p]
    print(f"   p = {p:2d}   {sym(t, p):3d}   {a:3d} {b:4d}   {(t * t - a * t + b) % p:3d}                    {a1:3d}")

print("\nE. free constraint over the field with p^2 elements:  N   p^2 - 3 - (a_p^2 - 2p)")
def count_p2(p, M):
    n = next(c for c in range(2, p) if pow(c, (p - 1) // 2, p) == p - 1)
    els = [(a, b) for a in range(p) for b in range(p) if (a, b) != (0, 0)]
    def inv(z):
        d = pow((z[0] * z[0] - n * z[1] * z[1]) % p, -1, p)
        return (z[0] * d % p, -z[1] * d % p)
    U = {}
    for z in els:
        w = inv(z); key = ((z[0] + w[0]) % p, (z[1] + w[1]) % p)
        U[key] = U.get(key, 0) + 1
    return sum(c * U.get(((M - u[0]) % p, (-u[1]) % p), 0) for u, c in U.items())
for p in (7, 11, 13):
    a = p - 3 - count_uv(p, lambda u, v: u + v - 5)
    print(f"   p = {p:2d}   {count_p2(p, 5):4d}   {p * p - 3 - (a * a - 2 * p):4d}")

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
p, M = 7, 5
L = p * p - 1; n = L * L
K = np.zeros((n, n), dtype=np.int64)
idx = np.arange(n).reshape(L, L)
K[idx, idx] = M
for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
    K[idx.ravel(), np.roll(np.roll(idx, dx, 0), dy, 1).ravel()] -= 1
print(f"   free fields of K phi = 0 mod {p} on a {L} x {L} periodic mesh: {n - rank_mod(K, p)}")
