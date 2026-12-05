"""H3, level 2 and 3: refine the periodic square mesh from p^s x p^s to p^(s+1) x p^(s+1).
Prediction: the ratio of point-to-itself propagators equals the 'unit root' of T^2 - a_p T + p
(the p-adic number alpha with alpha + p/alpha = a_p), modulo p^(s+1),
provided the mass parameter M is its own p-th power modulo that power of p.

Fast exact evaluation: with b = M - y - 1/y in the ring of polynomials in y modulo y^N = 1,
   g0(N) = constant term of  E_{N-1}(b) / (D_N(b) - 2),
   D_n = b D_{n-1} - D_{n-2} (D_0 = 2, D_1 = b),  E_n = b E_{n-1} - E_{n-2} (E_0 = 1, E_1 = b)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__))
from h3_resolution import a_p, g0_mod

def cmul(u, v, mod):                                  # product in Z/mod [y]/(y^N - 1), exact with Python ints
    N = len(u); out = [0] * N
    for i, a in enumerate(u):
        if a:
            for j, b in enumerate(v):
                if b: out[(i + j) % N] = (out[(i + j) % N] + a * b) % mod
    return out

def cinv(u, mod, p):                                  # inverse of a circulant element by elimination
    N = len(u)
    A = [[u[(i - j) % N] % mod for j in range(N)] + [1 if i == 0 else 0] for i in range(N)]
    for c in range(N):
        piv = next(r for r in range(c, N) if A[r][c] % p)
        A[c], A[piv] = A[piv], A[c]
        f = pow(A[c][c], -1, mod); A[c] = [x * f % mod for x in A[c]]
        for r in range(N):
            if r != c and A[r][c]:
                g = A[r][c]; A[r] = [(x - g * y) % mod for x, y in zip(A[r], A[c])]
    return [A[i][N] for i in range(N)]

def g0_fast(N, M, mod, p):
    b = [0] * N; b[0] = M % mod; b[1] = (b[1] - 1) % mod; b[N - 1] = (b[N - 1] - 1) % mod
    one = [1] + [0] * (N - 1)
    Dm, D = [2] + [0] * (N - 1), b[:]                 # D_0, D_1
    Em, E = one[:], b[:]                               # E_0, E_1
    for n in range(2, N + 1):
        Dm, D = D, [(x - y) % mod for x, y in zip(cmul(b, D, mod), Dm)]
        if n <= N - 1: Em, E = E, [(x - y) % mod for x, y in zip(cmul(b, E, mod), Em)]
    den = D[:]; den[0] = (den[0] - 2) % mod
    return cmul(E, cinv(den, mod, p), mod)[0]

assert g0_fast(5, 6, 25, 5) == g0_mod(5, 6, 25, 5) and g0_fast(7, 5, 49, 7) == g0_mod(7, 5, 49, 7) and g0_fast(25, 7, 25, 5) == g0_mod(25, 7, 25, 5)
print("fast formula agrees with the direct solve")

def unit_root(a, p, k):                               # root of T^2 - aT + p that is a unit, modulo p^k
    mod = p ** k; al = a % mod
    for _ in range(2 * k): al = (a - p * pow(al, -1, mod)) % mod
    return al

print("\nlevel 2 (modulo p^2): ratio g(p^2 mesh)/g(p mesh) against the unit root")
hits = tot = 0
for p in (5, 7, 11, 13):
    mod = p * p
    for r in range(1, p):
        if r in (4 % p, (-4) % p): continue
        M = pow(r, p, mod)                             # M^p = M modulo p^2
        a = a_p(r, p)
        if a % p == 0: continue
        g1, g2 = g0_fast(p, M, mod, p), g0_fast(p * p, M, mod, p)
        ratio, al = g2 * pow(g1, -1, mod) % mod, unit_root(a, p, 2)
        tot += 1; hits += ratio == al
        print("  p=%2d  M=%3d (=%d mod p)  a_p=%3d   ratio=%4d   unit root=%4d   %s" % (p, M, r, a, ratio, al, "ok" if ratio == al else "MISMATCH"))
print("  matches: %d of %d" % (hits, tot))

print("\nlevel 3 (modulo p^3), p = 5: ratio g(125 mesh)/g(25 mesh)")
p, mod = 5, 125
for r in (2, 3):
    M = pow(r, 25, mod); a = a_p(r, p)
    g2, g3 = g0_fast(25, M, mod, p), g0_fast(125, M, mod, p)
    print("  M=%3d  a_p=%d   ratio=%d   unit root=%d   %s" % (M, a, g3 * pow(g2, -1, mod) % mod, unit_root(a, p, 3), "ok" if g3 * pow(g2, -1, mod) % mod == unit_root(a, p, 3) else "MISMATCH"))

print("\ncontrol: a mass that is NOT its own p-th power modulo p^2")
for p, M in ((5, 6), (7, 9), (11, 5)):
    mod = p * p; a = a_p(M, p)
    if a % p == 0: continue
    g1, g2 = g0_fast(p, M, mod, p), g0_fast(p * p, M, mod, p)
    print("  p=%d M=%d: ratio=%d  unit root=%d" % (p, M, g2 * pow(g1, -1, mod) % mod, unit_root(a, p, 2)))
