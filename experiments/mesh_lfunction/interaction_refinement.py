"""Refinement test on interacting quantities. On the periodic N x N square mesh with N = p^s,
G(x) is the exact propagator and S_k = sum over x of G(x)^k  (k = 3: two-loop diagram with three lines
between two points; k = 4: three loops). Everything is computed exactly modulo p^(s).
Question: do the ratios S_k(p^2 mesh)/S_k(p mesh) settle on definite numbers, and are those numbers
determined by the free theory's root alpha (alpha + p/alpha = a_p), or are they new?

Row i of the propagator, as a polynomial in the y-shift modulo y^N = 1:
   g_i = (E_{i-1}(b) + E_{N-i-1}(b)) / (D_N(b) - 2),   b = M - y - 1/y."""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from h3_resolution import a_p
from h3_refinement import cmul, cinv, unit_root, g0_fast

def propagator(N, M, mod, p):
    b = [0] * N; b[0] = M % mod; b[1] = (b[1] - 1) % mod; b[N - 1] = (b[N - 1] - 1) % mod
    E = [[1] + [0] * (N - 1), b[:]]
    Dm, D = [2] + [0] * (N - 1), b[:]
    for n in range(2, N + 1):
        Dm, D = D, [(x - y) % mod for x, y in zip(cmul(b, D, mod), Dm)]
        if n <= N - 1: E.append([(x - y) % mod for x, y in zip(cmul(b, E[-1], mod), E[-2])])
    den = D[:]; den[0] = (den[0] - 2) % mod
    dinv = cinv(den, mod, p)
    zero = [0] * N
    rows = []
    for i in range(N):
        num = [(x + y) % mod for x, y in zip(E[i - 1] if i >= 1 else zero, E[N - i - 1] if N - i - 1 >= 0 else zero)]
        rows.append(cmul(num, dinv, mod))
    return rows

def sums(N, M, mod, p):
    G = propagator(N, M, mod, p)
    assert G[0][0] == g0_fast(N, M, mod, p)
    return {k: sum(pow(v, k, mod) for row in G for v in row) % mod for k in (1, 2, 3, 4)}, G[0][0]

if __name__ == "__main__":
    print("level 1 (N = p, modulo p):  S_k against powers of g0 = a_p/(M-4)")
    for p in (7, 11, 13):
        for r in range(1, p):
            if r in (4 % p, (-4) % p): continue
            S, g0 = sums(p, r, p, p)
            print("  p=%2d M=%2d  a_p=%3d  g0=%2d  S1=%2d S2=%2d S3=%2d S4=%2d   g0^2=%2d g0^3=%2d g0^4=%2d"
                  % (p, r, a_p(r, p), g0, S[1], S[2], S[3], S[4], pow(g0, 2, p), pow(g0, 3, p), pow(g0, 4, p)))
    print("\nlevel 2 (N = p^2 against N = p, modulo p^2): ratios, with alpha = unit root")
    for p in (5, 11, 13):
        mod = p * p
        for r in range(1, p):
            if r in (4 % p, (-4) % p): continue
            a = a_p(r, p)
            if a % p == 0: continue
            M = pow(r, p, mod)
            S1, g1 = sums(p, M, mod, p); S2_, g2 = sums(p * p, M, mod, p)
            al = unit_root(a, p, 2)
            def ratio(k):
                if S1[k] % p == 0: return None
                return S2_[k] * pow(S1[k], -1, mod) % mod
            print("  p=%2d M=%3d a_p=%3d  alpha=%3d alpha^2=%3d alpha^3=%3d alpha^4=%3d | ratios  S2: %s  S3: %s  S4: %s"
                  % (p, M, a, al, al * al % mod, pow(al, 3, mod), pow(al, 4, mod), ratio(2), ratio(3), ratio(4)))
