"""H3: does a mesh whose size is a prime p 'see' the per-prime number a_p?
Mesh quantity: the propagator from a point to itself on the periodic p x p square mesh, g0 = [(M - A)^-1]_00,
an exact fraction. Read it modulo p (and p^2) and compare with a_p from counting points on M = x+1/x+y+1/y."""
import numpy as np, math

def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
def a_p(M, p):
    return p - 3 - sum(1 + leg((M - x - pow(x, -1, p)) ** 2 - 4, p) for x in range(1, p))

def g0_mod(N, M, mod, p):
    """[(M - A)^-1]_00 on the N x N torus, modulo `mod` (a power of p), by elimination."""
    n = N * N
    A = np.zeros((n, n + 1), dtype=np.int64)
    idx = lambda i, j: (i % N) * N + (j % N)
    for i in range(N):
        for j in range(N):
            r = idx(i, j); A[r, r] += M
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)): A[r, idx(i + di, j + dj)] -= 1
    A[0, n] = 1; A %= mod
    for c in range(n):
        piv = c + int(np.nonzero(A[c:, c] % p)[0][0])          # a row whose entry is invertible
        if piv != c: A[[c, piv]] = A[[piv, c]]
        A[c] = A[c] * pow(int(A[c, c]), -1, mod) % mod
        f = A[:, c].copy(); f[c] = 0
        nz = np.nonzero(f)[0]
        A[nz] = (A[nz] - f[nz, None] * A[c][None, :]) % mod
    return int(A[0, n])

print("level 1: propagator on the p x p mesh, modulo p, against a_p / (M - 4)")
for M in (5, 6, 7):
    row = []
    for p in (7, 11, 13, 17):
        if (M % p) in (0, 4, p - 4): continue                  # the equation degenerates mod p
        g = g0_mod(p, M, p, p); want = a_p(M, p) * pow(M - 4, -1, p) % p
        row.append("p=%d: %d vs %d %s" % (p, g, want, "ok" if g == want else "MISMATCH"))
    print("  M=%d   " % M + "   ".join(row))

print("level 2: refine the mesh from p x p to p^2 x p^2, work modulo p^2")
for M, p in ((6, 5), (6, 7), (7, 5)):
    a = a_p(M, p)
    if a % p == 0: print("  M=%d p=%d: a_p = %d is divisible by p, skipped" % (M, p, a)); continue
    m2 = p * p
    g1 = g0_mod(p, M, m2, p); g2 = g0_mod(p * p, M, m2, p)
    # unit root of T^2 - a T + p modulo p^2:  alpha = a - p/a
    alpha = (a - p * pow(a, -1, m2)) % m2
    ratio = g2 * pow(g1, -1, m2) % m2
    print("  M=%d p=%d: a_p=%d  g(p)=%d  g(p^2)=%d (mod %d)   g(p^2)/g(p)=%d   unit root=%d   g(p^2)(M-4)=%d   g(p)(M-4)=%d"
          % (M, p, a, g1, g2, m2, ratio, alpha, g2 * (M - 4) % m2, g1 * (M - 4) % m2))
