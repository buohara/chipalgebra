"""Do interacting quantities have their own refinement number?
For the free propagator g, the ratios g(p^2)/g(p) and g(p^3)/g(p^2) agree modulo p^2: they are converging
(p-adically) to one number, the root of the L-function's factor at p.
Same test for S_k = sum over x of G(x)^k on the p, p^2, p^3 meshes, everything exact modulo p^3."""
import numpy as np, sys, io, contextlib, os
sys.path.insert(0, os.path.dirname(__file__))
with contextlib.redirect_stdout(io.StringIO()):
    from h3_resolution import a_p

def cmul(u, v, N, mod):
    f = np.convolve(u, v) % mod
    out = f[:N].copy(); out[:N - 1] += f[N:]
    return out % mod

def cinv(u, N, mod, p):
    A = np.zeros((N, N + 1), dtype=np.int64)
    for j in range(N): A[:, j] = np.roll(u, j)
    A[0, N] = 1
    for c in range(N):
        piv = c + int(np.nonzero(A[c:, c] % p)[0][0])
        if piv != c: A[[c, piv]] = A[[piv, c]]
        A[c] = A[c] * pow(int(A[c, c]), -1, mod) % mod
        f = A[:, c].copy(); f[c] = 0
        nz = np.nonzero(f)[0]
        A[nz] = (A[nz] - f[nz, None] * A[c][None, :]) % mod
    return A[:, N].copy()

def sums(N, M, mod, p):
    b = np.zeros(N, dtype=np.int64); b[0] = M % mod; b[1] -= 1; b[N - 1] -= 1; b %= mod
    E = np.zeros((N, N), dtype=np.int64); E[0, 0] = 1
    if N > 1: E[1] = b
    Dm = np.zeros(N, dtype=np.int64); Dm[0] = 2; D = b.copy()
    for n in range(2, N + 1):
        Dm, D = D, (cmul(b, D, N, mod) - Dm) % mod
        if n <= N - 1: E[n] = (cmul(b, E[n - 1], N, mod) - E[n - 2]) % mod
    den = D.copy(); den[0] = (den[0] - 2) % mod
    dinv = cinv(den, N, mod, p)
    G = np.zeros((N, N), dtype=np.int64)
    for i in range(N):
        num = (E[N - i - 1] + (E[i - 1] if i >= 1 else 0)) % mod
        G[i] = cmul(num, dinv, N, mod)
    out = {"g": int(G[0, 0])}
    Pw = G.copy()
    for k in (2, 3, 4):
        Pw = Pw * G % mod
        out["S%d" % k] = int(Pw.sum() % mod)
    return out

for p in (5, 11):
    mod = p ** 3
    print("p = %d, working modulo %d" % (p, mod))
    for r in range(1, p):
        if r in (4 % p, (-4) % p) or a_p(r, p) % p == 0: continue
        M = pow(r, p * p, mod)                               # M equal to its own p-th power modulo p^3
        u = [sums(p ** s, M, mod, p) for s in (1, 2, 3)]
        line = "  M=%4d (=%d mod p)" % (M, r)
        for key in ("g", "S2", "S3", "S4"):
            if u[0][key] % p == 0 or u[1][key] % p == 0: line += "   %s: (divisible by p)" % key; continue
            R2 = u[1][key] * pow(u[0][key], -1, mod) % mod
            R3 = u[2][key] * pow(u[1][key], -1, mod) % mod
            line += "   %s: %4d,%4d %s" % (key, R2 % (p * p), R3 % (p * p), "SAME" if (R2 - R3) % (p * p) == 0 else ("same mod p" if (R2 - R3) % p == 0 else "differ"))
        print(line)
    if p == 5: print("  (each pair is: ratio level2/level1, ratio level3/level2, both read modulo p^2)")
