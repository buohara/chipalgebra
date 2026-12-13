# QED on the 4D mesh (Wilson electron, r = 1) as a product over prime closed paths. Note: docs/lfunction/qed_primes.tex.
# det(1 - k H[A]) = prod over prime closed paths w of det_4(1 - (2k)^n e^{i oint A} T_w), T_w = product of P = (1 -+ gamma_mu)/2.
# Measure, for every prime loop up to length 8: rank of T, size of its eigenvalues, their product, the angle.
import numpy as np, itertools, math, collections
s1 = np.array([[0,1],[1,0]],complex); s2 = np.array([[0,-1j],[1j,0]]); s3 = np.array([[1,0],[0,-1]],complex)
Z2 = np.zeros((2,2)); I2 = np.eye(2)
g = [np.block([[Z2,-1j*s],[1j*s,Z2]]) for s in (s1,s2,s3)] + [np.block([[Z2,I2],[I2,Z2]])]
P = {}
for m in range(4):
    P[m+1] = (np.eye(4) - g[m]) / 2; P[-(m+1)] = (np.eye(4) + g[m]) / 2
E = {d: np.eye(4,dtype=int)[abs(d)-1] * (1 if d > 0 else -1) for d in P}

def loops(n):
    out, x = set(), np.zeros(4, int)
    def dfs(seq, pos):
        k = len(seq)
        if k == n:
            if not pos.any() and seq[-1] != -seq[0]:
                rots = [tuple(seq[i:] + seq[:i]) for i in range(n)]
                if len(set(rots)) == n: out.add(min(rots))      # primitive, one per rotation class
            return
        for d in P:
            if k and d == -seq[-1]: continue
            q = pos + E[d]
            if np.abs(q).sum() <= n - k - 1: dfs(seq + [d], q)
    dfs([], x); return out

if __name__ == "__main__":
    for n in (4, 6, 8):
        L = loops(n)
        rank_ok = size_ok = det_ok = 0; ang = collections.Counter(); corners = collections.Counter()
        for seq in L:
            T = np.eye(4)
            for d in seq: T = T @ P[d]
            c = sum(seq[i] != seq[(i+1) % n] for i in range(n)); corners[c] += 1
            ev = np.linalg.eigvals(T); ev = ev[np.argsort(-abs(ev))]
            rank_ok += np.linalg.matrix_rank(T, tol=1e-9) == 2
            size_ok += np.allclose(abs(ev[:2]), 2 ** (-c/2))
            e2 = ev[0] * ev[1]
            det_ok += abs(e2 * 2**c - 1) < 1e-9
            phi = math.degrees(math.acos(max(-1, min(1, (np.trace(T).real) * 2**(c/2) / 2))))
            ang[round(phi, 2)] += 1
        print(f"length {n}: {len(L)} prime loops | rank 2: {rank_ok} | |eigenvalues| = 2^(-c/2): {size_ok} | product = 2^(-c): {det_ok}")
        print(f"   corners c: {dict(sorted(corners.items()))}")
        print(f"   angle phi (degrees): {dict(sorted(ang.items()))}")

    # The two sides at A = 0: log det(1 - k H) per site (momentum space, 16^4 mesh) against the prime product up to length 8.
    for kap in (0.02, 0.04):
        Lm = 16; ks = 2*np.pi*np.arange(Lm)/Lm; tot = 0.0
        for k in itertools.product(ks, repeat=4):
            Hk = sum(2*np.cos(k[m])*np.eye(4) - 2j*np.sin(k[m])*g[m] for m in range(4))
            tot += np.log(np.linalg.det(np.eye(4) - kap*Hk)).real
        lhs, rhs = tot / Lm**4, 0.0
        for n in (4, 6, 8):
            for seq in loops(n):
                T = np.eye(4)
                for d in seq: T = T @ P[d]
                rhs += np.log(np.linalg.det(np.eye(4) - (2*kap)**n * T)).real
        print(f"kappa = {kap}: determinant side {lhs:.12e}, prime side {rhs:.12e}, difference {lhs-rhs:.1e}")
