"""Made-up theory C: a field made only of the cells that contain the null direction at infinity.

Cells. Signature (4, 1) with mesh directions e1 .. e5, e4^2 = +1, e5^2 = -1. The null direction at infinity is
n = e4 + e5 (n^2 = 0). A multivector contains n when n psi = 0, which is the same as psi = n phi. Such a field has
16 components instead of 32; each component is a pair of mesh cells, one with e4 and one with e5.

Equation. The first-order free equation nabla psi = m psi (ga.py), with the restriction n psi = 0.
Source of each term. nabla^2 = Lap = u1 + u2 + u3 + u4 - u5 - 6 on every cell, so nabla psi = m psi needs
Lap = m^2: the free equation. Left multiplication by e_i anticommutes with nabla up to the scalar
sig_i (X_i - 1/X_i), so n nabla + nabla n = v4 - v5, v_i = X_i - 1/X_i. Applied to a field with n psi = 0 and
nabla psi = m psi this gives (v4 - v5) psi = 0. The restricted field therefore has a wave exactly where

    X4 - 1/X4 = X5 - 1/X5      and      u1 + u2 + u3 + u4 - u5 = M,     M = 6 + m^2.

The first equation has two branches:
    (i)  X5 = X4:      u1 + u2 + u3 = M, the free field on the 3D mesh, with X4 free;
    (ii) X5 = -1/X4:   u1 + u2 + u3 + 2 u4 = M, a wave whose sign alternates along e4 + e5 (a doubler of the mesh).
Checks. Sign and limit: without the restriction the equation is the free equation Lap = m^2; the uniform wave
X_i = 1 lies on branch (i) at m = 0. The equation is checked below against the field itself, by the rank of the
64 x 32 array (nabla - m; n) modulo p at every pattern of step factors.

Count. N(M) = (q - 2 - chi(-1)) N3(M) + N32(M), with N3 the 3D count and N32 the count of branch (ii); the
branches meet where X4^2 = -1.

Run:  python3 mining/cga-5d/null_cells.py      about 4 minutes
"""
import json
import os
import random
import sys
from collections import Counter

import numpy as np
import scipy.fft
import sympy as sp

import engine
from engine import count

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(engine.ROOT, "experiments", "mesh_lfunction"))
import ga  # noqa: E402

SIG = [1, 1, 1, 1, -1]
SP = engine.special(5)


def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def sqfree(n):
    r = 1
    for q, e in sp.factorint(abs(n)).items():
        if e % 2:
            r *= q
    return r if n > 0 else -r


def newton_next(e, P, k):
    E = [1] + list(e) + [0] * k
    return sum((-1) ** (i - 1) * E[i] * P[k - i - 1] for i in range(1, k)) + (-1) ** (k - 1) * k * E[k]


def rank_mod(A, p):
    """ranks modulo p of a stack of arrays (n, r, c), by elimination"""
    A = A % p
    n, r, c = A.shape
    inv = np.array([0] + [pow(v, -1, p) for v in range(1, p)])
    rk = np.zeros(n, dtype=np.int64)
    idx = np.arange(n)
    rows = np.arange(r)[None, :]
    for j in range(c):
        cand = (A[:, :, j] != 0) & (rows >= rk[:, None])
        has = cand.any(axis=1)
        piv = cand.argmax(axis=1)
        h = idx[has]
        if len(h) == 0:
            continue
        a, b = A[h, rk[h]].copy(), A[h, piv[h]].copy()
        A[h, rk[h]], A[h, piv[h]] = b, a
        prow = A[h, rk[h]] * inv[A[h, rk[h], j]][:, None] % p
        A[h, rk[h]] = prow
        fac = A[h, :, j].copy()
        fac[np.arange(len(h)), rk[h]] = 0
        A[h] = (A[h] - fac[:, :, None] * prow[:, None, :]) % p
        rk[h] += 1
    return rk


def doubler(p, k):
    """for M = 0 .. p-1 over the field of p^k elements: C(M) = (1 + sum over b != 0 of S3(g(b)) g(2b) e(-bM)) / q and
    E(M) = (1 + sum over b != 0 of g(b) g(2b) e(-bM)) / q.   N32 = ((q-1)^4 - 1)/q + C - 2 + 2 q E."""
    path = os.path.join(engine.CACHE, f"doubler_{p}_{k}.json")
    if os.path.exists(path):
        return json.load(open(path))
    F = engine.field(p, k)
    q = F.q
    g = engine._g(F)
    idx = [(2 * np.arange(p)) % p] * k
    g2 = g[np.ix_(*idx)]
    out = []
    for T in ((g ** 3 - 2 * q * g) * g2, g * g2):
        T = T.copy()
        T[(0,) * k] = 0
        v = T.sum(axis=tuple(range(k - 1))) if k > 1 else T
        m = (1 + scipy.fft.fft(v).real) / q
        if float(np.max(np.abs(m - np.rint(m)))) > 1e-3:
            raise ValueError("transform lost precision")
        out.append([int(t) for t in np.rint(m)])
    json.dump(out, open(path, "w"))
    return out


def n3(p, k, M):
    B = engine.pieces(p, k)
    q = p ** k
    return ((q - 1) ** 3 + 1) // q + B[3][M % p] + 2 + 2 * q * B[1][M % p]


def n32(p, k, M):
    C, E = doubler(p, k)
    q = p ** k
    return ((q - 1) ** 4 - 1) // q + C[M % p] - 2 + 2 * q * E[M % p]


def main():
    print("1. the algebra (ga.py), exact arithmetic at random points, signature (4, 1)")
    random.seed(3)
    Ln = ga.left(5, 1 << 3, SIG) + ga.left(5, 1 << 4, SIG)
    ok = 0
    for _ in range(3):
        X = [sp.Rational(random.randint(2, 9), random.randint(2, 9)) for _ in range(5)]
        N = ga.nabla(5, X, SIG)
        ok += (Ln * N + N * Ln - ((X[3] - 1 / X[3]) - (X[4] - 1 / X[4])) * sp.eye(32)).is_zero_matrix
    print(f"   n^2 = 0: {(Ln * Ln).is_zero_matrix}; the fields with n psi = 0 have {32 - Ln.rank()} components;"
          f" n nabla + nabla n = v4 - v5: {ok} of 3 points")

    print("2. the field against the equation: patterns of step factors where (nabla - m) psi = 0 and n psi = 0 has a solution")
    W = [np.array(ga.wedge(5, i, SIG).tolist(), dtype=np.int64) for i in range(5)]
    Cn = [np.array(ga.contract(5, i, SIG).tolist(), dtype=np.int64) for i in range(5)]
    L = np.array(Ln.tolist(), dtype=np.int64)
    ok = tot = 0
    dims = Counter()
    for p in (5, 7):
        inv = np.array([0] + [pow(v, -1, p) for v in range(1, p)])
        side = p - 1
        idx = np.arange(side ** 5)
        X = [(idx // side ** j) % side + 1 for j in range(5)]
        u = [(x + inv[x]) % p for x in X]
        v = [(x - inv[x]) % p for x in X]
        A0 = np.zeros((len(idx), 32, 32), dtype=np.int64)
        for i in range(5):
            A0 += W[i][None] * (X[i] - 1)[:, None, None] + Cn[i][None] * (1 - inv[X[i]])[:, None, None]
        for m in range(p):
            A = np.concatenate([A0 - m * np.eye(32, dtype=np.int64)[None], np.broadcast_to(L, (len(idx), 32, 32))], axis=1)
            kernel = 32 - rank_mod(A, p)
            predicted = ((v[3] - v[4]) % p == 0) & ((u[0] + u[1] + u[2] + u[3] - u[4] - 6 - m * m) % p == 0)
            tot += 1
            ok += bool(np.array_equal(kernel > 0, predicted))
            dims.update(int(d) for d in kernel[kernel > 0])
            n_direct = int(np.count_nonzero(predicted))
            M = 6 + m * m
            assert n_direct == (p - 2 - leg(-1, p)) * n3(p, 1, M) + n32(p, 1, M), (p, m)
    print(f"   the set of patterns with a solution is the set where X4 - 1/X4 = X5 - 1/X5 and Lap = m^2: {ok} of {tot} cases"
          f" (p = 5, 7; every m); components of the solution at such a pattern: {dict(dims)}")
    print(f"   the count formula N = (q - 2 - chi(-1)) N3 + N32 agrees with enumeration in the same {tot} cases")

    print("3. branch (i): the three numbers of the 3D mesh at M (size p), 5 <= p <= 97")
    SP3 = engine.special(3)
    okc = tot = oks = 0
    cls = Counter()
    eq3 = {}
    for p in engine.PRIMES:
        if p < 5:
            continue
        for M in range(p):
            if any((M - s) % p == 0 for s in SP3):
                continue
            P = engine.power_sums(p, 3, M, 3)
            c = [c for c in count.euler_factor(P[:2], 3, 2, p) if c["sizes"] and c["whole"] and newton_next(c["e"], P, 3) == P[2]]
            assert len(c) == 1
            e, s = c[0]["e"], c[0]["sign"]
            eq3[(p, M)] = (e, s)
            tot += 1
            oks += s == leg((M * M - 36) * (M * M - 4), p)
            T = s * e[0] + p
            if T:
                d = sqfree(T)
                cls[d] += 1
                okc += d == sqfree(6 ** (leg(M * M - 36, p) < 0) * 2 ** (leg(M * M - 4, p) < 0))
    print(f"   three numbers with product s p^3 and the third count predicted: {tot} of {tot} good cases; s = ((M^2-36)(M^2-4)/p): {oks} of {tot}")
    print(f"   two hidden numbers of size sqrt p: s (sum of the three) + p = d t^2, classes {dict(sorted(cls.items()))};"
          f" d = 6^[(M^2-36 / p) = -1] 2^[(M^2-4 / p) = -1]: {okc} of {sum(cls.values())}")

    print("4. branch (ii), u1 + u2 + u3 + 2 u4 = M: six numbers of size p^(3/2)")
    rows = {}
    ok = tot = 0
    checks = Counter()
    for p in engine.PRIMES:
        if p < 7 or p > 47:
            continue
        K = 8 if p == 7 else 6 if p <= 13 else 4
        D = [doubler(p, k) for k in range(1, K + 1)]
        for M in range(p):
            if any((M - s) % p == 0 for s in SP):
                continue
            P = [-D[k][0][M] - 1 for k in range(K)]
            c = [c for c in count.euler_factor(P[:3], 6, 3, p) if c["sizes"] and c["whole"]
                 and all(newton_next(c["e"], P, k) == P[k - 1] for k in range(4, K + 1))]
            tot += 1
            ok += len(c) == 1
            if len(c) == 1:
                rows[f"{p},{M}"] = c[0]["e"]
                checks[K - 3] += 1
    print(f"   -C(M) - 1 over p, p^2, p^3 gives one equation of six numbers of size p^(3/2) that predicts the further counts:"
          f" {ok} of {tot} good cases (7 <= p <= 47; further counts -> cases: {dict(checks)})")
    for key in ("7,0", "11,0", "11,3", "13,1"):
        print(f"   p, M = {key}: x^6 - e1 x^5 + e2 x^4 - ...: e = {rows[key]}")

    print("5. the massless field (m = 0, M = 6), a special value of both branches")
    two, four = {}, {}
    for p in engine.PRIMES:
        if p < 5:
            continue
        P = engine.power_sums(p, 3, 6, 3)
        c = [c for c in count.euler_factor(P[:1], 2, 2, p) if c["sizes"] and c["whole"] and newton_next(c["e"], P, 2) == P[1]
             and newton_next(c["e"], P, 3) == P[2]]
        if len(c) == 1:
            two[p] = c[0]["e"]
        if p <= 47:
            K = 4
            D = [doubler(p, k) for k in range(1, K + 1)]
            for eps in (1, -1):
                P = [-D[k][0][6 % p] - 1 - (eps * p) ** (k + 1) for k in range(K)]
                c = [c for c in count.euler_factor(P[:2], 4, 3, p) if c["sizes"] and c["whole"]
                     and all(newton_next(c["e"], P, k) == P[k - 1] for k in (3, 4))]
                if len(c) == 1:
                    four[p] = (eps, c[0]["e"])
    print(f"   branch (i): two numbers of size p at {len(two)} of {len([p for p in engine.PRIMES if p >= 5])} primes: x^2 - e1 x + e2, "
          + ", ".join(f"p = {p}: {e}" for p, e in list(two.items())[:6]))
    print(f"   branch (ii): four numbers of size p^(3/2) and one number eps p at {len(four)} of {len([p for p in engine.PRIMES if 5 <= p <= 47])} primes: "
          + ", ".join(f"p = {p}: eps = {v[0]}, e = {v[1]}" for p, v in list(four.items())[:4]))
    json.dump({"three": {f"{p},{M}": {"e": e, "sign": s} for (p, M), (e, s) in eq3.items()}, "six": rows,
               "massless_two": {str(p): e for p, e in two.items()},
               "massless_four": {str(p): {"eps": v[0], "e": v[1]} for p, v in four.items()}},
              open(os.path.join(HERE, "null_cells.json"), "w"))
    print("wrote null_cells.json")


if __name__ == "__main__":
    main()
