"""Made-up theory A: a mass term made with the pseudoscalar of the conformal algebra.

Cells. The field is a multivector on all 32 kinds of cell of the 5D mesh, signature (4, 1). The pseudoscalar I is
the 5-cell. It commutes with every basis k-vector and squares to -1, so it is the algebra's own unit i.

Equation. First-order field equation with an ordinary mass a and a pseudoscalar mass b:

    nabla psi = (a + b I) psi,        nabla = the mesh derivative of ga.py.

Source of each term. nabla^2 = Lap = sum_i sig_i (u_i - 2) on every cell. I does not commute with the mesh
derivative: I nabla(X) I^-1 = -nabla(1/X), the derivative of the dual mesh (forward and backward steps exchanged),
because I sends each cell to its dual cell. The sum nabla + (dual derivative) is left multiplication by the
vector with components v_i = X_i - 1/X_i, whose square is V = sum_i sig_i (u_i^2 - 4). This gives

    (nabla - b I)^2 = Lap + I^2 b^2 - b K,     K = (nabla + dual derivative) I,     K^2 = I^2 V,

and so the field has a wave exactly where

    (Lap - a^2 + I^2 b^2)^2 - I^2 b^2 V = 0.        In the signature (4, 1), I^2 = -1:
    (Lap - a^2 - b^2)^2 + b^2 V = 0,     Lap = u1 + u2 + u3 + u4 - u5 - 6,   V = u1^2 + u2^2 + u3^2 + u4^2 - u5^2 - 12.

Checks. (1) det(nabla - a - b I) = [that expression]^8 at random points, both signatures. (2) b = 0 gives
(Lap - a^2)^2 = 0, the free equation with mass a. (3) Long waves: u_i near 2 gives V near 4 Lap and the equation
becomes (Lap + b^2)^2 = 0 at a = 0, which is nabla^2 = (bI)^2 = -b^2, the sign that I^2 = -1 demands. (4) The
ordinary mass gives Lap = a^2, one equation in the sum of the u_i; the pseudoscalar mass adds the sum of the
u_i^2, so the count needs the joint distribution of both sums.

Count. With w = Lap - a^2 - b^2 the equation is the pair  sum_i sig_i u_i - w = kappa,  b^2 sum_i sig_i u_i^2
+ w^2 = 12 b^2,  kappa = 6 + a^2 + b^2. Both are sums of independent pieces, so a Fourier transform over the two
totals gives the count for every kappa modulo p at once: q transforms of length q.

Run:  python3 mining/cga-5d/pseudoscalar_mass.py      about 1 minute
"""
import json
import os
import random
import sys

import numpy as np
import scipy.fft
import sympy as sp

import engine
from engine import count

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(engine.ROOT, "experiments", "mesh_lfunction"))
import ga  # noqa: E402

LD = np.longdouble
CLD = np.clongdouble
SIG = [1, 1, 1, 1, -1]


def fast_counts(p, k, b2, sig5=-1):
    """N(kappa) for kappa = 0 .. p-1: solutions of (s - kappa)^2 + i2 b^2 (r - c) = 0 over the field of p^k elements,
    s = u1 + .. + u4 + sig5 u5, r = u1^2 + .. + u4^2 + sig5 u5^2, c = 4 (4 + sig5); i2 = -I^2 = +1 for (4, 1), -1 for
    (5, 0). b2 = b^2 is a whole number modulo p."""
    F = engine.field(p, k)
    q = F.q
    i2 = 1 if sig5 == -1 else -1
    root = np.exp(2j * np.pi * np.arange(p, dtype=LD) / p).astype(CLD)
    u = np.arange(q)
    usq = F.mul(u, u)
    c = F.c.astype(LD)
    cst = (4 * (4 + sig5) * i2 * b2) % p                     # the constant on the right of  i2 b^2 r + w^2 = cst
    coef = (i2 * b2) % p
    total = np.zeros(p, dtype=CLD)
    shape = F.shape()
    axes = tuple(range(k - 1))
    for beta in range(1, q):
        bu = F.mul(np.full(q, beta), usq)                    # beta u^2
        ph = root[F.mul(np.full(q, coef), bu) % p]           # psi(beta i2 b^2 u^2); the last digit is the prime field
        A = scipy.fft.fftn((c * ph).reshape(shape))          # G(alpha, beta i2 b^2)
        A5 = np.conj(A) if sig5 == -1 else A                 # the fifth direction enters with -u5^2 in (4, 1)
        H = scipy.fft.fftn(root[bu % p].reshape(shape))      # sum over w of psi(beta w^2 - alpha w)
        term = A ** 4 * A5 * H
        v = term.sum(axis=axes) if k > 1 else term
        total += scipy.fft.fft(v) * np.conj(root[int(F.mul(np.array([beta]), np.array([cst]))[0]) % p])
    main_div, main_rem = divmod((q - 1) ** 5 * q, q * q)        # the term beta = 0, kept exact
    frac = (LD(main_rem) + total.real) / LD(q * q)
    near = np.rint(frac)
    if float(np.max(np.abs(frac - near))) > 1e-2 or float(np.max(np.abs(total.imag))) > 1e-2 * q * q:
        raise ValueError(f"p = {p}, k = {k}: transform lost precision")
    return [main_div + int(v) for v in near]


def brute(p, kappa, b2, sig5=-1):
    """the same count over the field of p elements by plain enumeration of five step factors"""
    inv = np.array([0] + [pow(v, -1, p) for v in range(1, p)])
    i2 = 1 if sig5 == -1 else -1

    def f(a, b, c, d, e):
        us = [t + inv[t] for t in (a, b, c, d, e)]
        s = us[0] + us[1] + us[2] + us[3] + sig5 * us[4]
        r = us[0] ** 2 + us[1] ** 2 + us[2] ** 2 + us[3] ** 2 + sig5 * us[4] ** 2
        return (s - 2 * (4 + sig5) - (kappa - 2 * (4 + sig5))) ** 2 + i2 * b2 * (r - 4 * (4 + sig5))
    return count.torus_count(f, p, 5)


def det_mod(A, p):
    """determinants modulo p of a stack of square arrays (n, d, d), by elimination"""
    A = A % p
    n, d, _ = A.shape
    det = np.ones(n, dtype=np.int64)
    inv = np.array([0] + [pow(v, -1, p) for v in range(1, p)])
    idx = np.arange(n)
    for j in range(d):
        col = A[:, j:, j] != 0
        piv = col.argmax(axis=1) + j
        has = col.any(axis=1)
        det = np.where(has, det, 0)
        swap = has & (piv != j)
        rows_j, rows_p = A[idx, j].copy(), A[idx, piv].copy()
        A[idx[swap], j], A[idx[swap], piv[swap]] = rows_p[swap], rows_j[swap]
        det = np.where(swap, (-det) % p, det)
        pv = A[:, j, j]
        det = det * pv % p
        A[:, j] = A[:, j] * inv[pv][:, None] % p
        fac = A[:, :, j].copy()
        fac[:, j] = 0
        A = (A - fac[:, :, None] * A[:, j][:, None, :]) % p
    return det


def mesh_arrays(sig):
    W = [np.array(ga.wedge(5, i, sig).tolist(), dtype=np.int64) for i in range(5)]
    C = [np.array(ga.contract(5, i, sig).tolist(), dtype=np.int64) for i in range(5)]
    I = np.array(ga.left(5, 31, sig).tolist(), dtype=np.int64)
    return W, C, I


def brute_field(p, a, b, sig):
    """number of step factors modulo p at which nabla psi = (a + b I) psi has a nonzero solution: 32 x 32 determinants"""
    W, C, I = mesh_arrays(sig)
    side = p - 1
    idx = np.arange(side ** 5)
    X = [(idx // side ** j) % side + 1 for j in range(5)]
    inv = np.array([0] + [pow(v, -1, p) for v in range(1, p)])
    n = 0
    for lo in range(0, len(idx), 4000):
        sl = slice(lo, lo + 4000)
        A = np.zeros((len(idx[sl]), 32, 32), dtype=np.int64)
        for i in range(5):
            A += W[i][None] * (X[i][sl] - 1)[:, None, None] + C[i][None] * (1 - inv[X[i][sl]])[:, None, None]
        A -= a * np.eye(32, dtype=np.int64)[None] + b * I[None]
        n += int(np.count_nonzero(det_mod(A, p) == 0))
    return n


def main():
    print("1. the equation from the algebra (ga.py), exact arithmetic at random points")
    random.seed(11)
    from sympy.polys.matrices import DomainMatrix
    for sig in ([1, 1, 1, 1, 1], SIG):
        ok = tot = 0
        dual = True
        for _ in range(3):
            X = [sp.Rational(random.randint(2, 9), random.randint(2, 9)) for _ in range(5)]
            a, b = sp.Rational(random.randint(1, 5), 3), sp.Rational(random.randint(1, 5), 7)
            N = ga.nabla(5, X, sig)
            I = ga.left(5, 31, sig)
            I2 = (I * I)[0, 0]
            dual &= (I * N * I.inv() + ga.nabla(5, [1 / v for v in X], sig)).is_zero_matrix
            u = [v + 1 / v for v in X]
            lap = sum(s * (ui - 2) for s, ui in zip(sig, u))
            V = sum(s * (ui * ui - 4) for s, ui in zip(sig, u))
            det = DomainMatrix.from_Matrix(N - a * sp.eye(32) - b * I).det()
            det = det.element if hasattr(det, "element") else det
            tot += 1
            ok += sp.nsimplify(det) == ((lap - a * a + I2 * b * b) ** 2 - I2 * b * b * V) ** 8
        print(f"   signature {sig}: I^2 = {I2}; I nabla(X) I^-1 = -nabla(1/X): {dual};"
              f" det(nabla - a - b I) = [(Lap - a^2 + I^2 b^2)^2 - I^2 b^2 V]^8: {ok} of {tot} points")

    print("2. count of the field equation (32 x 32 determinants modulo p) against the count of the equation, signature (4, 1)")
    ok = tot = 0
    for p, cases in ((5, [(0, 1), (1, 1), (2, 1), (0, 2), (1, 2)]), (7, [(0, 1), (1, 2)])):
        for a, b in cases:
            kappa = (6 + a * a + b * b) % p
            tot += 1
            ok += brute_field(p, a, b, SIG) == brute(p, kappa, b * b % p)
    print(f"   {ok} of {tot} cases (p = 5: five pairs (a, b); p = 7: two pairs)")

    print("3. the transform count against plain enumeration of the equation")
    ok = tot = 0
    for p in (5, 7, 11):
        for b2 in (1, 2):
            fast = fast_counts(p, 1, b2)
            for kappa in range(p):
                tot += 1
                ok += fast[kappa] == brute(p, kappa, b2)
    print(f"   {ok} of {tot} cases (p = 5, 7, 11; b^2 = 1, 2; every kappa), signature (4, 1)")
    ok = tot = 0
    for p in (5, 7):
        fast = fast_counts(p, 1, 1, sig5=1)
        for kappa in range(p):
            tot += 1
            ok += fast[kappa] == brute(p, kappa, 1, sig5=1)
    print(f"   {ok} of {tot} cases (p = 5, 7; b^2 = 1; every kappa), signature (5, 0)")

    print("4. limit b = 0: the count is the free count at M = kappa")
    ok = tot = 0
    for p in (5, 7):
        for kappa in range(p):
            tot += 1
            ok += brute(p, kappa, 0) == engine.count5(p, 1, kappa)
    print(f"   {ok} of {tot} cases (p = 5, 7; every kappa)")

    print("5. does the sign of the fifth direction change the count? (b^2 = 1, kappa - 2 (sum of signs) = 1)")
    for p in (7, 11, 13):
        n41 = fast_counts(p, 1, 1)[(6 + 1) % p]
        n50 = fast_counts(p, 1, 1, sig5=1)[(10 + 1) % p]
        print(f"   p = {p}: signature (4, 1): {n41};  signature (5, 0): {n50}")
    print(f"   p = 7, every kappa: (4, 1): {fast_counts(7, 1, 1)};  (5, 0): {fast_counts(7, 1, 1, sig5=1)}")

    print("6. counts for the pure pseudoscalar mass b = 1, a = 0 (kappa = 7), signature (4, 1)")
    data = {}
    for p in engine.PRIMES:
        if p < 5:
            continue
        row = {"1": fast_counts(p, 1, 1)}
        if p <= 47:
            row["2"] = fast_counts(p, 2, 1)
        if p <= 17:
            row["3"] = fast_counts(p, 3, 1)
        data[str(p)] = row
        print(f"   p = {p:2d}: N_p = {row['1'][7 % p]}" + (f", N over p^2 = {row['2'][7 % p]}" if "2" in row else "")
              + (f", over p^3 = {row['3'][7 % p]}" if "3" in row else ""), flush=True)
    json.dump(data, open(os.path.join(HERE, "pseudoscalar_counts.json"), "w"))

    print("7. the part of the count that varies with kappa (b = 1): N_p(kappa) - average over kappa")
    print("   p, largest |N - average| over kappa in units of p^2 and of p^(5/2), root mean square in the same units")
    for p in engine.PRIMES:
        if p < 7:
            continue
        N = np.array(data[str(p)]["1"], dtype=float)
        dev = N - N.mean()
        print(f"   {p:2d}  {np.max(np.abs(dev)) / p ** 2:8.2f} {np.max(np.abs(dev)) / p ** 2.5:7.2f}   {np.sqrt(np.mean(dev ** 2)) / p ** 2:8.2f} {np.sqrt(np.mean(dev ** 2)) / p ** 2.5:7.2f}")
    print("   the free row at the same primes: N_p(M) - average over M is B5 + 4 p B3 + 5 p^2 chi, at most 22 p^2")
    for p in (47, 97):
        B = engine.pieces(p, 1)
        N = np.array([engine.count5(p, 1, M) for M in range(p)], dtype=float)
        dev = N - N.mean()
        print(f"   free, p = {p}: largest {np.max(np.abs(dev)) / p ** 2:.2f} p^2, root mean square {np.sqrt(np.mean(dev ** 2)) / p ** 2:.2f} p^2")


if __name__ == "__main__":
    main()
