"""The free field on meshes of 2 to 5 dimensions: how many numbers each prime gives.

Equation. On a mesh of n dimensions the second difference is sum_i (X_i + 1/X_i - 2) on every kind of cell
(ga.py, checked there for n = 1..4). A free field with mass has a wave where

    u_1 + ... + u_n = M,      u_i = X_i + 1/X_i,      M = 2n + m^2.

Check of sign and limit: the uniform wave X_i = 1 solves it at M = 2n, which is the field without mass.
For n = 2 this is the square family of the knowledge base, a curve. For n = 3, 4, 5 the equation has more
step factors than a curve and is a surface, a threefold, a fourfold. n = 4 is spacetime; n = 5 is the mesh whose
cells match the 32 basis k-vectors of the conformal algebra.

Count. Over a field of q = p^k elements let c(u) be the number of X with X + 1/X = u. The number of solutions
N_q(M) is the n-fold sum of c over u_1 + ... + u_n = M. A Fourier transform over the q values of u turns the
n-fold sum into an n-th power. With g(b) = -(transform of c)(b):

    N_q(M) = ((q - 1)^n + (-1)^n sum over b != 0 of g(b)^n e(-b M)) / q.

g^n splits by size:  g^n = S_n + (n - 1) q S_(n-2) + ...,  S_0 = 1, S_1 = g, S_(j+1) = g S_j - q S_(j-1).
The pieces S_(n-2), S_(n-4), ... are the sums of the meshes of n - 2, n - 4, ... dimensions at the same M.
The piece that is new in n dimensions is

    B_q(M) = (-1 - sum over b != 0 of S_n(g(b)) e(-b M)) / q.

Test. If the new piece consists of r numbers per prime, then B at q = p, p^2, p^3, ... is the sum of their
first, second, third, ... powers. The first r sums fix the r numbers (as the roots of one equation with whole
coefficients). The test is that this equation has whole coefficients, that its roots all have the size
p^((n-1)/2), and that it predicts the next sum, B at p^(r+1), which is counted separately.

Run:  python3 free_ladder.py        (about a minute)
"""
import itertools
import sys
from fractions import Fraction

import numpy as np
import scipy.fft
import sympy as sp

LD = np.longdouble


def irreducible(p, k):
    """coefficients f_0 .. f_(k-1) of a monic irreducible polynomial of degree k modulo p"""
    if k == 1:
        return [0]
    x = sp.Symbol("x")
    for tail in itertools.product(range(p), repeat=k):
        if tail[0] and sp.Poly(x ** k + sum(c * x ** j for j, c in enumerate(tail)), x, modulus=p).is_irreducible:
            return list(tail)


def field_c(p, k):
    """c(u) = number of X != 0 with X + 1/X = u, for every u in the field of p^k elements, as an array (p,)*k"""
    f = irreducible(p, k)
    q = p ** k
    U = np.indices((p,) * k).reshape(k, -1).T.astype(np.int64)          # row = coefficients of u

    def mul(a, b):
        prod = np.zeros((a.shape[0], 2 * k - 1), dtype=np.int64)
        for i in range(k):
            for j in range(k):
                prod[:, i + j] += a[:, i] * b[:, j]
        prod %= p
        for m in range(2 * k - 2, k - 1, -1):
            top = prod[:, m].copy()
            for j in range(k):
                prod[:, m - k + j] = (prod[:, m - k + j] - top * f[j]) % p
        return prod[:, :k]

    w = mul(U, U)
    w[:, 0] = (w[:, 0] - 4) % p                                           # u^2 - 4
    result = np.zeros_like(U)
    result[:, 0] = 1
    e = (q - 1) // 2                                                      # w^e is 1, -1 or 0: is w a square
    base = w
    while e:
        if e & 1:
            result = mul(result, base)
        base = mul(base, base)
        e >>= 1
    chi = np.where(result[:, 0] == 1, 1, np.where(result[:, 0] == p - 1, -1, 0))
    c = (1 + chi).reshape((p,) * k)
    assert c.sum() == q - 1
    return c


def pieces(p, k, nmax):
    """B_q(M) for n = 1..nmax and every M in 0..p-1, q = p^k; whole numbers, with the largest rounding seen"""
    q = p ** k
    c = field_c(p, k)
    g = -scipy.fft.fftn(c.astype(LD)).real
    S_prev, S, out, worst = np.ones_like(g), g.copy(), {}, 0.0
    for n in range(1, nmax + 1):
        if n > 1:
            S_prev, S = S, g * S - q * S_prev
        T = S.copy()
        T[(0,) * k] = 0
        v = T.sum(axis=tuple(range(1, k))) if k > 1 else T
        m = scipy.fft.fft(v).real                                         # sum over b != 0 of S_n e(-b M)
        B = (-1 - m) / q
        worst = max(worst, float(np.max(np.abs(B - np.rint(B)))))
        out[n] = [int(x) for x in np.rint(B)]
    return out, worst


def brute(p, n, M):
    """the count N_p(M) by direct sums over u, exact"""
    c = np.zeros(p, dtype=object)
    for x in range(1, p):
        c[(x + pow(x, -1, p)) % p] += 1
    tot = c.copy()
    for _ in range(n - 1):
        new = np.zeros(p, dtype=object)
        for a in range(p):
            if tot[a]:
                for b in range(p):
                    new[(a + b) % p] += tot[a] * c[b]
        tot = new
    return int(tot[M % p])


def from_pieces(p, n, M, B):
    """N_p(M) rebuilt from the pieces B^(n), B^(n-2), ... at q = p"""
    tot = Fraction((p - 1) ** n)
    for j in range(n // 2 + 1):
        m = n - 2 * j
        coef = sp.binomial(n, j) - (sp.binomial(n, j - 1) if j else 0)
        Sm = -(1 + p * B[m][M % p]) if m else (p - 1 if M % p == 0 else -1)
        tot += (-1) ** n * int(coef) * p ** j * Sm
    return tot / p


def equation(sums):
    """coefficients e_1 .. e_r of x^r - e_1 x^(r-1) + e_2 x^(r-2) - ... from the power sums P_1 .. P_r"""
    e = [Fraction(1)]
    for k in range(1, len(sums) + 1):
        e.append(sum((-1) ** (i - 1) * e[k - i] * sums[i - 1] for i in range(1, k + 1)) / k)
    return e[1:]


def test(p, n, r, sums):
    """does B at p, p^2, ... behave as the power sums of r numbers of size p^((n-1)/2): (whole, sizes, next)"""
    e = equation(sums[:r])
    whole = all(x.denominator == 1 for x in e)
    poly = [1.0] + [float((-1) ** (i + 1) * x) for i, x in enumerate(e)]
    roots = np.roots(poly)
    size = p ** ((n - 1) / 2)
    sizes = bool(np.all(np.abs(np.abs(roots) - size) < 1e-6 * size))
    nxt = sum((-1) ** (i - 1) * e[i - 1] * sums[r - i] for i in range(1, r + 1))
    return whole, sizes, nxt == sums[r], e


def main():
    plan = {2: [5, 7, 11, 13, 17, 19, 23], 3: [5, 7, 11, 13, 17, 19], 4: [5, 7, 11, 13], 5: [5, 7, 11]}
    kmax = {p: max(n + 1 for n, ps in plan.items() if p in ps) for p in sorted({p for ps in plan.values() for p in ps})}
    data, worst = {}, 0.0
    for p, K in kmax.items():
        for k in range(1, K + 1):
            data[(p, k)], w = pieces(p, k, 5)
            worst = max(worst, w)
        print(f"p = {p}: counted over fields of p, ..., p^{K} elements", file=sys.stderr, flush=True)
    print(f"largest distance of a computed B from a whole number: {worst:.1e}")

    # the pieces rebuild the direct count
    ok = total = 0
    for p in (5, 7, 11):
        for n in (2, 3, 4, 5):
            for M in range(p):
                total += 1
                ok += from_pieces(p, n, M, data[(p, 1)]) == brute(p, n, M)
    print(f"direct count N_p(M) = the count rebuilt from the pieces: {ok} of {total} cases (p = 5, 7, 11; n = 2..5; every M)")

    # the numbers recorded earlier: Higgs equation, n = 4, M = 32 (NOTES.md, wzh_lfunction.py)
    print("n = 4, M = 32, first number t_p for p = 11, 13:", [data[(p, 1)][4][32 % p] for p in (11, 13)], "(recorded earlier: 24, -92)")

    print()
    print("how many numbers per prime does the new piece have?")
    print(" n   size of each     with n numbers             with n - 1 numbers")
    for n, ps in plan.items():
        special = lambda p: {(2 * (n - 2 * j)) % p for j in range(n + 1)}
        res = {n: [0, 0], n - 1: [0, 0]}
        fails = []
        for p in ps:
            for M in range(p):
                if M in special(p):
                    continue
                sums = [data[(p, k)][n][M] for k in range(1, n + 2)]
                for r in (n, n - 1):
                    whole, sizes, nxt, _ = test(p, n, r, sums)
                    res[r][1] += 1
                    res[r][0] += whole and sizes and nxt
                    if r == n and not (whole and sizes and nxt):
                        fails.append((p, M))
        print(f" {n}   p^({n - 1}/2)        {res[n][0]:4d} of {res[n][1]:4d} cases pass      {res[n - 1][0]:4d} of {res[n - 1][1]:4d} pass"
              + (f"   fail: {fails[:6]}" if fails else ""))
    print("a case = one prime and one M modulo p, leaving out M = 2n, 2n - 4, ..., -2n (the special values)")

    print()
    print("examples: the equation whose roots are the numbers at p, for m^2 = 1 (M = 2n + 1)")
    for n in (2, 3, 4, 5):
        shown = 0
        for p in plan[n]:
            M = (2 * n + 1) % p
            if M in {(2 * (n - 2 * j)) % p for j in range(n + 1)} or shown == 2:
                continue
            shown += 1
            sums = [data[(p, k)][n][M] for k in range(1, n + 2)]
            whole, sizes, nxt, e = test(p, n, n, sums)
            terms = " ".join(f"{'-' if (-1) ** (i + 1) * x < 0 else '+'} {abs(x)}" + (f" x^{n - 1 - i}" if n - 1 - i > 1 else " x" if n - 1 - i == 1 else "")
                             for i, x in enumerate(e))
            print(f" n = {n}, p = {p:2d}:  x^{n} {terms} = 0    roots of size p^({n - 1}/2): {sizes}; predicts the next count: {nxt}")


if __name__ == "__main__":
    main()
