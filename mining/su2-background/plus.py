"""The even part of T[2][1] over fields of p^k elements, and its numbers at each prime (Fourier, Galois).

T[2][1](M) is the sum over the quadric of chi(u1^2-4) chi(u2^2-4) chi(u4^2-4). It splits under the swap of
directions 1 and 2 into an even and an odd part (symmetry.py). With a = u1 + u2, n = (u1 - u2)^2 and x = u3 + rho
the even part is a sum over a plane of numbers of the curves y^2 = x(x-1)(x-lam):

    T+(M) = chi(-1) + a(E0_M) + sum over a != 0 and x of chi(-a) chi((M-a-x)^2-4) L((2c - x^2 - 2a^2 + 8a - 16) / 16a),
    L(lam) = sum over x of chi(x (x-1) (x-lam)),        E0_M: y^2 = -(x^2 - 2(c-8)) ((x-M)^2 - 4).

Derivation: (u1^2-4)(u2^2-4) = ((a-4)^2 - n)((a+4)^2 - n)/16, and the circle u3^2 + rho^2 = c - u1^2 - u2^2 with
u3 + rho = x has 1 + chi(2c - a^2 - n - x^2) points. The sum over n of the product of three square tests is the
number of a curve with three known branch points. The points (u1, u2) of the field give the weight 1 + chi(n),
the conjugate pairs give 1 - chi(n); the even part keeps the 1.

This costs q^2 for one M, in place of q^3, so fields up to 5^6, 7^5, 11^4 and 13^4 are in reach.

Measured here:
  1. the formula equals the even part from symmetry.py at every M for p = 29, 31, 37 (both blocks);
  2. T+ + chi(-3) is divisible by q in every field tried;
  3. T+ = -chi(-3)(q + 1) - q chi(-1) - q (six numbers of size sqrt q): the equation of the six numbers at p
     (mirrored), fitted on three sums and tested on the further ones. The constants chi(-1) and chi(-3) were found
     by trying all pairs of whole numbers A + B (-1)^k up to 4 at p = 7, 11, 13 (one fit each).

Result: block A, 4 of 4 good pairs (p, M) reproduce the further sum; the fit fails at p = 5 and 7, where M = 8, 3
meet a special value. Block B: 6 of 6 good pairs, 10 of 10 further sums; it fails at (13, 3), where 13 divides
M^2 - 48. The six numbers split as 2 + 4 at some primes and not at others, so no curve of genus 1 splits off.

Run:  python3 mining/su2-background/plus.py          (about 5 minutes)
      python3 mining/su2-background/plus.py --quick  (fields below 4000 elements, about 20 seconds)
"""
import os
import sys
from fractions import Fraction

import numpy as np
import scipy.fft

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import su2count as S  # noqa: E402
from route import count  # noqa: E402

FIELDS = {5: 6, 7: 5, 11: 4, 13: 4, 17: 4}
MASSES = (8, 3)


def legendre_table(F):
    """L(lam) = sum over x of chi(x (x-1) (x-lam)) for every lam, by one transform"""
    q, shape = F.q, F.shape()
    x = np.arange(q)
    f = F.chi[F.mul(x, F.sub(x, np.full(q, 1)))].astype(float)
    g = F.chi[F.neg(x)].astype(float)                                # g(y) = chi(-y);  L(lam) = sum_x f(x) g(lam - x)
    out = scipy.fft.ifftn(scipy.fft.fftn(f.reshape(shape)) * scipy.fft.fftn(g.reshape(shape))).real.ravel()
    L = np.rint(out).astype(np.int64)
    assert np.abs(out - L).max() < 1e-3
    return L


def even_part(F, c, masses):
    """T+(M) for each M in masses, over the field F"""
    q, p = F.q, F.p
    el = F.num
    x = np.arange(q)
    sq = F.mul(x, x)
    w = F.chi[F.sub(sq, np.full(q, el(4)))]                          # w[y] = chi(y^2 - 4)
    L = legendre_table(F)
    inv16 = F.inv(np.array([el(16)]))[0]
    out = []
    for M in masses:
        # the term a = 0: -sum over x of chi((M-x)^2-4) chi(2c - 16 - x^2)
        y = F.sub(np.full(q, el(M)), x)
        total = -int((w[y] * F.chi[F.sub(np.full(q, el(2 * c - 16)), sq)]).sum())
        out.append(total)
    # a != 0. Put y = M - a - x, so that the weight chi(y^2 - 4) is the same row for every a and M.
    # a and a^p give the same term (M and c are whole numbers), so one a from each such set is summed.
    a_all = np.arange(1, q)
    orbit_min = a_all.copy()
    b = a_all.copy()
    for _ in range(F.k - 1):
        b = F.pow(b, p)
        orbit_min = np.minimum(orbit_min, b)
    a, size = np.unique(orbit_min, return_counts=True)
    n = len(a)
    chi_ma = F.chi[F.neg(a)]
    inv16a = F.mul(F.inv(a), np.full(n, inv16))
    a2 = F.mul(a, a)
    const = F.sub(F.add(np.full(n, el(2 * c - 16)), F.mul(np.full(n, el(8)), a)), F.mul(np.full(n, el(2)), a2))
    dig, wts = F.digits.astype(np.int32), F.weights.astype(np.int32)
    dsq = dig[sq]
    for i, M in enumerate(masses):
        m_minus_a = F.sub(np.full(n, el(M)), a)
        acc = 0
        for j in range(n):
            xx = ((dig[m_minus_a[j]] - dig) % p) @ wts               # x = M - a - y for every y
            num = ((dig[const[j]] - dsq[xx]) % p) @ wts              # 2c - 16 + 8a - 2a^2 - x^2
            lam = F.mul(num, inv16a[j])
            acc += int(size[j]) * int(chi_ma[j]) * int((w * L[lam]).sum())
        out[i] += acc
    return out


def fit(sums, p, degree=8):
    """the mirrored equation of `degree` numbers of size sqrt p from the first degree/2 sums; the further sums are tests"""
    half = degree // 2
    cands = count.euler_factor([Fraction(s) for s in sums[:half]], degree, 1, p)
    best = None
    for cand in cands:
        if not cand["whole"]:
            continue
        e = [1] + [int(v) for v in cand["e"]]
        # power sums from the equation by Newton's rule
        P = []
        for k in range(1, len(sums) + 1):
            s = sum((-1) ** (i - 1) * (e[i] if i <= degree else 0) * (P[k - i - 1] if k - i >= 1 else 0)
                    for i in range(1, k)) + ((-1) ** (k - 1) * k * e[k] if k <= degree else 0)
            P.append(s)
        further = sum(1 for k in range(half, len(sums)) if P[k] == sums[k])
        res = (further, len(sums) - half, cand)
        if best is None or res[0] > best[0]:
            best = res
    return best


if __name__ == "__main__":
    quick = "--quick" in sys.argv
    print("1. the formula against the even part of symmetry.py, every M")
    import symmetry as Y
    for c in (12, 20):
        ok = n = 0
        for p in (29, 31, 37):
            parts, _ = Y.parts(p, c)
            F = count.Field(p)
            mine = even_part(F, c, list(range(p)))
            ok += sum(int(mine[M] == parts["plus"][M]) for M in range(p))
            n += p
        print(f"   block c = {c}: equal at {ok} of {n} pairs (p, M)")
    print("2. and 3. fields of p^k elements; U = (T+ + chi(-3)) / q;  s_k = -U_k - chi(-1)^k - chi(-3)^k")
    import cypari
    pari = cypari.pari
    for c in (12, 20):
        for p, K in FIELDS.items():
            masses = MASSES if p < 17 else MASSES[:1]
            rows = {M: [] for M in masses}
            whole = True
            for k in range(1, K + 1):
                if quick and p ** k > 4000:
                    break
                F = count.Field(p, k)
                vals = even_part(F, c, masses)
                x3 = (1 if p % 3 == 1 else -1) ** k
                for M, v in zip(masses, vals):
                    whole &= (v + x3) % F.q == 0
                    rows[M].append((v + x3) // F.q)
            for M in masses:
                U = rows[M]
                x1, x3 = (1 if p % 4 == 1 else -1), (1 if p % 3 == 1 else -1)
                sums = [-u - x1 ** k - x3 ** k for k, u in enumerate(U, 1)]
                line = f"   c = {c}, p = {p}, M = {M}: U over p, p^2, .. = {U}; divisible by q: {whole}"
                if len(U) >= 4:
                    got = fit(sums, p, degree=6)
                    if got:
                        further, tried, cand = got
                        e = [int(v) for v in cand["e"]]
                        poly = pari("x^6") + sum((-1) ** (i + 1) * e[i] * pari(f"x^{5 - i}") for i in range(6))
                        fac = pari.factor(poly)
                        degs = [int(pari.poldegree(fac[0][i])) for i in range(len(fac[0]))]
                        line += (f"\n        six numbers: {poly}; sizes sqrt p: {cand['sizes']};"
                                 f" further sums reproduced: {further} of {tried}; factor degrees {degs}")
                    else:
                        line += "\n        six numbers: no whole-number fit"
                print(line, flush=True)
