"""The L-functions of the W, Z and Higgs on the 4D mesh: u1 + u2 + u3 + u4 = M, M = 18, 21, 32.

A. Counting over the fields with q = p^k elements, at primes not dividing 2M(M^2 - 16)(M^2 - 64):
       N_q = q^3 - 4 q^2 + 4 q - 7 - t_q - 3 q a_q(E_M),
   E_M the two-dimensional curve u + v = M, and t_q the k-th power sum of the four roots of
       1 - t_p T + e_p T^2 - p^3 t_p T^3 + p^6 T^4,     e_p = (t_p^2 - t_(p^2)) / 2.
   The factor is fixed by k = 1, 2; the counts for k = 3, 4 then test it. All roots have absolute
   value p^(-3/2). (An earlier version had 3q in place of 4q; it passed k = 1, 2 and fails k = 3.)
B. The other primes, and the whole L-function. Factors (odd primes dividing (M^2-16)(M^2-64) but
   not M: from counts with k <= 4; primes dividing M and the prime 2: from the exact recurrence
   of the counts, or by search), conductor N and sign of the functional equation s <-> 4 - s:
       Higgs  M = 32   N = 5040 = 2^4 3^2 5 7             sign +1
       W      M = 18   N = 480480 = 2^5 3 5 7 11 13       sign -1
       Z      M = 21   N = 672945 = 3 5 7 13 17 29        sign -1   (2 is a good prime)
   W and Z need 100000 coefficients (about 5 minutes); run with --all. Default: Higgs only.
C. Values, against the vacuum energy f4(M) = average of log(M - u1 - u2 - u3 - u4) and the
   tadpole G(M) = average of 1/(M - u1 - u2 - u3 - u4).
"""
import random
import sys
from fractions import Fraction
from math import comb

import numpy as np


def primes(a, b):
    return [p for p in range(a, b) if all(p % q for q in range(2, int(p ** 0.5) + 1))]


def field(p, k):
    """the nonzero elements of F_(p^k) as powers of a generator (tuples of k digits)"""
    q, rng = p ** k, random.Random(1)
    while True:
        f = [rng.randrange(p) for _ in range(k)]                 # x^k = -(f0 + f1 x + ...)

        def mul(a, b):
            res, cur = [0] * k, list(a)
            for i in range(k):
                if b[i]:
                    res = [(res[j] + b[i] * cur[j]) % p for j in range(k)]
                top = cur[-1]
                cur = [((cur[j - 1] if j else 0) - top * f[j]) % p for j in range(k)]
            return res

        for _ in range(6):
            g = [rng.randrange(p) for _ in range(k)]
            seq, e, seen = [], [1] + [0] * (k - 1), set()
            while tuple(e) not in seen and len(seq) < q:
                seen.add(tuple(e))
                seq.append(tuple(e))
                e = mul(e, g)
            if len(seq) == q - 1 and e == [1] + [0] * (k - 1):
                return seq


def sums(p, k, M):
    """(S2, T4) over F_(p^k): sums of prod g(u_i) over u1 + u2 = M and u1 + .. + u4 = M,
    g(u) = #{X : X + 1/X = u} - 1"""
    c = np.zeros((p,) * k)
    if k == 1:
        for x in range(1, p):
            c[(x + pow(x, -1, p)) % p] += 1
    else:
        seq = field(p, k)
        n = len(seq)
        for i, x in enumerate(seq):
            c[tuple((a + b) % p for a, b in zip(x, seq[(n - i) % n]))] += 1
    F = np.fft.fftn(c - 1)
    S2 = np.rint(np.real(np.fft.ifftn(F * F))).astype(np.int64)
    rev = S2
    for ax in range(k):
        rev = np.roll(np.flip(rev, axis=ax), 1, axis=ax)
    rev = np.roll(rev, M % p, axis=0)
    return int(S2[(M % p,) + (0,) * (k - 1)]), int(np.sum(S2.astype(object) * rev.astype(object)))


def t(p, k, M):
    q = p ** k
    s2, T4 = sums(p, k, M)                                       # a_q(E_M) = -1 - s2
    return -T4 - 3 - 2 * q + 3 * q * (1 + s2)


def newton(ps):
    e = [Fraction(1)]
    for k in range(1, len(ps) + 1):
        e.append(sum((-1) ** (i - 1) * e[k - i] * ps[i - 1] for i in range(1, k + 1)) / k)
    return e


def bad(M):
    return [p for p in primes(2, 200) if (2 * M * (M * M - 16) * (M * M - 64)) % p == 0]


if __name__ == "__main__":
    print("A. the degree-4 factor at good primes; counts over p^3 and p^4 elements against it")
    for name, M in (("W", 18), ("Z", 21), ("Higgs", 32)):
        good = [p for p in primes(5, 44) if p not in bad(M)]
        rows, ok_weil, ok_ext = [], True, True
        for p in good:
            K = 4 if p <= 19 else 2
            ts = [t(p, k, M) for k in range(1, K + 1)]
            e2 = Fraction(ts[0] ** 2 - ts[1], 2)
            poly = [1, -ts[0], e2, -p ** 3 * ts[0], p ** 6]
            ok_weil &= e2.denominator == 1 and bool(np.allclose(abs(np.roots([float(x) for x in poly])), p ** 1.5))
            r = np.roots([float(x) for x in poly])
            ok_ext &= all(abs(np.sum(r ** k).real - ts[k - 1]) < 1e-6 * p ** (1.5 * k) for k in range(3, K + 1))
            rows.append((p, ts[0], int(e2)))
        print(f"   {name} (M = {M}): bad primes {bad(M)};  (p, t_p, e_p) = {rows}")
        print(f"      roots of absolute value p^(-3/2): {ok_weil};  k = 3, 4 counts (p <= 19) match: {ok_ext}")

    # factors at bad primes: coefficients of 1, T, T^2, ...
    CASES = {
        "Higgs": (32, 30000, 5040, 1, {2: [1, -2], 3: [1, 0, -9], 5: [1, -11, 155, -625], 7: [1, -1, 287, 2401]}),
        "W": (18, 100000, 480480, -1, {2: [1], 3: [1, 1, 15, -81], 5: [1, -11, 155, -625], 7: [1, -1, 287, 2401],
                                       11: [1, -25, 935, 14641], 13: [1, -51, 2691, -28561]}),
        "Z": (21, 100000, 672945, -1, {2: [1, 1, -2, 8, 64], 3: [1, 1, 15, -81], 5: [1, 13, 35, -625], 7: [1, -31, 511, -2401],
                                       13: [1, -51, 2691, -28561], 17: [1, -35, 5219, -83521], 29: [1, -59, 25259, -707281]}),
    }
    try:
        import cypari
    except ImportError:
        sys.exit("   (cypari not installed)")
    import mpmath as mp
    pari = cypari.pari
    pari.allocatemem(4 * 10 ** 9)
    pari.default("realprecision", 30)
    domb = lambda n: sum(comb(n, k) ** 2 * comb(2 * k, k) * comb(2 * n - 2 * k, n - k) for k in range(n + 1))
    walks = [comb(2 * n, n) * domb(n) for n in range(200)]
    for name in (("Higgs", "W", "Z") if "--all" in sys.argv else ("Higgs",)):
        M, B, N, eps, fac = CASES[name]
        print(f"B. the {name} L-function, M = {M}")
        fac = dict(fac)
        counted = {}
        for p in fac:
            if p > 2 and M % p:
                e = newton([t(p, k, M) for k in range(1, 5)])
                c = [int((-1) ** i * e[i]) for i in range(5)]
                while c[-1] == 0:
                    c.pop()
                counted[p] = c == fac[p]
        print("   factors:", fac)
        print("   factors at odd bad primes not dividing M agree with counts over p, .., p^4:", counted)
        for p in primes(3, B):
            if p in fac:
                continue
            u = np.arange(p, dtype=np.int64)
            sq = np.zeros(p, dtype=bool)
            sq[(u * u) % p] = True
            v = (u * u - 4) % p
            F = np.fft.fft(np.where(v == 0, 0, np.where(sq[v], 1, -1)).astype(float))
            S2 = np.rint(np.real(np.fft.ifft(F * F))).astype(np.int64)
            T4 = int(np.dot(S2, np.roll(np.roll(S2[::-1], 1), M % p)))
            t1 = -T4 - 3 - 2 * p + 3 * p * (1 + int(S2[M % p]))
            fac[p] = [1, -t1, (t1 * t1 - t(p, 2, M)) // 2, -p ** 3 * t1, p ** 6] if p * p <= B else [1, -t1]
        an = np.zeros(B + 1, dtype=object)
        an[1] = 1
        for p in sorted(fac):
            c, s, pk = fac[p], [1], p
            while pk <= B:
                s.append(-sum(c[j] * s[len(s) - j] for j in range(1, min(len(s), len(c) - 1) + 1)))
                pk *= p
            new = an.copy()
            for k in range(1, len(s)):
                idx = np.arange(1, B // p ** k + 1)
                new[idx * p ** k] += an[idx] * s[k]
            an = new
        print("   a_1 .. a_12:", [int(x) for x in an[1:13]])
        pari(f"an={[int(x) for x in an[1:]]}")
        pari(f"L=lfuncreate([an,0,[-1,0,0,1],4,{N},{eps}])")
        print(f"   functional equation, conductor {N}, sign {eps:+d}: holds to", -int(pari("lfuncheckfeq(L)")), "bits")

        print("C. values")
        mp.mp.dps = 28
        print("   L(2) =", pari("lfun(L,2)"), " L'(2) =", pari("lfun(L,2,1)"))
        print("   L(3) =", pari("lfun(L,3)"), " L(4) =", pari("lfun(L,4)"))
        print("   L(0) = L'(0) = 0,  L''(0) =", pari("lfun(L,0,2)"))
        pari(f"E=ellinit([0,{M * M - 8},0,16,0])")
        print(f"   curve u + v = {M}: conductor", pari("ellglobalred(E)[1]"), " L'(E,-1) =", pari("lfun(E,-1,1)"))
        Mm = mp.mpf(M)
        f = mp.log(M) - sum(walks[n] / (2 * n * Mm ** (2 * n)) for n in range(1, 200))
        G = sum(walks[n] / Mm ** (2 * n + 1) for n in range(200))
        print(f"   f4({M}) =", mp.nstr(f, 22), f"  G({M}) =", mp.nstr(G, 22))
        g = lambda s: mp.mpf(str(pari(s)))
        vals = {"f4": f, "L''(0)/2": g("lfun(L,0,2)") / 2, "L'(E,-1)": g("lfun(E,-1,1)"), "zeta(3)/pi^2": mp.zeta(3) / mp.pi ** 2,
                "log 2": mp.log(2), "log 3": mp.log(3)}
        mp.mp.dps = 22
        names = list(vals)
        for keep in (names[:2], names[:3], names[:4], names):
            print("   whole-number relation (coefficients up to 1000) among", keep, ":", mp.pslq([vals[k] for k in keep], maxcoeff=1000, maxsteps=10 ** 6))
        center = "lfun(L,2)" if eps == 1 else "lfun(L,2,1)"
        hits = [j for j in range(-4, 5) if mp.pslq([G, g(center) * mp.pi ** j], maxcoeff=5000)]
        print("   powers j with G a rational multiple of (central value) pi^j:", hits)
