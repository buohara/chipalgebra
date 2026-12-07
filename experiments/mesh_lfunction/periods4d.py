"""Massive 4D field (W, Z, Higgs masses): L-values against cross-products of periods.

The tadpole G(M) = average of 1/(M - u1 - u2 - u3 - u4) = (1/M) y0(z), z = 1/M^2, y0 = sum w_n z^n, w_n = closed
walks of length 2n on the 4D mesh. y0 obeys an order-4 equation (found by fitting the w_n, exact):
    [theta^4 - 4 z (2 theta + 1)^2 (5 theta^2 + 5 theta + 2) + 256 z^2 (theta + 1)^2 (2 theta + 1)(2 theta + 3)] y = 0,
theta = z d/dz, singular at z = 0, 1/64, 1/16 (M^2 = 64, 16: the bad primes). Order 4 matches degree 4 of the
L-function. Its four solutions at z = 0 are y0 (the tadpole) and y1, y2, y3 with log z, log^2 z, log^3 z
("periods": other loop-type integrals of the same family).
Test: is an L-value a whole-number combination of cross-products y_i theta y_j - y_j theta y_i times powers of pi?
"""
import sys

import mpmath as mp

from wzh_lfunction import bad, primes, t  # noqa: F401

mp.mp.dps = 40
K = 4                                                   # series in eps to order eps^3


def P(i, s):
    if i == 0:
        return s ** 4
    if i == 1:
        return -4 * (2 * s + 1) ** 2 * (5 * s ** 2 + 5 * s + 2)
    return 256 * (s + 1) ** 2 * (2 * s + 1) * (2 * s + 3)


def pmul(a, b):
    out = [mp.mpf(0)] * K
    for i in range(K):
        for j in range(K - i):
            out[i + j] += a[i] * b[j]
    return out


def pinv(a):
    out = [mp.mpf(0)] * K
    out[0] = 1 / a[0]
    for k in range(1, K):
        out[k] = -sum(a[j] * out[k - j] for j in range(1, k + 1)) / a[0]
    return out


def poly_at(i, n):                                      # P_i(n + eps) as a series in eps
    e = [mp.mpf(n), mp.mpf(1)] + [mp.mpf(0)] * (K - 2)
    def pw(x, k):
        r = [mp.mpf(1)] + [mp.mpf(0)] * (K - 1)
        for _ in range(k):
            r = pmul(r, x)
        return r
    one = [mp.mpf(1)] + [mp.mpf(0)] * (K - 1)
    sc = lambda c, x: [c * v for v in x]
    add = lambda *xs: [sum(v) for v in zip(*xs)]
    if i == 0:
        return pw(e, 4)
    if i == 1:
        a = add(sc(2, e), one)
        b = add(sc(5, pw(e, 2)), sc(5, e), sc(2, one))
        return sc(-4, pmul(pw(a, 2), b))
    a = add(e, one)
    return sc(256, pmul(pmul(pw(a, 2), add(sc(2, e), one)), add(sc(2, e), sc(3, one))))


def periods(z, N=400):
    """y_k and theta y_k at z, k = 0..3 (Frobenius basis, y_k = d^k/d eps^k / k! of z^eps sum a_n(eps) z^n)"""
    a = [[mp.mpf(1)] + [mp.mpf(0)] * (K - 1)]
    for n in range(1, N):
        num = pmul(poly_at(1, n - 1), a[n - 1])
        if n >= 2:
            num = [x + y for x, y in zip(num, pmul(poly_at(2, n - 2), a[n - 2]))]
        a.append([-v for v in pmul(num, pinv(poly_at(0, n)))])
    S = [sum(a[n][k] * z ** n for n in range(N)) for k in range(K)]
    T = [sum((n * a[n][k] + (a[n][k - 1] if k else 0)) * z ** n for n in range(N)) for k in range(K)]
    L = mp.log(z)
    y = [sum(L ** m / mp.factorial(m) * S[k - m] for m in range(k + 1)) for k in range(K)]
    ty = [sum(L ** m / mp.factorial(m) * T[k - m] for m in range(k + 1)) for k in range(K)]
    return y, ty


def show(M):
    from math import comb
    z = mp.mpf(1) / M ** 2
    y, ty = periods(z)
    domb = lambda n: sum(comb(n, k) ** 2 * comb(2 * k, k) * comb(2 * n - 2 * k, n - k) for k in range(n + 1))
    G = sum(comb(2 * n, n) * domb(n) / mp.mpf(M) ** (2 * n + 1) for n in range(300))
    print(f"M = {M}: tadpole G = {mp.nstr(G, 25)}, y0/M = {mp.nstr(y[0] / M, 25)}")
    minors = {f"W{i}{j}": y[i] * ty[j] - y[j] * ty[i] for i in range(4) for j in range(i + 1, 4)}
    for k, v in minors.items():
        print(f"   {k} = {mp.nstr(v, 20)}")


CASES = {
    "Higgs": (32, 30000, 5040, 1, {2: [1, -2], 3: [1, 0, -9], 5: [1, -11, 155, -625], 7: [1, -1, 287, 2401]}),
    "W": (18, 100000, 480480, -1, {2: [1], 3: [1, 1, 15, -81], 5: [1, -11, 155, -625], 7: [1, -1, 287, 2401],
                                   11: [1, -25, 935, 14641], 13: [1, -51, 2691, -28561]}),
    "Z": (21, 100000, 672945, -1, {2: [1, 1, -2, 8, 64], 3: [1, 1, 15, -81], 5: [1, 13, 35, -625], 7: [1, -31, 511, -2401],
                                   13: [1, -51, 2691, -28561], 17: [1, -35, 5219, -83521], 29: [1, -59, 25259, -707281]}),
}


def build_L(name, pari):
    """the degree-4 L-function, as in wzh_lfunction.py part B"""
    import numpy as np
    M, B, N, eps, fac = CASES[name]
    fac = dict(fac)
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
    pari(f"an={[int(x) for x in an[1:]]}")
    pari(f"L=lfuncreate([an,0,[-1,0,0,1],4,{N},{eps}])")
    return M, eps


def test(name):
    import cypari
    pari = cypari.pari
    pari.allocatemem(4 * 10 ** 9)
    pari.default("realprecision", 45)
    M, eps = build_L(name, pari)
    print(f"{name} (M = {M}): functional equation holds to", -int(pari("lfuncheckfeq(L)")), "bits")
    mp.mp.dps = 45
    y, ty = periods(mp.mpf(1) / M ** 2)
    Wm = {f"W{i}{j}": y[i] * ty[j] - y[j] * ty[i] for i in range(4) for j in range(i + 1, 4) if (i, j) != (1, 2)}
    ys = {f"y{i}": y[i] for i in range(4)}
    g = lambda s: mp.mpf(str(pari(s)).replace(" E", "e"))
    targets = {"L(1)": "lfun(L,1)", "L(2)": "lfun(L,2)", "L(3)": "lfun(L,3)", "L'(2)": "lfun(L,2,1)", "L(4)": "lfun(L,4)"}
    mp.mp.dps = 38
    for tn, ts in targets.items():
        val = g(ts)
        if abs(val) < mp.mpf(10) ** -30:
            print(f"   {tn} = 0")
            continue
        for label, basis in (("cross-products", Wm), ("single periods", ys)):
            for k in range(-4, 5):
                rel = mp.pslq([val * mp.pi ** k] + list(basis.values()), maxcoeff=10 ** 4, maxsteps=10 ** 6)
                if rel and rel[0] != 0:
                    print(f"   {tn} pi^{k} against {label}: relation {rel}  {list(basis)}")
        print(f"   {tn} = {mp.nstr(val, 20)} done", flush=True)


if __name__ == "__main__":
    show(32)
    for name in sys.argv[1:] or ["Higgs"]:
        test(name)
