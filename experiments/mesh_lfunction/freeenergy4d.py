"""Massive 4D field: L'(2) against cross-products of the free-energy family with the loop family.

Free energy per site f(M) = average of log(M - u1 - .. - u4) = log det of the constraint per site; df/dM = tadpole.
In z = 1/M^2: f = -(1/2) log z - (1/2) sum_{n>=1} w_n z^n / n. Its companions F_k are the integrals (in -(1/2) dz/z)
of the tadpole's companions y_k (Frobenius solutions of the order-4 equation, periods4d.py).
Control: the Higgs L-function (sign +) has L'(2) != 0. Then W and Z (sign -), where L'(2) is the first nonzero value.
"""
import itertools
import sys

import mpmath as mp

import periods4d as P

K = P.K


def families(z, N=500):
    a = [[mp.mpf(1)] + [mp.mpf(0)] * (K - 1)]
    for n in range(1, N):
        num = P.pmul(P.poly_at(1, n - 1), a[n - 1])
        if n >= 2:
            num = [x + y for x, y in zip(num, P.pmul(P.poly_at(2, n - 2), a[n - 2]))]
        a.append([-v for v in P.pmul(num, P.pinv(P.poly_at(0, n)))])
    Lz = mp.log(z)
    S = [sum(a[n][k] * z ** n for n in range(N)) for k in range(K)]
    T = [sum((n * a[n][k] + (a[n][k - 1] if k else 0)) * z ** n for n in range(N)) for k in range(K)]
    # sum_{n>=1} a_n(eps) z^n / (n + eps), as a series in eps
    R = [mp.mpf(0)] * K
    for n in range(1, N):
        inv = P.pinv([mp.mpf(n), mp.mpf(1)] + [mp.mpf(0)] * (K - 2))
        term = P.pmul(a[n], inv)
        for k in range(K):
            R[k] += term[k] * z ** n
    y = [sum(Lz ** m / mp.factorial(m) * S[k - m] for m in range(k + 1)) for k in range(K)]
    ty = [sum(Lz ** m / mp.factorial(m) * T[k - m] for m in range(k + 1)) for k in range(K)]
    F = [-(Lz ** (k + 1) / mp.factorial(k + 1) + sum(Lz ** m / mp.factorial(m) * R[k - m] for m in range(k + 1))) / 2 for k in range(K)]
    return y, ty, F


def bases(y, ty, F):
    out = {}
    for i, j in itertools.combinations(range(4), 2):
        out[f"F{i}y{j}-F{j}y{i}"] = F[i] * y[j] - F[j] * y[i]
        out[f"F{i}ty{j}-F{j}ty{i}"] = F[i] * ty[j] - F[j] * ty[i]
    return out


def search(val, B, tol, maxc=3000, sizes=(1, 2, 3)):
    names = list(B)
    hits = []
    for k in range(-4, 5):
        for r in sizes:
            for combo in itertools.combinations(names, r):
                rel = mp.pslq([val * mp.pi ** k] + [B[c] for c in combo], maxcoeff=maxc, maxsteps=10 ** 5, tol=tol)
                if rel and rel[0]:
                    hits.append((k, combo, rel))
    return hits


if __name__ == "__main__":
    mp.mp.dps = 50
    LV = {"Higgs": (32, "-0.95493868414334230955"), "W": (18, "6.5628008531116472538"), "Z": (21, "4.7842039598944947433")}
    M = 32
    y, ty, F = families(mp.mpf(1) / M ** 2)
    from math import comb
    domb = lambda n: sum(comb(n, k) ** 2 * comb(2 * k, k) * comb(2 * n - 2 * k, n - k) for k in range(n + 1))
    f = mp.log(M) - sum(comb(2 * n, n) * domb(n) / (2 * n * mp.mpf(M) ** (2 * n)) for n in range(1, 300))
    print("check F0 = free energy:", mp.nstr(F[0], 25), mp.nstr(f, 25))
    for name in sys.argv[1:] or ["Higgs", "W", "Z"]:
        M, lv = LV[name]
        y, ty, F = families(mp.mpf(1) / M ** 2)
        B = bases(y, ty, F)
        B.update({f"F{i}": F[i] for i in range(4)})
        hits = search(mp.mpf(lv), B, tol=mp.mpf(10) ** -17)
        print(f"{name} (M = {M}) L'(2) = {lv}: {len(hits)} relations")
        for h in hits[:10]:
            print("   pi^", h[0], h[1], h[2])
