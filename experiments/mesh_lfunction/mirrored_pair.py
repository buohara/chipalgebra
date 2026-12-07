"""Mirrored-pair test for the two angles per prime (W, Z, Higgs masses, 4D).

At each good prime the degree-4 factor has angles th1, th2. Split into left and right turns,
alpha = (th1 + th2)/2, beta = (th1 - th2)/2, with halves a = 2 cos(alpha), b = 2 cos(beta) (so a b = 2(cos th1 + cos th2)).
Guess (from STA, where the volume element swaps the two SU(2) halves like complex conjugation): after scaling
by powers of p, the halves are a conjugate pair r +- q sqrt(d), with the same d at every prime.
Test: for scales lam = p^(i/4), mu = p^(j/4), is lam a + mu b a whole number (or half of one), is lam mu a b one, and is
(lam a - mu b)^2 = (whole number) x d with one d for all primes?
"""
import math
from fractions import Fraction

from angles import P  # noqa: F401  (same primes as angles.py)
from wzh_lfunction import bad, t


def squarefree(n):
    n, d, k = abs(n), 1, 2
    while k * k <= n:
        while n % (k * k) == 0:
            n //= k * k
        k += 1
    return n


def halves(p, M):
    t1, t2 = t(p, 1, M), t(p, 2, M)
    e = (t1 * t1 - t2) // 2
    S, Pq = t1 / (2 * p ** 1.5), (e / p ** 3 - 2) / 4
    disc = S * S - 4 * Pq
    c1, c2 = (S + math.sqrt(disc)) / 2, (S - math.sqrt(disc)) / 2
    th1, th2 = math.acos(max(-1, min(1, c1))), math.acos(max(-1, min(1, c2)))
    return 2 * math.cos((th1 + th2) / 2), 2 * math.cos((th1 - th2) / 2), t1, e


def near(x, tol=1e-6):
    return abs(2 * x - round(2 * x)) < tol


if __name__ == "__main__":
    for name, M in (("W", 18), ("Z", 21), ("Higgs", 32)):
        good = [p for p in P if p not in bad(M)][:9]
        H = {p: halves(p, M) for p in good}
        print(f"{name} (M = {M}), primes {good}")
        print("   p: t, e, e + 2p^3   (e = -2 p^3 is what equal-weight mirrored halves would need)")
        print("   " + "  ".join(f"{p}:{H[p][2]},{H[p][3]},{H[p][3] + 2 * p ** 3}" for p in good))
        best = None
        for i in range(0, 7):
            for j in range(i, 7):
                for swap in (False, True):
                    hits, ds = 0, set()
                    for p in good:
                        a, b = H[p][:2]
                        if swap:
                            a, b = b, a
                        lam, mu = p ** (i / 4), p ** (j / 4)
                        s, pr, df = lam * a + mu * b, lam * mu * a * b, (lam * a - mu * b) ** 2
                        if near(s) and near(pr) and near(df):
                            hits += 1
                            ds.add(squarefree(round(4 * df)))
                    if best is None or hits > best[0]:
                        best = (hits, i, j, swap, ds)
        h, i, j, swap, ds = best
        print(f"   best scaling p^({i}/4), p^({j}/4){' swapped' if swap else ''}: conjugate pair at {h} of {len(good)} primes"
              + (f", d values {sorted(ds)}" if ds else ""))
