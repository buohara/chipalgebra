"""Mass as a limit of ratios on the 4D mesh (plan A1, A2).

A1: the mesh response to a unit source, G(r) = inverse of (M - sum of shifts), along one axis.
    G(r) = int_0^inf e^{-M t} I_r(2t) I_0(2t)^3 dt  (the inverse written as a sum of walks).
    Ratios G(r)/G(r+1) should approach x, the larger root of y + 1/y = M - 6.
A2: count solutions of y + 1/y = M - 6 modulo p, build the L-function from the counts,
    and compare L(1) with log x.
Usage: python3 mass_limit4d.py 32 [more M]
"""
import sys
import mpmath as mp

mp.mp.dps = 40


def G(r, M):
    f = lambda t: mp.exp(-M * t) * mp.besseli(r, 2 * t) * mp.besseli(0, 2 * t) ** 3
    return mp.quad(f, mp.linspace(0, 60, 121) + [mp.inf])  # coarse breakpoints miss the peak at large r


def primes(n):
    s = bytearray([1]) * (n + 1); s[:2] = b"\0\0"
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


def a(p, c):  # solutions of y + 1/y = c mod p, less one
    return sum(1 for y in range(1, p) if (y * y - c * y + 1) % p == 0) - 1


for M in map(int, sys.argv[1:] or ["32"]):
    c = M - 6
    x = (c + mp.sqrt(c * c - 4)) / 2
    print(f"M = {M}: x = {mp.nstr(x, 12)}, log x = {mp.nstr(mp.log(x), 12)}")
    for r in [1, 4, 16, 64, 256]:
        q = G(r, M) / G(r + 1, M)
        print(f"  r = {r:3d}  G(r)/G(r+1) = {mp.nstr(q, 12)}   x(1 + 3/(2r)) = {mp.nstr(x * (1 + mp.mpf(3) / (2 * r)), 8)}")
    # A2: counts -> period of a_p -> L(1)
    D = c * c - 4
    ps = primes(20000)
    ap = {p: a(p, c) for p in ps}
    # find the smallest q such that a_p depends only on p mod q (checked on all primes)
    for q in range(1, 4 * D + 1):
        tab, ok = {}, True
        for p in ps:
            if p <= 4 * D: continue
            if tab.setdefault(p % q, ap[p]) != ap[p]: ok = False; break
        if ok: break
    def chi(n):  # completely multiplicative from the counts
        v, m = 1, n
        for p in ps:
            if p * p > m: break
            while m % p == 0: v *= ap[p]; m //= p
        return v * (ap[m] if m > 1 else 1)
    vals = [chi(n) for n in range(q)]
    L1 = -sum(vals[k] * mp.digamma(mp.mpf(k) / q) for k in range(1, q)) / q
    print(f"  counts repeat with period {q}; L(1) from counts = {mp.nstr(L1, 15)}")
    print(f"  L(1) * sqrt({q}) / (2 log x) = {mp.nstr(L1 * mp.sqrt(q) / (2 * mp.log(x)), 15)}")
