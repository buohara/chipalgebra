"""Exact rational values of the 2D photon self-energy trace at diagonal momentum n=(1,1), by CRT over primes."""
import math, sys, os
sys.path.insert(0, os.path.dirname(__file__))
from fractions import Fraction
from loop_schwinger import pi_mod, pi_float

def isprime(m): return m > 1 and all(m % d for d in range(2, math.isqrt(m) + 1))
def reconstruct(r, M):
    a0, a1, b0, b1 = M, r, 0, 1
    while a1 * a1 * 2 > M:
        q = a0 // a1; a0, a1, b0, b1 = a1, a0 - q * a1, b1, b0 - q * b1
    return Fraction(a1, b1) if b1 > 0 else Fraction(-a1, -b1)

for N, nprimes in [(4, 6), (8, 6), (16, 12), (32, 40)]:
    r, M, p, prev, stable = 0, 1, 10**6 - (10**6 % (4 * N)) + 1, None, 0
    while stable < 3:
        while not isprime(p): p += 4 * N
        res = pi_mod(N, (1, 1), p)
        if res:
            t = (res[0][0][0] + res[0][1][1]) % p
            r = (r + M * ((t - r) * pow(M, -1, p) % p)) % (M * p); M *= p
            f = reconstruct(r, M)
            stable = stable + 1 if f == prev else 0
            prev = f
        p += 4 * N
    P = pi_float(N, (1, 1))
    assert abs(float(prev) - (P[0][0] + P[1][1])) < 1e-12
    print("N=%2d  trace = %s  = %.12f   4/pi - value = %.3e" % (N, prev, float(prev), 4 / math.pi - float(prev)))
