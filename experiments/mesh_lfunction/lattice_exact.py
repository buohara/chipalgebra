"""One-loop bubble on a periodic N x N lattice, computed exactly: modular Fourier transforms
over F_p (p = 1 mod N), then Chinese remainder + rational reconstruction. Compared with floats."""
import math, cmath, itertools
from fractions import Fraction
N, m2 = 8, 1

def isprime(n):
    return n > 1 and all(n % d for d in range(2, math.isqrt(n) + 1))

def root_of_unity(p):                       # element of exact order N in F_p
    for g in range(2, p):
        w = pow(g, (p - 1) // N, p)
        if pow(w, N // 2, p) != 1: return w

def bubble_mod(p):
    w = root_of_unity(p); wi = pow(w, -1, p); inv = lambda a: pow(a, -1, p)
    # propagator in momentum space: 1 / (m^2 + sum_i (2 - w^k_i - w^-k_i))  -- exact in F_p
    Gk = {}
    for k in itertools.product(range(N), repeat=2):
        d = (m2 + sum(2 - pow(w, ki, p) - pow(wi, ki, p) for ki in k)) % p
        if d == 0: return None              # bad prime
        Gk[k] = inv(d)
    nn = inv(N * N)
    Gx = {x: nn * sum(Gk[k] * pow(w, k[0]*x[0] + k[1]*x[1], p) for k in Gk) % p for x in Gk}
    return sum(g * g for g in Gx.values()) % p      # vertex: pointwise product in position space

def reconstruct(r, M):                      # r mod M -> fraction a/b with |a|,b < sqrt(M/2)
    a0, a1, b0, b1 = M, r, 0, 1
    while a1 * a1 * 2 > M:
        q = a0 // a1; a0, a1, b0, b1 = a1, a0 - q * a1, b1, b0 - q * b1
    return Fraction(a1, b1)

primes, p = [], 10**9 - (10**9 % N) + 1
while len(primes) < 24:
    if isprime(p): primes.append(p)
    p += N
r, M, used = 0, 1, 0
for p in primes:
    b = bubble_mod(p)
    if b is None: continue
    r = (r + M * ((b - r) * pow(M, -1, p) % p)) % (M * p); M *= p; used += 1
exact = reconstruct(r, M)

Gk = {k: 1 / (m2 + sum(2 - 2 * math.cos(2 * math.pi * ki / N) for ki in k)) for k in itertools.product(range(N), repeat=2)}
flt = sum((sum(Gk[k] * cmath.exp(2j * math.pi * (k[0]*x[0] + k[1]*x[1]) / N) for k in Gk).real / N**2) ** 2 for x in Gk)
print("primes used:", used)
print("exact bubble =", exact)
print("as float     =", float(exact), "   direct float:", flt)
assert abs(float(exact) - flt) < 1e-12
