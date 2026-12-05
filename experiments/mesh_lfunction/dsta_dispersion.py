"""The layer map of a regular 1+1 mesh, F_next = (2 - Lambda) F - F_prev, on a wave with layer factor z
and in-layer factor x, gives one algebraic equation:   z + 1/z - 2 = r^2 (x + 1/x - 2) - mu^2
(r = layer thickness / cell width, mu = mass term). Count its solutions modulo primes."""
from fractions import Fraction
def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
primes = [p for p in range(5, 60) if all(p % d for d in range(2, int(p**0.5) + 1))]
def count(r2, mu2, p):
    r2p = r2.numerator * pow(r2.denominator, -1, p) % p
    mu2p = mu2.numerator * pow(mu2.denominator, -1, p) % p
    n = 0
    for x in range(1, p):
        c = (r2p * (x + pow(x, -1, p) - 2) - mu2p + 2) % p      # z + 1/z = c
        n += 1 + leg(c * c - 4, p)
    return n
print("massless, r^2 = 1 (thickness = width):   p - 1 - (solutions)/2 :", [p - 1 - count(Fraction(1), Fraction(0), p) // 2 for p in primes][:8], " (two straight lines z = x, z = 1/x)")
print("massless, r^2 = 1/2:  p - 2 - solutions =", [p - 2 - count(Fraction(1, 2), Fraction(0), p) for p in primes])
print("          is 2 a square mod p?          ", [leg(2, p) for p in primes])
print("massive,  r^2 = 1, mu^2 = 1:  a_p = p - 3 - solutions =", [p - 3 - count(Fraction(1), Fraction(1), p) for p in primes])
print("          Hasse bound 2 sqrt(p)                        ", [round(2 * p**0.5, 1) for p in primes])
