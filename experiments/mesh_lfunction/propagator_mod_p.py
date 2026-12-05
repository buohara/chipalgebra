"""The mesh propagator's walk series, G0 = sum_n C(2n,n)^2 / M^(2n+1) with M = 5, cut off after p terms
and read modulo p, compared with a_p, the per-prime count on the mesh's mass-shell curve."""
import math
M = 5
def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
primes = [p for p in range(7, 300) if all(p % d for d in range(2, int(p**0.5) + 1))]
ok_plain = ok_twist = 0
for p in primes:
    a_p = p - 3 - sum(1 + leg((M - x - pow(x, -1, p)) ** 2 - 4, p) for x in range(1, p))
    Minv2 = pow(M * M, -1, p)
    T = sum(math.comb(2 * n, n) ** 2 * pow(Minv2, n, p) for n in range(p)) % p
    ok_plain += (T - a_p) % p == 0
    ok_twist += (T - leg(-1, p) * a_p) % p == 0
    if p < 40: print("p=%2d  truncated series mod p = %2d   a_p = %2d   (-1/p) a_p mod p = %2d" % (p, T, a_p, (leg(-1, p) * a_p) % p))
print("primes tested: %d   matches a_p: %d   matches (-1/p) a_p: %d" % (len(primes), ok_plain, ok_twist))
