"""Is the coincident-point propagator G0 (M = 5) an L-value of a quadratic twist of the conductor-15 curve?
G0 = (4/5) K(16/25) / (2 pi).  The companion period (4/5) K(9/25) should be a rational multiple of L(E,1)."""
import mpmath as mp
mp.mp.dps = 30
M = 5
def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
Nmax = 6000
primes = [p for p in range(3, Nmax) if all(p % d for d in range(2, int(p**0.5) + 1))]
ap = {p: p - 3 - sum(1 + leg((M - x - pow(x, -1, p)) ** 2 - 4, p) for x in range(1, p)) for p in primes}
ap[2], ap[5] = -1, 1
a = [0, 1] + [0] * (Nmax - 1)
for m in range(2, Nmax + 1):
    p = next(q for q in [2] + primes if m % q == 0)
    e, r = 0, m
    while r % p == 0: r //= p; e += 1
    a[m] = a[p**e] * a[r] if r > 1 else (ap[p] if e == 1 else ap[p] * a[m // p] - (0 if 15 % p == 0 else p) * a[m // p // p])

def kron(d, n):                              # Kronecker symbol (d/n) for fundamental d, n > 0
    r = 1
    for p in [2] + primes:
        if p * p > n: break
        while n % p == 0:
            n //= p
            r *= (0 if d % 2 == 0 else (1 if d % 8 in (1, 7) else -1)) if p == 2 else leg(d, p)
    if n > 1: r *= leg(d, n) if n != 2 else (0 if d % 2 == 0 else (1 if d % 8 in (1, 7) else -1))
    return r

def L1(d, cond):                             # L(E twisted by d, 1), assuming sign +1
    A = 2 * mp.pi / mp.sqrt(cond)
    return 2 * sum(a[m] * kron(d, m) * mp.exp(-A * m) / m for m in range(1, Nmax + 1) if a[m])

A = 2 * mp.pi / mp.sqrt(15)
L1E = 2 * sum(a[m] * mp.exp(-A * m) / m for m in range(1, 600))
P_other = mp.mpf(4) / 5 * mp.ellipk(mp.mpf(9) / 25)
P_G0 = mp.mpf(4) / 5 * mp.ellipk(mp.mpf(16) / 25)        # = 2 pi G0
print("companion period / L(E,1) =", mp.nstr(P_other / L1E, 20))
for d in (-4, -7, -8, -11, -19, -23, -31):
    v = L1(d, 15 * d * d)
    if abs(v) > 1e-8:
        print("d = %4d   2 pi G0 / (sqrt|d| L(E_d,1)) = %s" % (d, mp.nstr(P_G0 / (mp.sqrt(-d) * v), 18)))
    else:
        print("d = %4d   L-value vanishes (sign -1)" % d)
