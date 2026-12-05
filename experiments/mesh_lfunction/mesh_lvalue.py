"""Free energy per site of a free field on the infinite square mesh with mass^2 = 1,
   f = average over momenta of log(5 - 2cos a - 2cos b),
compared with an L-value of the curve cut out by the mesh's own mass shell, 5 = x + 1/x + y + 1/y.
Claim tested (known in the literature as m(5) = 6 m(1) = 6 L'(E,0), E of conductor 15):
   f = 6 * 15 * L(E,2) / (4 pi^2)."""
import mpmath as mp
mp.mp.dps = 20
k = 5

def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)

def a_p(p):
    # points with x,y nonzero: for each x, y + 1/y = c has 1 + leg(c^2 - 4) solutions
    n = sum(1 + leg((k - x - pow(x, -1, p)) ** 2 - 4, p) for x in range(1, p))
    return p - 3 - n                      # the complete curve has 4 more points, at x or y = 0 or infinity

primes = [p for p in range(3, 400) if all(p % d for d in range(2, int(p**0.5) + 1))]
ap = {p: a_p(p) for p in primes}
ap[2], ap[5] = -1, 1                      # 2 and 5: the point count above does not apply (2 is even; the curve is singular mod 5).
                                          # These two values are taken from the known curve of conductor 15, not computed here.
print("a_p from counting points on the mass shell:", {p: ap[p] for p in [3, 5, 7, 11, 13, 17, 19, 23]})
assert all(abs(ap[p]) <= 2 * p**0.5 for p in primes if p > 5)

Nmax, cond = 400, 15
a = [0, 1] + [0] * (Nmax - 1)
for n in range(2, Nmax + 1):
    p = next(q for q in [2] + primes if n % q == 0)
    e, m = 0, n
    while m % p == 0: m //= p; e += 1
    if m > 1: a[n] = a[p**e] * a[m]
    elif e == 1: a[n] = ap[p]
    else: a[n] = ap[p] * a[n // p] - (0 if cond % p == 0 else p) * a[n // p // p]

A = 2 * mp.pi / mp.sqrt(cond)
Lam2 = sum(a[n] * ((1 / A) ** 2 * mp.gammainc(2, A * n) / n**2 + mp.gammainc(0, A * n)) for n in range(1, Nmax + 1) if a[n])
L2 = Lam2 * A**2                           # Lambda(2) = (sqrt N / 2 pi)^2 Gamma(2) L(E,2)
f = mp.quad(lambda x, y: mp.log(k - 2 * mp.cos(x) - 2 * mp.cos(y)), [0, mp.pi], [0, mp.pi]) / mp.pi**2
print("free energy per site           f =", mp.nstr(f, 15))
print("6 * 15 * L(E,2) / (4 pi^2)       =", mp.nstr(6 * cond * L2 / (4 * mp.pi**2), 15))
