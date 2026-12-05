"""Probe: do the first interacting corrections on the 2D square mesh (mass^2 = 1, M = 5) land on
L-values of the same curve E (conductor 15) that gave the free energy?
  G(x)  : propagator on the infinite mesh
  G0    : G at coincident points          (first-order correction to the free energy is ~ G0^2)
  S_k   : sum over x of G(x)^k            (S3, S4: the first diagrams that are not built from G0 alone)"""
import mpmath as mp, sys, os
sys.path.insert(0, os.path.dirname(__file__))
mp.mp.dps = 45
M, R, n = 5, 60, 900                     # mesh mass parameter, cutoff radius for sums, trapezoid points

# G(x,y) = (1/2pi) int da cos(a x) rho(a)^|y| / sqrt(c^2-4),  c = M - 2cos a,  rho = (c - sqrt(c^2-4))/2
pts = [2 * mp.pi * j / n for j in range(n)]
c = [M - 2 * mp.cos(a) for a in pts]
s = [mp.sqrt(v * v - 4) for v in c]
rho = [(v - w) / 2 for v, w in zip(c, s)]
cosax = [[mp.cos(a * x) for a in pts] for x in range(R + 1)]
G = {}
pw = [1 / w for w in s]
for y in range(R + 1):
    for x in range(y, R + 1):
        G[(x, y)] = sum(cx * p for cx, p in zip(cosax[x], pw)) / n
    pw = [p * r for p, r in zip(pw, rho)]
def g(x, y):
    x, y = abs(x), abs(y)
    return G[(max(x, y), min(x, y))]
def S(k):
    return sum(g(x, y) ** k for x in range(-R, R + 1) for y in range(-R, R + 1) if max(abs(x), abs(y)) <= R)
G0 = g(0, 0)
assert abs(G0 - 2 / (mp.pi * M) * mp.ellipk(mp.mpf(16) / M**2)) < mp.mpf(10) ** -40
S2, S3, S4 = S(2), S(3), S(4)
# check S2 = -dG0/dM
dG = mp.diff(lambda t: 2 / (mp.pi * t) * mp.ellipk(16 / t**2), M)
assert abs(S2 + dG) < mp.mpf(10) ** -30, abs(S2 + dG)

# L-values of E from the coefficients used in mesh_lvalue.py
def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
primes = [p for p in range(3, 700) if all(p % d for d in range(2, int(p**0.5) + 1))]
ap = {p: p - 3 - sum(1 + leg((M - x - pow(x, -1, p)) ** 2 - 4, p) for x in range(1, p)) for p in primes}
ap[2], ap[5] = -1, 1
Nmax, cond = 700, 15
a = [0, 1] + [0] * (Nmax - 1)
for m in range(2, Nmax + 1):
    p = next(q for q in [2] + primes if m % q == 0)
    e, r = 0, m
    while r % p == 0: r //= p; e += 1
    a[m] = a[p**e] * a[r] if r > 1 else (ap[p] if e == 1 else ap[p] * a[m // p] - (0 if cond % p == 0 else p) * a[m // p // p])
A = 2 * mp.pi / mp.sqrt(cond)
L1 = 2 * sum(a[m] * mp.exp(-A * m) / m for m in range(1, Nmax + 1))
L2 = A**2 * sum(a[m] * (mp.gammainc(2, A * m) / (A * m) ** 2 + mp.gammainc(0, A * m)) for m in range(1, Nmax + 1) if a[m])
print("G0 =", mp.nstr(G0, 30)); print("L(E,1) =", mp.nstr(L1, 30))
print("G0 * pi / L(E,1) =", mp.nstr(G0 * mp.pi / L1, 30), " ->", mp.identify(G0 * mp.pi / L1))
print("S2 =", mp.nstr(S2, 25), "  S3 =", mp.nstr(S3, 25), "  S4 =", mp.nstr(S4, 25))

def hunt(name, target, basis):
    names, vals = zip(*basis)
    rel = mp.pslq([target] + list(vals), maxcoeff=2000, maxsteps=200000)
    print(name, "relation:", None if rel is None else {nm: c for nm, c in zip((name,) + names, rel) if c})
p = L1 / mp.pi; f = L2 / mp.pi**2; ip = 1 / mp.pi; ip2 = ip * ip
hunt("S2", S2, [("p", p), ("1/pi", ip), ("1/(pi^2 p)", ip2 / p), ("1", mp.mpf(1))])
hunt("S3", S3, [("p^3", p**3), ("p^2", p * p), ("p", p), ("p/pi^2", p * ip2), ("1/pi^2", ip2), ("f", f), ("1", mp.mpf(1))])
hunt("S3 with S2", S3, [("p^3", p**3), ("p^2 S2", p * p * S2), ("p S2^2", p * S2 * S2), ("S2^3", S2**3), ("p", p), ("S2", S2), ("p/pi^2", p * ip2)])
hunt("S4", S4, [("p^4", p**4), ("p^3", p**3), ("p^2", p * p), ("p^2/pi^2", p * p * ip2), ("p", p), ("f", f), ("1", mp.mpf(1))])
