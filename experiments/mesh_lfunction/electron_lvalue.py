"""The lattice electron (Wilson-Dirac field) on the square mesh: constraint, count mod p, L-value.

The wave operator on a wave with step factors X, Y is an element of the algebra of the plane,

    K(X, Y) = m - u - v + e1 (X - 1/X) + e2 (Y - 1/Y),     u = X + 1/X,  v = Y + 1/Y,
    e1^2 = e2^2 = 1,  e1 e2 = -e2 e1.

A wave exists when K has no inverse, that is when its norm vanishes:

    P = (m - u - v)^2 - (u^2 - 4) - (v^2 - 4) = 2 (u - m)(v - m) - m^2 + 8.

At m = 2 this is (u - 2)(v - 2) = -2, or (X-1)^2 (Y-1)^2 + 2XY = 0.

What this script checks:
  A. log det of the operator on an L x L periodic mesh = sum of log P over the mesh's waves.
  B. the number of solutions mod p with X, Y nonzero is N_p = p - 3 - a_p, with a_p the per-prime
     number of the curve y^2 = x(x+1)(x-8) (conductor 24). Same rule as the free field.
  C. the free energy per site is  log 2 + 3 L'(E, 0),  L'(E, 0) = 24 L(E, 2) / (4 pi^2).

Measured (30-digit arithmetic): the ratio in C is 3.0 to 25 digits.
"""
import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 30


# --- A. determinant on a periodic mesh against the product of the norm over waves ---------
# The 2 x 2 arrays are used only as an independent numerical check of the algebra.
e1 = np.array([[0, 1], [1, 0]], dtype=complex)
e2 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2)


def check_det(m, L):
    n = L * L
    K = np.zeros((2 * n, 2 * n), dtype=complex)
    idx = lambda x, y: (x % L) * L + (y % L)
    for x in range(L):
        for y in range(L):
            a = idx(x, y)
            K[2 * a:2 * a + 2, 2 * a:2 * a + 2] += m * I2
            hops = ((idx(x + 1, y), I2 - e1), (idx(x - 1, y), I2 + e1),
                    (idx(x, y + 1), I2 - e2), (idx(x, y - 1), I2 + e2))
            for b, h in hops:
                K[2 * b:2 * b + 2, 2 * a:2 * a + 2] -= h
    ks = [2 * np.pi * a / L for a in range(L)]
    norm = lambda k1, k2: (m - 2 * np.cos(k1) - 2 * np.cos(k2)) ** 2 + 4 * np.sin(k1) ** 2 + 4 * np.sin(k2) ** 2
    return np.linalg.slogdet(K)[1], sum(np.log(norm(k1, k2)) for k1 in ks for k2 in ks)


print("A. log det on a 5 x 5 mesh, and the sum of log(norm) over its 25 waves")
for m in (2.0, 5.0):
    d, s = check_det(m, 5)
    print(f"   m = {m}:  {d:.12f}  {s:.12f}")


# --- B. count solutions mod p ----------------------------------------------------------------
def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def count(p):
    """Solutions of (X-1)^2 (Y-1)^2 + 2XY = 0 with X, Y nonzero mod p."""
    return sum(1 for X in range(1, p) for Y in range(1, p) if ((X - 1) ** 2 * (Y - 1) ** 2 + 2 * X * Y) % p == 0)


def a_p(p):
    """Per-prime number of y^2 = x (x+1) (x-8)."""
    return -sum(leg(x * (x + 1) * (x - 8), p) for x in range(p))


print("\nB. solutions of (X-1)^2 (Y-1)^2 + 2XY = 0 mod p")
print("     p   N_p    a_p    p - 3 - a_p")
for p in sp.primerange(5, 48):
    N, a = count(p), a_p(p)
    predicted = p - 3 - a
    print(f"   {p:3d}  {N:4d}  {a:5d}  {predicted:6d}  {'ok' if N == predicted else 'MISMATCH'}")


# --- C. free energy against the L-value --------------------------------------------------------
def inner(k1):
    """Average over k2 of log((u-2)(v-2) + 2), done in closed form."""
    b = 16 * mp.sin(k1 / 2) ** 2
    return mp.log((2 + b / 2 + mp.sqrt(4 + 2 * b)) / 2)


wave_integral = mp.quad(inner, mp.linspace(0, 2 * mp.pi, 9)) / (2 * mp.pi)

cond, nmax = 24, 600
primes = list(sp.primerange(2, nmax + 1))
ap = {p: a_p(p) for p in primes if p > 3}
ap[2], ap[3] = 0, -1          # the two primes dividing 24, from the curve's reduction there
a = [0, 1] + [0] * (nmax - 1)
for n in range(2, nmax + 1):
    p = next(q for q in primes if n % q == 0)
    e, r = 0, n
    while r % p == 0:
        r //= p
        e += 1
    if r > 1:
        a[n] = a[p ** e] * a[r]
    elif e == 1:
        a[n] = ap[p]
    else:
        a[n] = ap[p] * a[n // p] - (0 if cond % p == 0 else p) * a[n // p // p]


def L2(t):
    """L(E, 2) from the functional equation, with the integral split at t. The answer must not
    depend on t; that is the check that conductor 24 and the two special primes are right."""
    A = 2 * mp.pi / mp.sqrt(cond)
    lam = sum(a[n] * ((A * n) ** -2 * mp.gammainc(2, A * n * t) + mp.gammainc(0, A * n / t))
              for n in range(1, nmax + 1) if a[n])
    return lam * A ** 2


L_a, L_b = L2(mp.mpf(1)), L2(mp.mpf("1.3"))
Lp0 = cond * L_a / (4 * mp.pi ** 2)
print("\nC. free energy of the lattice electron at m = 2")
print("   L(E,2), integral split at 1.0 :", mp.nstr(L_a, 22))
print("   L(E,2), integral split at 1.3 :", mp.nstr(L_b, 22))
print("   wave integral  (free energy - log 2) :", mp.nstr(wave_integral, 25))
print("   L'(E,0) = 24 L(E,2) / (4 pi^2)      :", mp.nstr(Lp0, 25))
print("   ratio                                :", mp.nstr(wave_integral / Lp0, 25))
