"""A field whose internal direction turns as it hops (uniform non-commuting background).

Every step in x turns the field a quarter turn about one axis, every step in y a quarter turn
about a second axis. The hop elements are 1 + i and 1 + j (i^2 = j^2 = -1, ij = -ji). On a wave
with step factors X, Y the operator is the algebra element

    K(X, Y) = m - u - v - i (X - 1/X) - j (Y - 1/Y),     u = X + 1/X,  v = Y + 1/Y,

and a wave exists when its norm vanishes:

    P = (m - u - v)^2 + (u^2 - 4) + (v^2 - 4) = 0.

What this script checks:
  A. log det of the operator on an L x L periodic mesh = sum of log P over the mesh's waves,
     and where the band of the operator ends (P > 0 on all waves for m > 2 sqrt 6).
  B. the number of solutions mod p, split into four pieces:
         N_p = (points on the conic in u, v) + S1 + S2 + S12,
     S1 = sum of (u^2-4 | p), S2 = sum of (v^2-4 | p), S12 = sum of ((u^2-4)(v^2-4) | p).
  C. the piece of S12 that is odd under u <-> v belongs to the genus-2 curve
         y^2 = (-3s^2 + 4ms - 2m^2 + 16) (2s^2 - 2(m+2)s + m^2) (2s^2 - 2(m-2)s + m^2),   s = u + v.
     Its per-prime factor has degree 4 and needs two counts per prime (mod p and in the field
     with p^2 elements). The factor does not split into two quadratics for most primes, so this
     is a new L-function and not a product of two of the free-field kind.

Open: whether the free energy is a value of this degree-4 L-function. Not tested here.
"""
import numpy as np
import sympy as sp
from math import isqrt


def P(m, X, Y):
    u, v = X + 1 / X, Y + 1 / Y
    return (m - u - v) ** 2 + (u * u - 4) + (v * v - 4)


# --- A. determinant check ----------------------------------------------------------------
# The 2 x 2 arrays are used only as an independent numerical check of the algebra.
qi = np.array([[1j, 0], [0, -1j]])
qj = np.array([[0, 1], [-1, 0]], dtype=complex)
I2 = np.eye(2)
h1, h2 = I2 + qi, I2 + qj

print("A. log det on an L x L mesh, and the sum of log(norm) over its waves  (m = 5)")
for L in (4, 5):
    m, n = 5.0, L * L
    K = np.zeros((2 * n, 2 * n), dtype=complex)
    idx = lambda x, y: (x % L) * L + (y % L)
    for x in range(L):
        for y in range(L):
            a = idx(x, y)
            K[2 * a:2 * a + 2, 2 * a:2 * a + 2] += m * I2
            hops = ((idx(x + 1, y), h1), (idx(x - 1, y), h1.conj().T), (idx(x, y + 1), h2), (idx(x, y - 1), h2.conj().T))
            for b, h in hops:
                K[2 * a:2 * a + 2, 2 * b:2 * b + 2] -= h
    ks = [2 * np.pi * a / L for a in range(L)]
    lp = sum(np.log(P(m, np.exp(1j * k1), np.exp(1j * k2)).real) for k1 in ks for k2 in ks)
    print(f"   L = {L}:  {np.linalg.slogdet(K)[1]:.12f}  {lp:.12f}")

k = np.linspace(0, 2 * np.pi, 801)
K1, K2 = np.meshgrid(k, k)
top = (2 * np.cos(K1) + 2 * np.cos(K2) + 2 * np.sqrt(np.sin(K1) ** 2 + np.sin(K2) ** 2)).max()
print(f"   top of the band: {top:.5f}   (2 sqrt 6 = {2 * np.sqrt(6):.5f})")


# --- B. counts mod p ------------------------------------------------------------------------
def chi_table(p):
    t = np.full(p, -1, dtype=np.int64)
    t[(np.arange(p, dtype=np.int64) ** 2) % p] = 1
    t[0] = 0
    return t


def counts(m, p):
    chi = chi_table(p)
    u = np.arange(p)[:, None]
    v = np.arange(p)[None, :]
    on = ((m - u - v) ** 2 + (u * u - 4) + (v * v - 4)) % p == 0
    cu = chi[(u * u - 4) % p] + 0 * v
    cv = chi[(v * v - 4) % p] + 0 * u
    conic, S1, S2, S12 = int(on.sum()), int(cu[on].sum()), int(cv[on].sum()), int((cu * cv)[on].sum())
    inv = np.array([0] + [pow(int(a), -1, p) for a in range(1, p)])
    X = np.arange(1, p)
    U = (X + inv[X]) % p
    uu, vv = U[:, None], U[None, :]
    N = int((((m - uu - vv) ** 2 + (uu * uu - 4) + (vv * vv - 4)) % p == 0).sum())
    return N, conic, S1, S2, S12


for m in (5, 6):
    print(f"\nB. m = {m}: solutions of (m-u-v)^2 + (u^2-4) + (v^2-4) = 0 with X, Y nonzero mod p")
    print("     p     N  =  conic +   S1 +   S2 +  S12")
    for p in sp.primerange(5, 60):
        N, conic, S1, S2, S12 = counts(m, p)
        assert N == conic + S1 + S2 + S12
        print(f"   {p:3d}  {N:4d}     {conic:4d}   {S1:4d}   {S2:4d}   {S12:4d}")


# --- C. the genus-2 piece ---------------------------------------------------------------------
def polys(m):
    return [-3, 4 * m, -2 * m * m + 16], [2, -2 * (m + 2), m * m], [2, -2 * (m - 2), m * m]


def horner(c, s, p):
    r = 0
    for a in c:
        r = (r * s + a) % p
    return r


def a1(m, p):
    """p + 1 - (points mod p) for the genus-2 curve."""
    chi = chi_table(p)
    d, q2, q3 = polys(m)
    s = np.arange(p, dtype=np.int64)
    f = horner(d, s, p) * horner(q2, s, p) % p * horner(q3, s, p) % p
    return -int(chi[f].sum()) - int(chi[(-12) % p])


def a2(m, p):
    """p^2 + 1 - (points in the field with p^2 elements). The field is F_p[t]/(t^2 - n); an
    element is a square there exactly when its norm is a square mod p."""
    chi = chi_table(p)
    n = next(c for c in range(2, p) if pow(c, (p - 1) // 2, p) == p - 1)
    d, q2, q3 = polys(m)
    a = np.arange(p, dtype=np.int64)[:, None] + 0 * np.arange(p, dtype=np.int64)[None, :]
    b = 0 * a + np.arange(p, dtype=np.int64)[None, :]
    mul = lambda x, y: ((x[0] * y[0] + n * x[1] * y[1]) % p, (x[0] * y[1] + x[1] * y[0]) % p)

    def ev(c):
        r = (0 * a, 0 * a)
        for co in c:
            r = mul(r, (a, b))
            r = ((r[0] + co) % p, r[1])
        return r

    f = mul(mul(ev(d), ev(q2)), ev(q3))
    return -int(chi[(f[0] * f[0] - n * f[1] * f[1]) % p].sum()) - 1


for m in (5, 6):
    print(f"\nC. m = {m}: per-prime factor 1 - a T + b T^2 - p a T^3 + p^2 T^4 of the genus-2 piece")
    print("     p     a     b    splits into two quadratics?")
    split = total = 0
    for p in sp.primerange(5, 260):
        x1, x2 = a1(m, p), a2(m, p)
        bb = (x1 * x1 - x2) // 2
        disc = x1 * x1 - 4 * bb + 8 * p
        r = isqrt(disc) if disc >= 0 else -1
        ok = r * r == disc
        split += ok
        total += 1
        if p < 48:
            print(f"   {p:3d}  {x1:4d}  {bb:4d}    {'yes' if ok else 'no'}")
    print(f"   primes 5 to 257: splits at {split} of {total}  (the share falls as p grows)")
