"""Counts for the free electroweak sector on the 4D mesh: u1 + u2 + u3 + u4 = M, u_i = X_i + 1/X_i.

Shared by the other scripts of this folder. Run time of the self-test (python3 ewcount.py): about 1 second.

The count over a field of q elements is split as in experiments/mesh_lfunction/wzh_lfunction.py:

    N_q(M) = q^3 - 4 q^2 + 4 q - 7 - t_q(M) - 3 q a_q(E_M),        a_q(E_M) = q - 3 - N2_q(M),

N2 the count of the plane curve u + v = M. With g(u) = c(u) - 1 (c(u) = number of X with X + 1/X = u),
G2 = g * g (one transform) and T4(M) = sum_s G2(s) G2(M - s) (one whole-number dot product per M):

    N2_q(M) = q - 2 + G2(M),      N4_q(M) = q^3 - 4 q^2 + 6 q - 4 + T4(M),      t_q(M) = q - 3 + 3 q G2(M) - T4(M).

route.count.convolve refuses four pieces at once when q^4 > 2^62 (p > 215 over p^2 elements), so the fourfold sum is
done here as a transform for G2 and exact dot products. route.count.Field does not take p = 2; field2() does.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from route import count  # noqa: E402


def primes(a, b):
    """primes p with a <= p < b"""
    sieve = np.ones(max(b, 2), dtype=bool)
    sieve[:2] = False
    for i in range(2, int(b ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = False
    return [int(p) for p in np.nonzero(sieve)[0] if p >= a]


def special(M):
    """M (M^2 - 16)(M^2 - 64): the product of the distances from M to the special values 0, +-4, +-8"""
    return M * (M * M - 16) * (M * M - 64)


def bad_primes(M):
    """the primes dividing M (M^2 - 16)(M^2 - 64)"""
    n, out = abs(special(M)), []
    for p in primes(2, 200):
        if n % p == 0:
            out.append(p)
    return out


# ---------------------------------------------------------------- odd primes, any k (tables of route.count)
def tables(p, k):
    """(F, G2) for the field of p^k elements: G2[s] = sum over u of g(u) g(s - u)"""
    F = count.Field(p, k)
    g = F.c - 1
    return F, count.convolve(F, [g, g])


def t_from_tables(F, G2, M):
    """t_q(M), and the pieces (N4, N2), for a whole number M"""
    q, m = F.q, F.num(M)
    s = np.arange(q, dtype=np.int64)
    T4 = int(np.dot(G2, G2[F.sub(np.full(q, m, dtype=np.int64), s)]))
    return q - 3 + 3 * q * int(G2[m]) - T4, q ** 3 - 4 * q ** 2 + 6 * q - 4 + T4, q - 2 + int(G2[m])


def power_sums(p, Ms, K):
    """{M: [t_p, t_(p^2), ..., t_(p^K)]}"""
    out = {M: [] for M in Ms}
    for k in range(1, K + 1):
        F, G2 = tables(p, k)
        for M in Ms:
            out[M].append(t_from_tables(F, G2, M)[0])
    return out


# ---------------------------------------------------------------- odd primes, k = 1, fast (no tables)
def G2_prime(p):
    """G2 over the field of p elements. The cyclic sum of length p is done as a plain product of two series at a
    fast transform length and folded back, which is quicker than a transform of prime length. Exact: the
    rounding is checked."""
    import scipy.fft
    u = np.arange(p, dtype=np.int64)
    sq = np.zeros(p, dtype=np.int8)
    sq[(u * u) % p] = 1
    v = (u * u - 4) % p
    g = np.where(v == 0, 0, np.where(sq[v] == 1, 1, -1)).astype(np.float64)
    L = scipy.fft.next_fast_len(2 * p - 1, real=True)
    h = scipy.fft.rfft(g, L)
    full = scipy.fft.irfft(h * h, L)[:2 * p - 1]
    out = full[:p].copy()
    out[:p - 1] += full[p:]
    near = np.rint(out)
    if float(np.max(np.abs(out - near))) > 0.2:
        raise ValueError("transform lost precision")
    return near.astype(np.int64)


def t_prime(p, Ms):
    """{M: t_p(M)} for many M at once: one transform and one whole-number dot product per M"""
    G2 = G2_prime(p)
    rev2 = np.concatenate([G2[::-1], G2[::-1]])      # rev2[j] = G2[(p - 1 - j) mod p]
    out = {}
    for M in Ms:
        m = M % p
        T4 = int(np.dot(G2, rev2[p - 1 - m: 2 * p - 1 - m]))    # sum_s G2[s] G2[(m - s) mod p]
        out[M] = p - 3 + 3 * p * int(G2[m]) - T4
    return out


# ---------------------------------------------------------------- p = 2
def field2(k):
    """c[u] for the field of 2^k elements (elements = bit patterns; addition = XOR)"""
    import sympy as sp
    x = sp.Symbol("x")
    for tail in range(1, 1 << k, 2):
        poly = sp.Poly(x ** k + sum(((tail >> j) & 1) * x ** j for j in range(k)), x, modulus=2)
        if poly.is_irreducible:
            break
    q, red = 1 << k, tail

    def mulx(a):                                     # multiply every element of the array by x
        a = a << 1
        return np.where(a & q, (a ^ q) ^ red, a)

    def mul(a, b):                                   # arrays of elements
        out = np.zeros_like(a)
        cur = a.copy()
        for j in range(k):
            out ^= np.where((b >> j) & 1, cur, 0)
            cur = mulx(cur)
        return out

    X = np.arange(1, q, dtype=np.int64)
    inv, e, base = np.ones_like(X), q - 2, X.copy()  # X^(q-2) = 1/X
    while e:
        if e & 1:
            inv = mul(inv, base)
        base = mul(base, base)
        e >>= 1
    assert np.all(mul(X, inv) == 1)
    return np.bincount(X ^ inv, minlength=q).astype(np.int64)


def walsh(a):
    """Walsh-Hadamard transform (the Fourier transform of the additive group of the field of 2^k elements)"""
    a = a.astype(object).copy() if a.dtype == object else a.astype(np.int64).copy()
    h = 1
    while h < len(a):
        a = a.reshape(-1, 2, h)
        a = np.stack([a[:, 0] + a[:, 1], a[:, 0] - a[:, 1]], axis=1).reshape(-1)
        h *= 2
    return a


def counts2(k):
    """(N4, N2) at M = 0 and M = 1 over the field of 2^k elements: {0: (N4, N2), 1: (N4, N2)}"""
    q = 1 << k
    g = field2(k) - 1
    G2 = walsh(walsh(g) ** 2) // q
    out = {}
    for m in (0, 1):
        T4 = int(np.dot(G2, G2[np.arange(q) ^ m]))
        out[m] = (q ** 3 - 4 * q ** 2 + 6 * q - 4 + T4, q - 2 + int(G2[m]))
    return out


if __name__ == "__main__":
    # the split against plain enumeration (route.count.torus_count) at small primes, every M
    ok = tries = 0
    for p in (5, 7, 11):
        F, G2 = tables(p, 1)
        fast = t_prime(p, range(p))
        for M in range(p):
            f = lambda a, b, c, d: (a * b * c * d * (a + b + c + d - M) + b * c * d + a * c * d + a * b * d + a * b * c) % p
            t, N4, N2 = t_from_tables(F, G2, M)
            tries += 1
            ok += (count.torus_count(f, p, 4) == N4) and fast[M] == t
    print(f"fourfold count against plain enumeration, p = 5, 7, 11, every M: {ok} of {tries}")
    sym = sum(t_prime(p, [M])[M] == t_prime(p, [-M])[-M] for p in (5, 7, 11) for M in range(p))
    print(f"t_p(M) = t_p(-M): {sym} of {tries}")
    # the worked case of route/COUNTING.md
    s = power_sums(101, [9], 2)[9]
    print("M = 9, p = 101:", count.euler_factor(s, 4, 3, 101)[0])
    # p = 2: enumeration over the field of 4 and 8 elements
    for k in (2, 3):
        c = field2(k)
        q = 1 << k
        us = np.repeat(np.arange(q), c)              # the values u of all X != 0
        tot = np.bincount((us[:, None, None, None] ^ us[None, :, None, None] ^ us[None, None, :, None] ^ us[None, None, None, :]).ravel(), minlength=q)
        print(f"p = 2, field of {q} elements: N4 at M = 0, 1 by enumeration {int(tot[0])}, {int(tot[1])};"
              f" by transform {counts2(k)[0][0]}, {counts2(k)[1][0]}")
