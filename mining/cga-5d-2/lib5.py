"""Shared code for mining/cga-5d-2: the free field on the 5D mesh, u1 + u2 + u3 + u4 + u5 = M, u = X + 1/X.

The piece that is new in n dimensions (mining/cga-5d/engine.py, checked there against enumeration) is

    B_n(M) = (-1 - sum over b != 0 of S_n(g(b)) e(-b M)) / q,    g(b) = -sum over X != 0 of e(b (X + 1/X)),

with S_0 = 1, S_1 = g, S_(j+1) = g S_j - q S_(j-1). B_5(M) over the field of p^k elements is the sum of the k-th
powers of the five numbers at p.

    B_prime(p)            B_n(M) for every M modulo p, n = 1..5, over the field of p elements (any odd p, one transform)
    pieces(p, k)          the same over p^k elements, through count.Field, cached (copy of cga-5d/engine.py)
    B_two(k)              the same over the field of 2^k elements (Walsh transform), every M in the field
    local_factor(M, p, B) the factor [1, c1, c2, ...] at p of the 5D piece at the fraction M, as far as a_n, n <= B, needs
    coefficients(...)     a_1 .. a_B from the factors
    check(...)            bits to which the functional equation holds (PARI lfuncheckfeq)

Run time: B_prime(10007) 5 ms; pieces(p, 2) for p near 300 about 1 s.
"""
import json
import os
import sys
from fractions import Fraction

import numpy as np
import scipy.fft

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
EW = os.path.join(ROOT, "mining", "electroweak-vacuum")      # for ewcount (the field of 2^k elements); appended, so
if EW not in sys.path:                                       # that its values.py does not hide the one of this folder
    sys.path.append(EW)
from route import count  # noqa: E402

CACHE = os.path.join(HERE, "cache")
LD = np.longdouble
SPECIAL = [10, 6, 2, -2, -6, -10]
EPS = {10: 1, 6: -1, 2: 1, -2: -1, -6: 1, -10: -1}      # product of the step factors at the double point
_fields = {}


def primes(a, b):
    """primes p with a <= p < b"""
    s = np.ones(b, dtype=bool)
    s[:2] = False
    for i in range(2, int(b ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return [int(p) for p in np.nonzero(s)[0] if p >= a]


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def kronecker(a, p):
    if p == 2:
        return 0 if a % 2 == 0 else (1 if a % 8 in (1, 7) else -1)
    return legendre(a, p)


def _S(g, q, nmax=5):
    S_prev, S = np.ones_like(g), g.copy()
    yield 1, S
    for n in range(2, nmax + 1):
        S_prev, S = S, g * S - q * S_prev
        yield n, S


def B_prime(p, ns=(5,)):
    """{n: int64 array of B_n(M), M = 0 .. p-1} over the field of p elements"""
    x = np.arange(1, p, dtype=np.int64)
    sq = np.zeros(p, dtype=np.int64)
    sq[(x * x) % p] = 1
    chi = 2 * sq - 1
    chi[0] = 0
    u = np.arange(p, dtype=np.int64)
    c = 1 + chi[(u * u - 4) % p]
    g = -scipy.fft.fft(c.astype(LD)).real
    out = {}
    for n, S in _S(g, p, max(ns)):
        if n not in ns:
            continue
        T = S.copy()
        T[0] = 0
        B = (-1 - scipy.fft.fft(T).real) / p
        near = np.rint(B)
        if float(np.max(np.abs(B - near))) > 1e-3:
            raise ValueError(f"p = {p}, n = {n}: transform lost precision")
        out[n] = near.astype(np.int64)
    return out


def field(p, k):
    if (p, k) not in _fields:
        _fields[(p, k)] = count.Field(p, k)
    return _fields[(p, k)]


def pieces(p, k, nmax=5):
    """{n: [B_n(M) for M = 0 .. p-1]} over the field of p^k elements; cached in cache/pieces_p_k.json"""
    path = os.path.join(CACHE, f"pieces_{p}_{k}.json")
    if os.path.exists(path):
        return {int(n): v for n, v in json.load(open(path)).items()}
    F = field(p, k)
    q = F.q
    g = -scipy.fft.fftn(F.c.astype(LD).reshape(F.shape())).real
    out = {}
    for n, S in _S(g, q, nmax):
        T = S.copy()
        T[(0,) * k] = 0
        v = T.sum(axis=tuple(range(k - 1))) if k > 1 else T
        B = (-1 - scipy.fft.fft(v).real) / q
        near = np.rint(B)
        if float(np.max(np.abs(B - near))) > 1e-3:
            raise ValueError(f"p = {p}, k = {k}, n = {n}: transform lost precision")
        out[n] = [int(x) for x in near]
    os.makedirs(CACHE, exist_ok=True)
    json.dump(out, open(path, "w"))
    _fields.pop((p, k), None)
    return out


def B_two(k, nmax=5):
    """{n: object array of B_n(M) for every M of the field of 2^k elements (bit patterns; 0 and 1 are the whole
    numbers modulo 2)}. In characteristic 2, c(u) = number of X != 0 with X + 1/X = u as before."""
    import ewcount as ew
    q = 1 << k
    c = ew.field2(k).astype(object)
    g = -ew.walsh(c)
    out = {}
    S_prev, S = np.array([1] * q, dtype=object), g.copy()
    for n in range(1, nmax + 1):
        if n > 1:
            S_prev, S = S, g * S - q * S_prev
        T = S.copy()
        T[0] = 0
        m = -1 - ew.walsh(T)
        assert all(int(x) % q == 0 for x in m)
        out[n] = np.array([int(x) // q for x in m], dtype=object)
    return out


def newton(ps):
    e = [Fraction(1)]
    for k in range(1, len(ps) + 1):
        e.append(sum((-1) ** (i - 1) * e[k - i] * ps[i - 1] for i in range(1, k + 1)) / k)
    return e


def factor_from_sums(ps):
    """[1, c1, c2, ...] of prod (1 - x_i T) from the power sums, with no assumption; None if not whole"""
    e = newton(ps)
    c = [(-1) ** i * e[i] for i in range(len(e))]
    if any(x.denominator != 1 for x in c):
        return None
    c = [int(x) for x in c]
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


def polmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def sign_character(M, p):
    """s = ((M^2-4)(M^2-36)(M^2-100) / p) for a fraction M whose denominator is prime to p"""
    M = Fraction(M)
    a, b = M.numerator, M.denominator
    return legendre((a * a - 4 * b * b) * (a * a - 36 * b * b) * (a * a - 100 * b * b), p)


def residue(M, p):
    M = Fraction(M)
    return M.numerator * pow(M.denominator, -1, p) % p


def met(M, p):
    """the special values that the fraction M meets modulo p (p odd, prime to the denominator)"""
    r = residue(M, p)
    return [v for v in SPECIAL if (r - v) % p == 0]


def good_factor(e1, e2, s, p):
    """five numbers x with x -> p^4 / x and product s p^10"""
    return [1, -e1, e2, -s * p * p * e2, s * p ** 6 * e1, -s * p ** 10]


def four_factor(e1, e2, s, p):
    """four numbers of size p^2 with product s p^8"""
    if s == 1:
        return [1, -e1, e2, -p ** 4 * e1, p ** 8]
    return [1, -e1, e2, p ** 4 * e1, -p ** 8]               # p^2, -p^2 and a pair: e2 is then forced by e1


def coefficients(factors, B):
    """a_0 .. a_B (a_0 unused) as Python whole numbers from {p: [1, c1, c2, ...]}"""
    an = np.zeros(B + 1, dtype=object)
    an[1] = 1
    for p in sorted(factors):
        c = factors[p]
        s, pk = [1], p
        while pk <= B:
            s.append(-sum(c[j] * s[len(s) - j] for j in range(1, min(len(s), len(c) - 1) + 1)))
            pk *= p
        new = an.copy()
        for k in range(1, len(s)):
            idx = np.arange(1, B // p ** k + 1)
            idx = idx[idx % p != 0]
            new[idx * p ** k] = an[idx] * s[k]
        an = new
    return an
