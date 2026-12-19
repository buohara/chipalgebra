"""Shared code for mining/cga-5d: the pieces of the free count on meshes of 1 to 5 dimensions, over fields of
q = p^k elements, with a cache on disk.

The count. With u_i = X_i + 1/X_i and c(u) = number of X != 0 with X + 1/X = u, the number of solutions of
u_1 + ... + u_n = M over a field of q elements is the n-fold sum of c. A Fourier transform over the q values
of u turns it into an n-th power. With g(b) = -(transform of c)(b) for b != 0,

    N_q(M) = ((q - 1)^n + (-1)^n sum over b != 0 of g(b)^n e(-b M)) / q.

g^n splits by size: g^5 = S_5 + 4 q S_3 + 5 q^2 S_1, with S_0 = 1, S_1 = g, S_(j+1) = g S_j - q S_(j-1).
The piece that is new in n dimensions is

    B_n(M) = (-1 - sum over b != 0 of S_n(g(b)) e(-b M)) / q,

and for n = 5

    N_q(M) = ((q - 1)^5 + 1) / q + 5 q + 4 + B_5(M) + 4 q B_3(M) + 5 q^2 chi(M^2 - 4).

route.count.convolve refuses five pieces once (q - 1)^5 > 2^62 (q > 5404). The transform here works on the
sums g(b), which are below 2 sqrt q, in extended precision, and checks that every B is a whole number.

    pieces(p, k)            {n: [B_n(M) for M = 0 .. p-1]} for n = 1 .. 5, over the field of p^k elements
    pieces_all(p, k)        {n: array of B_n(v) for every v in the field}, not cached
    power_sums(p, n, M, K)  [B_n(M) over p, p^2, ..., p^K]
    special(n)              the special values 2n, 2n - 4, ..., -2n

Run time: pieces(97, 3) takes about 2 seconds; the cache makes later calls immediate.
"""
import json
import os
import sys

import numpy as np
import scipy.fft

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
from route import count  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "cache")
LD = np.longdouble
NMAX = 5
PRIMES = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
_fields = {}


def field(p, k):
    if (p, k) not in _fields:
        _fields[(p, k)] = count.Field(p, k)
    return _fields[(p, k)]


def special(n):
    return [2 * (n - 2 * j) for j in range(n + 1)]


def _g(F):
    """g(b) = -(transform of c)(b) as an array of shape (p,)*k; real because c(u) = c(-u)"""
    return -scipy.fft.fftn(F.c.astype(LD).reshape(F.shape())).real


def _S(g, q, nmax=NMAX):
    S_prev, S = np.ones_like(g), g.copy()
    yield 1, S
    for n in range(2, nmax + 1):
        S_prev, S = S, g * S - q * S_prev
        yield n, S


def pieces_all(p, k, nmax=NMAX):
    """{n: B_n(v) for every element v of the field of p^k elements, as whole numbers (int64 or objects)}"""
    F = field(p, k)
    q = F.q
    g = _g(F)
    out = {}
    for n, S in _S(g, q, nmax):
        T = S.copy()
        T[(0,) * k] = 0
        m = scipy.fft.fftn(T).real.reshape(-1)                 # sum over b != 0 of S_n e(-b v); S is even in b
        B = (-1 - m) / q
        near = np.rint(B)
        if float(np.max(np.abs(B - near))) > 1e-3:
            raise ValueError(f"p = {p}, k = {k}, n = {n}: transform lost precision")
        out[n] = near.astype(np.int64)
    return out


def pieces(p, k, nmax=NMAX):
    """{n: [B_n(M) for M = 0 .. p-1]} over the field of p^k elements; cached in cache/pieces.json"""
    path = os.path.join(CACHE, f"pieces_{p}_{k}.json")
    if os.path.exists(path):
        return {int(n): v for n, v in json.load(open(path)).items()}
    F = field(p, k)
    q = F.q
    g = _g(F)
    out = {}
    for n, S in _S(g, q, nmax):
        T = S.copy()
        T[(0,) * k] = 0
        v = T.sum(axis=tuple(range(k - 1))) if k > 1 else T     # the last axis is the prime field
        m = scipy.fft.fft(v).real
        B = (-1 - m) / q
        near = np.rint(B)
        if float(np.max(np.abs(B - near))) > 1e-3:
            raise ValueError(f"p = {p}, k = {k}, n = {n}: transform lost precision")
        out[n] = [int(x) for x in near]
    os.makedirs(CACHE, exist_ok=True)
    json.dump(out, open(path, "w"))
    return out


def power_sums(p, n, M, K):
    return [pieces(p, k)[n][M % p] for k in range(1, K + 1)]


def count5(p, k, M):
    """N_q(M) for the 5D equation rebuilt from the pieces (whole M)"""
    B = pieces(p, k)
    q = p ** k
    m = M % p
    chi = 0 if (m * m - 4) % p == 0 else (1 if pow((m * m - 4) % p, (q - 1) // 2, p) == 1 else -1)
    if k % 2 == 0 and chi:
        chi = 1                                                # every element of F_p is a square in F_(p^2)
    return ((q - 1) ** 5 + 1) // q + 5 * q + 4 + B[5][m] + 4 * q * B[3][m] + 5 * q * q * chi
