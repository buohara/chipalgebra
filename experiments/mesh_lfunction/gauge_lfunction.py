"""L-function of the 4D charged field in a uniform half-flux (face turn w = -1 in the 0-1 plane).

Reduced equation (placement4d.py, checked against the field count):
    (c - u2 - u3)^2 = 8 + U0 + U1,    c = m^2 + 8,
U0, U1 = X + 1/X for the two-step factors of the flux plane, u2, u3 = X + 1/X for the other two directions.
Every u is weighted by d(u) = #{X : X + 1/X = u} = 1 + g(u).

Counted over the field with q = p^k elements, k = 1..K. Pieces:
    T_q = sum of g(U0) g(U1) g(u2) g(u3) over solutions      (all four directions)
    N_q = sum of d(U0) d(U1) d(u2) d(u3) over solutions      (the full count)
Test: do T_q (k = 1..K) come from a fixed set of roots, sum of k-th powers?
Usage: python3 gauge_lfunction.py m K p1 p2 ...
"""
import sys
from fractions import Fraction

import numpy as np

from wzh_lfunction import field, newton


def setup(p, k):
    """elements of F_q as integer codes (base-p digits); log table; X + 1/X counts"""
    q = p ** k
    seq = field(p, k) if k > 1 else [(pow(2, 0, p),)] and None
    if k == 1:
        g0 = next(a for a in range(2, p) if all(pow(a, (p - 1) // r, p) != 1 for r in range(2, p) if (p - 1) % r == 0 and all(r % s for s in range(2, r))))
        seq = [(pow(g0, i, p),) for i in range(p - 1)]
    code = lambda v: sum(d * p ** i for i, d in enumerate(v))
    elems = np.array([code(v) for v in seq], dtype=np.int64)     # elems[i] = generator^i
    log = np.full(q, -1, dtype=np.int64)
    log[elems] = np.arange(q - 1)
    digits = np.array([[(e // p ** i) % p for i in range(k)] for e in range(q)], dtype=np.int64)
    n = q - 1
    cnt = np.zeros(q, dtype=np.int64)
    inv = elems[(-np.arange(n)) % n]
    u = ((digits[elems] + digits[inv]) % p) @ (p ** np.arange(k))
    np.add.at(cnt, u, 1)
    return q, elems, log, digits, cnt


def add(a, b, digits, p, k):
    return ((digits[a] + digits[b]) % p) @ (p ** np.arange(k))


def neg(a, digits, p, k):
    return ((-digits[a]) % p) @ (p ** np.arange(k))


def conv(f, p, k):
    """f * f over the additive group (Z/p)^k, f indexed by codes"""
    F = np.fft.fftn(f.reshape((p,) * k, order="F"))
    return np.rint(np.real(np.fft.ifftn(F * F))).astype(np.int64).reshape(-1, order="F")


def counts(p, k, m):
    q, elems, log, digits, cnt = setup(p, k)
    allc = np.arange(q)
    g = cnt - 1
    A = conv(g.astype(float), p, k)                              # sum over U0 + U1 = s of g g
    D = conv(cnt.astype(float), p, k)                            # same with d d
    c = (m * m + 8) % p
    cr = add(np.full(q, c, dtype=np.int64), neg(allc, digits, p, k), digits, p, k)   # c - r
    sq = np.zeros(q, dtype=np.int64)
    nz = cr != 0
    sq[nz] = elems[(2 * log[cr[nz]]) % (q - 1)]
    target = add(sq, np.full(q, (-8) % p, dtype=np.int64), digits, p, k)              # (c - r)^2 - 8
    T = int(np.dot(A.astype(object), A[target].astype(object)))
    N = int(np.dot(D.astype(object), D[target].astype(object)))
    return T, N


if __name__ == "__main__":
    m, K = int(sys.argv[1]), int(sys.argv[2])
    for p in map(int, sys.argv[3:]):
        Ts, Ns = [], []
        for k in range(1, K + 1):
            T, N = counts(p, k, m)
            Ts.append(T); Ns.append(N)
        print(f"p = {p}: T_q = {Ts}")
        print(f"        N_q = {Ns}", flush=True)


def pieces(p, k, m):
    """T split by r: generic r, and r where either curve degenerates (s in {0, 4, -4})"""
    q, elems, log, digits, cnt = setup(p, k)
    allc = np.arange(q)
    g = cnt - 1
    A = conv(g.astype(float), p, k)
    c = (m * m + 8) % p
    cr = add(np.full(q, c, dtype=np.int64), neg(allc, digits, p, k), digits, p, k)
    sq = np.zeros(q, dtype=np.int64)
    nz = cr != 0
    sq[nz] = elems[(2 * log[cr[nz]]) % (q - 1)]
    target = add(sq, np.full(q, (-8) % p, dtype=np.int64), digits, p, k)
    special = {0, 4 % p, (-4) % p}
    bad = np.isin(allc, list(special)) | np.isin(target, list(special))
    terms = A.astype(object) * A[target].astype(object)
    return int(terms[~bad].sum()), int(terms[bad].sum())


def split(p, k, m):
    """T = q + P1 + P2 + P3 with a(s) = -1 - A(s): P1 = sum a(r), P2 = sum a(f(r)), P3 = sum a(r) a(f(r)),
    f(r) = (c - r)^2 - 8. Also Y = sum_s chi(s + 8) a(s)."""
    q, elems, log, digits, cnt = setup(p, k)
    allc = np.arange(q)
    g = cnt - 1
    A = conv(g.astype(float), p, k)
    a = -1 - A
    c = (m * m + 8) % p
    cr = add(np.full(q, c, dtype=np.int64), neg(allc, digits, p, k), digits, p, k)
    sq = np.zeros(q, dtype=np.int64)
    nz = cr != 0
    sq[nz] = elems[(2 * log[cr[nz]]) % (q - 1)]
    target = add(sq, np.full(q, (-8) % p, dtype=np.int64), digits, p, k)
    ao = a.astype(object)
    P1, P2, P3 = int(ao.sum()), int(ao[target].sum()), int((ao * ao[target]).sum())
    # chi over F_q: +1 square, -1 non-square, 0 at 0
    chi = np.zeros(q, dtype=np.int64)
    nzc = log >= 0
    chi[nzc] = np.where(log[nzc] % 2 == 0, 1, -1)
    s8 = add(allc, np.full(q, 8 % p, dtype=np.int64), digits, p, k)
    Y = int((chi[s8].astype(object) * ao).sum())
    return q, P1, P2, P3, Y


def p3_generic(p, k, m):
    """P3 restricted to r where neither curve degenerates: r and f(r) not in {0, 4, -4}"""
    q, elems, log, digits, cnt = setup(p, k)
    allc = np.arange(q)
    g = cnt - 1
    A = conv(g.astype(float), p, k)
    a = (-1 - A).astype(object)
    c = (m * m + 8) % p
    cr = add(np.full(q, c, dtype=np.int64), neg(allc, digits, p, k), digits, p, k)
    sq = np.zeros(q, dtype=np.int64)
    nz = cr != 0
    sq[nz] = elems[(2 * log[cr[nz]]) % (q - 1)]
    target = add(sq, np.full(q, (-8) % p, dtype=np.int64), digits, p, k)
    special = [0, 4 % p, (-4) % p]
    ok = ~(np.isin(allc, special) | np.isin(target, special))
    return int((a[ok] * a[target][ok]).sum())
