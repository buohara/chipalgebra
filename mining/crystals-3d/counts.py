"""Fast counts of solutions over the field of q = p^k elements for the three cubic families, for every energy at once.

    pcu   u1 + u2 + u3 = t                    one Fourier transform over the values (count.convolve)
    bcu   u1 u2 u3 = t   (half steps)         one Fourier transform over the powers of a generator
    fcu   (1 + X + Y + Z)(1 + 1/X + 1/Y + 1/Z) = t + 4   (primitive steps)
          with w = 1 + X + Y, w* = 1 + 1/X + 1/Y, n = w w*, the equation is  w* Z^2 + (n - 3 - t) Z + w = 0,
          so the count is a sum over the distribution h[n] of the square test of (n - 3 - t)^2 - 4 n.

u = x + 1/x, and c(u) is the number of x with that u (Field.c). dia is fcu at t = E^2 - 4.
Each fast count is checked against plain enumeration (count.torus_count) by check().

Run:  python3 mining/crystals-3d/counts.py        (the checks: about 1 second)
"""
import os
import sys

import numpy as np
import scipy.fft

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from route import count  # noqa: E402

_fields = {}


def field(p, k):
    if (p, k) not in _fields:
        _fields[(p, k)] = count.Field(p, k)
    return _fields[(p, k)]


def pcu(F):
    """N[t] for every t in the field: number of (X, Y, Z) with u1 + u2 + u3 = t"""
    return count.convolve(F, [F.c] * 3)


def bcu_half(F):
    """N[t] for every t != 0 (N[0] is set to -1): number of half steps (x, y, z) with u1 u2 u3 = t"""
    q = F.q
    d = F.c[F.exp].astype(np.float64)                  # d[k] = c(g^k)
    h = scipy.fft.rfft(d)
    conv = scipy.fft.irfft(h ** 3, n=q - 1)
    near = np.rint(conv)
    assert float(np.max(np.abs(conv - near))) < 0.2
    out = np.full(q, -1, dtype=np.int64)
    out[F.exp] = near.astype(np.int64)
    return out


def fcu_h(F):
    """h[n] = number of (X, Y) with (1 + X + Y)(1 + 1/X + 1/Y) = n, for every n in the field"""
    q = F.q
    xs = np.arange(1, q)
    inv = F.inv(xs)
    h = np.zeros(q, dtype=np.int64)
    one = 1
    w_y = F.add(xs, one)                                # 1 + Y
    ws_y = F.add(inv, one)                              # 1 + 1/Y
    for X, Xi in zip(xs, inv):
        w = F.add(w_y, int(X))
        ws = F.add(ws_y, int(Xi))
        h += np.bincount(F.mul(w, ws), minlength=q)
    return h


def fcu(F, ts, h=None):
    """{t: N} for the given t (elements of the field): number of primitive steps (X, Y, Z) on the fcu equation"""
    q = F.q
    if h is None:
        h = fcu_h(F)
    n = np.arange(q)
    four_n = F.mul(n, F.num(4))
    n3 = F.sub(n, F.num(3))
    cube_roots = 1 if F.p == 3 else (2 if q % 3 == 1 else 0)     # (X, Y) with w = w* = 0
    out = {}
    for t in ts:
        b = F.sub(n3, int(t))
        disc = F.sub(F.mul(b, b), four_n)
        N = int(np.sum(h * (1 + F.chi[disc])))
        if int(t) != F.num(-3):
            N -= 2 * (q - 2)
        else:                                           # n = 0 and t = -3: the equation is w* Z^2 + w = 0
            only_one = 2 * (q - 2) - 2 * cube_roots     # exactly one of w, w* is 0: no Z
            N += -only_one - cube_roots + (q - 1) * cube_roots
        out[int(t)] = N
    return out


# ------------------------------------------------------------------------------------------------ checks
def tau_pcu(p):
    def f(X, Y, Z, t):
        inv = np.array([0] + [pow(a, -1, p) for a in range(1, p)], dtype=np.int64)
        return X + inv[X] + Y + inv[Y] + Z + inv[Z] - t
    return f


def tau_bcu_half(p):
    def f(X, Y, Z, t):
        inv = np.array([0] + [pow(a, -1, p) for a in range(1, p)], dtype=np.int64)
        return ((X + inv[X]) * (Y + inv[Y]) % p) * (Z + inv[Z]) - t
    return f


def tau_bcu(p):
    def f(X, Y, Z, t):
        inv = np.array([0] + [pow(a, -1, p) for a in range(1, p)], dtype=np.int64)
        m = X * Y % p * Z % p
        return X + inv[X] + Y + inv[Y] + Z + inv[Z] + m + inv[m] - t
    return f


def tau_fcu(p):
    def f(X, Y, Z, t):
        inv = np.array([0] + [pow(a, -1, p) for a in range(1, p)], dtype=np.int64)
        return (1 + X + Y + Z) % p * ((1 + inv[X] + inv[Y] + inv[Z]) % p) - 4 - t
    return f


def tau_fcu_half(p):
    def f(X, Y, Z, t):
        inv = np.array([0] + [pow(a, -1, p) for a in range(1, p)], dtype=np.int64)
        u1, u2, u3 = (X + inv[X]) % p, (Y + inv[Y]) % p, (Z + inv[Z]) % p
        return u1 * u2 + u2 * u3 + u1 * u3 - t
    return f


def plain(tau, p, t):
    g = tau(p)
    return count.torus_count(lambda X, Y, Z: g(X, Y, Z, t), p, 3)


def check():
    ok = total = 0
    for p in (5, 7, 11, 13):
        F = field(p, 1)
        a, b = pcu(F), bcu_half(F)
        c = fcu(F, range(p))
        for t in range(p):
            total += 2
            ok += int(a[t]) == plain(tau_pcu, p, t)
            ok += c[t] == plain(tau_fcu, p, t)
            if t:
                total += 1
                ok += int(b[t]) == plain(tau_bcu_half, p, t)
    print(f"fast counts against plain enumeration, p = 5, 7, 11, 13, every t: {ok} of {total} agree")
    # bcu: the equation in primitive steps against the half-step form. The two counts differ by a multiple of p
    # plus a constant (-6 - 12 chi(-1)), so both carry the same pair of numbers of size p.
    same = cases = 0
    for p in (7, 11, 13, 17):
        F = field(p, 1)
        b = bcu_half(F)
        s = int(F.chi[p - 1])
        for t in range(1, p):
            if (t - 8) % p == 0 or (t + 8) % p == 0:
                continue
            cases += 1
            same += (plain(tau_bcu, p, t) - int(b[t]) + 6 + 12 * s) % p == 0
    print(f"bcu, primitive steps against half steps, p = 7, 11, 13, 17: same numbers of size p in {same} of {cases} cases")
    return ok == total and same == cases


if __name__ == "__main__":
    check()
