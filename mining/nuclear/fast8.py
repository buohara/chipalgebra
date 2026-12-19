"""A faster route to the first count of the 8D piece at E = 16 for large p (no Field tables).  Used by lfun8.

X^(-1) = X^(p-2) by squaring on whole arrays; S_2 and S_4 by one transform in long double with a rounding check;
the two 8-fold and 6-fold sums by exact dot products on 16-bit halves. Checked against pair_free.t_at below.
"""
import sys

import numpy as np
import scipy.fft

LD = np.longdouble


def exact_dot(a, b):
    ah, al, bh, bl = a >> 16, a & 0xFFFF, b >> 16, b & 0xFFFF
    return (int(np.dot(ah, bh)) << 32) + ((int(np.dot(ah, bl)) + int(np.dot(al, bh))) << 16) + int(np.dot(al, bl))


def trace8(p, E=16):
    x = np.arange(1, p, dtype=np.int64)
    inv, base, e = np.ones(p - 1, dtype=np.int64), x.copy(), p - 2
    while e:
        if e & 1:
            inv = inv * base % p
        base = base * base % p
        e >>= 1
    s = (np.bincount((x + inv) % p, minlength=p) - 1).astype(LD)
    hat = scipy.fft.fft(s)
    out = []
    for n in (2, 4):
        v = scipy.fft.ifft(hat ** n).real
        near = np.rint(v)
        if float(np.max(np.abs(v - near))) > 0.05:
            raise ValueError("transform lost precision")
        out.append(near.astype(np.int64))
    S2a, S4a = out
    e_ = E % p
    idx = (e_ - np.arange(p)) % p
    S2, S4 = int(S2a[e_]), int(S4a[e_])
    S6, S8 = exact_dot(S4a, S2a[idx]), exact_dot(S4a, S4a[idx])
    q = p
    t2 = -S2 - 1
    t4 = -S4 - 3 * q * t2 - 3 - 2 * q
    t6 = -S6 - 5 * q * t4 - 5 - 9 * q * q * t2 - 9 * q - 5 * q * q
    t8 = -S8 - 7 * q * t6 - 7 - 20 * q * q * t4 - 20 * q - 28 * q ** 3 * t2 - 28 * q * q - 14 * q ** 3
    return p, t8 - p ** 3


if __name__ == "__main__":
    import time
    sys.path.insert(0, __file__.rsplit("/mining/", 1)[0])
    from route import count
    from pair_free import t_at
    for p in (11, 101, 1009, 10007):
        assert trace8(p)[1] == t_at(count.Field(p, 1), 16)["t8"] - p ** 3, p
    print("fast route equals pair_free.t_at at 4 of 4 primes")
    for p in (50021, 100003, 199999):
        t = time.time()
        trace8(p)
        print(p, round(time.time() - t, 3), "s")
