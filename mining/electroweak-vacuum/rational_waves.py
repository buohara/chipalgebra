"""Rank part of the conjecture in 4D: exact waves with fraction step factors, against the order of the zero at s = 2.

Usage: python3 rational_waves.py        (needs feq.json; writes rational_waves.json)
Run time: about 10 seconds.

In the plane a zero at the centre goes with exact waves whose step factors are fractions (points of infinite order
on the curve). The literal carry-over to 4D is tested here: for each M, solutions of u1 + u2 + u3 + u4 = M with
every X_i a fraction are searched, X_1, X_2, X_3 = +-a/b with 1 <= b <= a <= 12, and X_4 from
X_4 + 1/X_4 = w = M - u1 - u2 - u3, which is a fraction exactly when w^2 - 4 is the square of a fraction.
Solutions with u_i + u_j = 0 for some pair are counted apart: they are plane solutions padded with a cancelling pair.
"""
import json
import os
from math import gcd, isqrt

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
H = 12

if __name__ == "__main__":
    us = sorted({(s * (a * a + b * b), a * b) for a in range(1, H + 1) for b in range(1, a + 1) if gcd(a, b) == 1 for s in (1, -1)})
    num = np.array([u[0] for u in us], dtype=np.int64)
    den = np.array([u[1] for u in us], dtype=np.int64)
    n = len(us)
    i, j, k = np.meshgrid(np.arange(n), np.arange(n), np.arange(n), indexing="ij")
    keep = (i <= j) & (j <= k)
    i, j, k = i[keep], j[keep], k[keep]
    d = den[i] * den[j] * den[k]
    s3 = num[i] * den[j] * den[k] + num[j] * den[i] * den[k] + num[k] * den[i] * den[j]        # u1 + u2 + u3 = s3 / d
    pair0 = (num[i] * den[j] + num[j] * den[i] == 0) | (num[i] * den[k] + num[k] * den[i] == 0) | (num[j] * den[k] + num[k] * den[j] == 0)
    rows = json.load(open(os.path.join(HERE, "feq.json")))
    rank = {r["M"]: r["rank"] for r in rows if r.get("established")}
    out = {}
    print(f"step factors +-a/b with 1 <= b <= a <= {H}: {n} values of u, {len(d)} triples")
    print("  M  order of zero  solutions  without a cancelling pair   one example (X1, X2, X3, X4)")
    for M in sorted(rank):
        c = M * d - s3                                   # w = c / d
        disc = c * c - 4 * d * d
        ok = disc >= 0
        r = np.zeros_like(disc)
        r[ok] = np.rint(np.sqrt(disc[ok].astype(np.float64))).astype(np.int64)      # exact square test round the float root
        sq = ok & ((r * r == disc) | ((r + 1) * (r + 1) == disc) | ((r - 1) * (r - 1) == disc))
        # leave out the fourth factor cancelling one of the first three (w = -u_i)
        own = sq & ~pair0 & (c * den[i] + num[i] * d != 0) & (c * den[j] + num[j] * d != 0) & (c * den[k] + num[k] * d != 0)
        ex = None
        if own.any():
            t = int(np.nonzero(own)[0][0])
            cc, dd = int(c[t]), int(d[t])
            root = isqrt(cc * cc - 4 * dd * dd)
            x4 = (cc + root, 2 * dd)
            g = gcd(x4[0], x4[1])
            xs = []
            for idx in (i[t], j[t], k[t]):
                nu, de = int(num[idx]), int(den[idx])    # u = nu/de = (a^2 + b^2)/(ab): X = a/b, recover from the list
                a, b = next((a, b) for a in range(1, H + 1) for b in range(1, a + 1) if gcd(a, b) == 1 and a * b == de and a * a + b * b == abs(nu))
                xs.append(f"{'-' if nu < 0 else ''}{a}/{b}")
            ex = xs + [f"{x4[0] // g}/{x4[1] // g}"]
        out[M] = {"rank": rank[M], "solutions": int(sq.sum()), "own": int(own.sum()), "example": ex}
        print(f"  {M:2d}  {rank[M]}              {int(sq.sum()):6d}     {int(own.sum()):6d}                      {ex}")
    by = {}
    for M, o in out.items():
        by.setdefault(o["rank"], []).append(o["own"] > 0)
    for k in sorted(by):
        print(f"order of zero {k}: M with a fraction wave (no cancelling pair): {sum(by[k])} of {len(by[k])}")
    json.dump(out, open(os.path.join(HERE, "rational_waves.json"), "w"), indent=1)
