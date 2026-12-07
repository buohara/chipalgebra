"""Counts modulo p for Hestenes' equation in the centre-label form  k psi = m psi T  (trivector_mass.py).

Patterns: half-step factors y_i in 1..p-1. Constraint: sum_i sig_i w_i^2 = -m^2 with w_i = y_i - 1/y_i.
1. field count (8 x 8 array, even cells -> odd cells) against the count from the constraint
2. the count against the plain equation in whole-step factors x_i = y_i^2
3. pieces: the number of y with y - 1/y = w is 1 + chi(w^2 + 4), so
   N = sum over w on the quadric of prod_i (1 + chi(w_i^2 + 4)); piece S = sum of prod_{i in S} chi(w_i^2 + 4).
"""
import itertools

import numpy as np

from meshga import Constraint, Mesh, all_patterns, count_fast, primes, rank_mod
from trivector_mass import EVEN, ODD, T, me

L = [me.left({1 << i: 1})[np.ix_(ODD, EVEN)] for i in range(4)]
RT = me.right(T)[np.ix_(ODD, EVEN)]
SIG = me.sig


def field_count(m, p):
    Y, Yi = all_patterns(4, p)
    K = np.zeros((len(Y), 8, 8), dtype=np.int64) - m * RT[None]
    for i in range(4):
        K += ((Y[:, i] - Yi[:, i]) % p)[:, None, None] * L[i][None]
    null = 8 - rank_mod(K % p, p)
    return int((null > 0).sum()), int(null.sum())


def wdist(p):
    d = np.zeros(p, dtype=np.int64)
    for y in range(1, p):
        d[(y - pow(y, -1, p)) % p] += 1
    return d


def constraint_count(m, p, weights=None):
    """sum over (w0..w3) with sum sig w^2 = -m^2 of prod weights[i][w_i]"""
    w = np.arange(p)
    wt = weights if weights is not None else [wdist(p)] * 4
    def sqdist(i):                                    # distribution of sig_i w_i^2
        d = np.zeros(p, dtype=np.int64)
        np.add.at(d, (SIG[i] * w * w) % p, wt[i])
        return d
    def conv(a, b):
        out = np.zeros(p, dtype=np.int64)
        for s in range(p):
            if a[s]:
                out[(s + w) % p] += a[s] * b
        return out
    tot = conv(conv(sqdist(0), sqdist(1)), conv(sqdist(2), sqdist(3)))
    return int(tot[(-m * m) % p])


if __name__ == "__main__":
    m = 1
    print("1. field count (patterns, fields) against the constraint, m = 1")
    for p in (5, 7, 11):
        print(f"   p = {p}: field {field_count(m, p)}, constraint {constraint_count(m, p)}")
    print("2. constraint in y against the plain equation in x (same signature, mass term -m^2)")
    plain = Constraint(me, 0)
    for p in primes(5, 30):
        d = np.zeros(p, dtype=np.int64)               # plain equation: sum sig (u - 2) = -m^2, u = x + 1/x
        for x in range(1, p):
            d[(x + pow(x, -1, p) - 2) % p] += 1
        ident = [np.eye(1)] * 0
        w = np.arange(p)
        def conv(a, b, s):
            out = np.zeros(p, dtype=np.int64)
            for t in range(p):
                if a[t]:
                    out[(t + s * w) % p] += a[t] * b
            return out
        z = np.zeros(p, dtype=np.int64); z[0] = 1
        tot = z
        for i in range(4):
            tot = conv(tot, d, SIG[i])
        print(f"   p = {p}: in y {constraint_count(m, p)}, in x {int(tot[(-m * m) % p])}")
    print("3. pieces by number of directions carrying chi(w^2 + 4)   (p, |S| = 0, 1, 2, 3, 4)")
    for p in primes(5, 60):
        w = np.arange(p)
        chi = np.array([0 if (a * a + 4) % p == 0 else (1 if pow(int(a * a + 4) % p, (p - 1) // 2, p) == 1 else -1) for a in w])
        one = np.ones(p, dtype=np.int64)
        by = [0] * 5
        for S in itertools.product((0, 1), repeat=4):
            by[sum(S)] += constraint_count(m, p, [chi if s else one for s in S])
        assert sum(by) == constraint_count(m, p)
        print(f"   {p}: {by}")
