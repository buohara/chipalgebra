"""Pieces of the counts for the centre-label Hestenes equation, and the rules they follow (4D, + - - -).

N^y = number of half-step patterns y with sum_i sig_i (y_i - 1/y_i)^2 = -m^2.  With x_i = y_i^2 (the whole step),
the number of y over each x is 1 + chi(x), chi = the square/non-square sign modulo p. So
    N^y = sum over subsets S of directions of  R_S,    R_S = sum over solutions x of prod_{i in S} chi(x_i).
R_() is the count of the plain equation in x. Direction 0 is time (t), 1-3 space (s).

Rules checked here (e = chi(-1), m = 1, primes 7..97 except those dividing 3, 5, 13):
    a space direction in place of the time direction multiplies a piece by e:  R_s = e R_t, R_ss = e R_ts, R_sss = e R_tss
    R_tsss = -16 e p
    R_tss  = e p [A3(4 - m^2) + 3 A3(-m^2) + 3 A3(-m^2 - 4) + A3(-m^2 - 8)],   A3(K) = sum_a chi(a (a + 4)(a + K))
    R_ts   = p [2 A4(m^2) + A4(m^2 + 4) + A4(m^2 - 4)] - 4,                    A4(K) = sum_a chi(a (a + 4)(K - a)(K + 4 - a))
A3 and A4 are counts on elliptic curves. No rule found for R_() and R_t.
"""
import numpy as np

from meshga import primes

SIG = [1, -1, -1, -1]


def chi(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def dists(p):
    """for every a: number of x with x + 1/x - 2 = a, and the same weighted by chi(x)"""
    plain, tw = np.zeros(p, dtype=np.int64), np.zeros(p, dtype=np.int64)
    for x in range(1, p):
        a = (x + pow(x, -1, p) - 2) % p
        plain[a] += 1
        tw[a] += chi(x, p)
    return plain, tw


def R(S, m, p, d):
    w = np.arange(p)
    tot = np.zeros(p, dtype=np.int64)
    tot[0] = 1
    for i in range(4):
        b, new = d[1] if i in S else d[0], np.zeros(p, dtype=np.int64)
        for t in range(p):
            if tot[t]:
                new[(t + SIG[i] * w) % p] += tot[t] * b
        tot = new
    return int(tot[(-m * m) % p])


def A3(K, p):
    return sum(chi(a * (a + 4) * (a + K), p) for a in range(p))


def A4(K, p):
    return sum(chi(a * (a + 4) * (K - a) * (K + 4 - a), p) for a in range(p))


if __name__ == "__main__":
    m = 1
    print("  p     N^y    R_()    R_t   R_ts  R_tss  R_tsss   rules hold")
    for p in primes(7, 100):
        if p in (13,):
            continue
        d, e = dists(p), chi(-1, p)
        r = {k: R(S, m, p, d) for k, S in (("", ()), ("t", (0,)), ("s", (1,)), ("ts", (0, 1)), ("ss", (1, 2)),
                                           ("tss", (0, 1, 2)), ("sss", (1, 2, 3)), ("tsss", (0, 1, 2, 3)))}
        Ny = r[""] + r["t"] + 3 * r["s"] + 3 * r["ts"] + 3 * r["ss"] + 3 * r["tss"] + r["sss"] + r["tsss"]
        ok = (r["s"] == e * r["t"] and r["ss"] == e * r["ts"] and r["sss"] == e * r["tss"]
              and r["tsss"] == -16 * e * p
              and r["tss"] == e * p * (A3(4 - m * m, p) + 3 * A3(-m * m, p) + 3 * A3(-m * m - 4, p) + A3(-m * m - 8, p))
              and r["ts"] == p * (2 * A4(m * m, p) + A4(m * m + 4, p) + A4(m * m - 4, p)) - 4)
        print(f"{p:3d} {Ny:8d} {r['']:7d} {r['t']:6d} {r['ts']:6d} {r['tss']:6d} {r['tsss']:6d}   {ok}")
