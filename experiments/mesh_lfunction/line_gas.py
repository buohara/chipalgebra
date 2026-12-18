"""The line read as a gas: its L-function as a partition function, s as inverse temperature.

The wire's equation  V(k+1) = 3 V(k) - V(k-1)  (step factor x with x + 1/x = 3) keeps  Q = a^2 - 3ab + b^2
for neighbouring values a, b. A whole-number solution with Q > 0 crosses zero once; written by the two values
either side of the crossing, -c and b (c >= 0, b >= 1), it has  Q = c^2 + 3cb + b^2,  and each such solution
appears once (shifts and the overall sign are not counted again).

    state               one such solution
    energy              log Q
    particles at p      from the solutions of x + 1/x = 3 modulo p:
                        two solutions: two kinds of energy log p;  none: one kind of energy 2 log p;  one: one kind
    partition function  sum over states of 1/Q^s  =  zeta(s) L(s),      s = inverse temperature

A. Solutions modulo p, and the number of states at Q = p and Q = p^2, counted directly.
B. The number of states at each Q, counted directly, against the gas built from A (every Q up to 4000).
C. States with energy up to E number  (mass / sqrt 5) e^E,  mass = log x = 0.9624:  the sum is finite only for s > 1.
D. The sum over states of 1/Q^s against zeta(s) L(s) at s = 2, 3.

Usage: python3 line_gas.py      (a few seconds)
"""
from math import isqrt, log, sqrt

import numpy as np
from scipy.special import zeta


def states(N):
    """n[Q] = number of pairs c >= 0, b >= 1 with c^2 + 3cb + b^2 = Q, for Q <= N"""
    n = np.zeros(N + 1, dtype=np.int64)
    for c in range(isqrt(N) + 1):
        b = np.arange(1, isqrt(N) + 1)
        q = c * c + 3 * c * b + b * b
        np.add.at(n, q[q <= N], 1)
    return n


def sign(p):
    """+1, -1, 0: two, no, one solution of x + 1/x = 3 modulo p"""
    return len([x for x in range(1, p) if (x * x - 3 * x + 1) % p == 0]) - 1


def gas(N):
    """number of ways to make energy log Q from the particles: sum over divisors d of Q of sign(d)"""
    chi = [0, 1, -1, -1, 1]                       # sign(p) depends on p modulo 5 only (checked in A)
    g = np.zeros(N + 1, dtype=np.int64)
    for d in range(1, N + 1):
        g[d::d] += chi[d % 5]
    return g


if __name__ == "__main__":
    N = 4000
    n = states(N)
    print("A.  p   solutions of x + 1/x = 3 mod p   states with Q = p   states with Q = p^2")
    ok = True
    for p in (2, 3, 5, 7, 11, 13, 19, 29, 31, 41, 59, 61):
        sols = [x for x in range(1, p) if (x * x - 3 * x + 1) % p == 0]
        ok &= sign(p) == [0, 1, -1, -1, 1][p % 5]
        print(f"   {p:3d}   {str(sols):12s}   {n[p]}   {n[p * p]}")
    print(f"    the number of solutions depends on p modulo 5 only: {ok}")

    print(f"B.  states counted directly = states of the gas, every Q up to {N}: {bool((n == gas(N)).all())}")

    x = (3 + sqrt(5)) / 2
    print(f"C.  mass = log {x:.4f} = {log(x):.4f};  mass / sqrt 5 = {log(x) / sqrt(5):.4f}")
    for top in (100, 1000, 4000):
        print(f"    states with Q up to {top}: {int(n[:top + 1].sum())}   against {top * log(x) / sqrt(5):.1f}")

    big = 2_000_000
    nb = states(big)
    Q = np.arange(1, big + 1)
    print("D.  s   sum over states of 1/Q^s   zeta(s) L(s)")
    for s in (2, 3):
        L = 5.0 ** -s * (zeta(s, 0.2) - zeta(s, 0.4) - zeta(s, 0.6) + zeta(s, 0.8))
        print(f"    {s}   {float((nb[1:] / Q.astype(float) ** s).sum()):.6f}   {zeta(s, 1) * L:.6f}")
