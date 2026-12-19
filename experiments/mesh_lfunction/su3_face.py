"""The gluon field with its group switched on: one face, and the states on a loop.

    python3 su3_face.py          every check (about one minute)

A step of the free field is a point X of a circle and enters the equation through u = X + 1/X. With a group
switched on, a step is an element U of the group and enters through its trace. For SU(2), u = tr U. For SU(3),
u = tr U + tr U^-1, and with eigenvalues X, Y, 1/(XY) this is the equation of the triangular net:

    X + Y + 1/(XY) + 1/X + 1/Y + XY = M.

Part 1 counts the elements of SL(2, Z/p) and SL(3, Z/p) with a given u and compares with

    SL(2):  p^2 - p + p c(u)                                  c(u) = solutions of X + 1/X = u
    SL(3):  p^7 - 2p^5 - 3p^4 + 4p^3 + p^3 T(M)               T(M) = solutions of the triangular net at M
            and p^6 + p^5 - 2p^4 more at M = -2

Where the formula comes from: every element with the characteristic equation t^3 - a t^2 + b t - 1 = 0 is counted,
and the number of them is p^6 + (p^5 + p^4)(r - 1) + p^3 chi, with r the number of roots in Z/p and chi the
character of the discriminant. Summed over the line a + b = M this gives the formula. Limit checked: the sum over
M is the order of the group.

Part 2 compares the numbers of the triangular net with the curves already in the knowledge base.

Part 3 attaches by states. The states of the gluon field of SU(3) on a loop are the pairs (x, y), x, y >= 1, the
energy of a state is (x^2 + xy + y^2)/3 - 1 and it has d = xy(x + y)/2 components. N = x^2 + xy + y^2 is the norm
form of the lattice of the triangular net. Two sums over the states are compared with L-functions of the field
Q(sqrt(-3)), term by term:

    sum of N^-s          =  zeta(s) L(chi_-3, s) - zeta(2s)
    sum of d^2 N^-s      =  ( zeta(s-3) L(chi_-3, s-3) - L(f, s) ) / 54,     f the form of weight 7 and level 3
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))


def kernels():
    from numba import njit, prange

    @njit(parallel=True, cache=True)
    def sl3(p):
        """number of 3 x 3 arrays over Z/p with determinant 1, by a + b, a = trace, b = trace of the inverse"""
        out = np.zeros((p, p), dtype=np.int64)
        for a11 in prange(p):
            for a12 in range(p):
                for a13 in range(p):
                    for a21 in range(p):
                        for a22 in range(p):
                            for a23 in range(p):
                                m1 = a22 * a13 - a12 * a23        # used below through cofactors of row 3
                                m2 = a11 * a23 - a21 * a13
                                m3 = a11 * a22 - a12 * a21
                                for a31 in range(p):
                                    for a32 in range(p):
                                        for a33 in range(p):
                                            det = (a31 * (a12 * a23 - a22 * a13)
                                                   - a32 * (a11 * a23 - a21 * a13) + a33 * m3) % p
                                            if det != 1:
                                                continue
                                            a = (a11 + a22 + a33) % p
                                            b = (m3 + a11 * a33 - a13 * a31 + a22 * a33 - a23 * a32) % p
                                            out[a11, (a + b) % p] += 1
        return out

    return sl3


def torus(p):
    """T(M): solutions of the triangular net with X, Y not 0"""
    inv = [0] + [pow(x, p - 2, p) for x in range(1, p)]
    T = [0] * p
    for X in range(1, p):
        for Y in range(1, p):
            Z = inv[X * Y % p]
            T[(X + Y + Z + inv[X] + inv[Y] + X * Y) % p] += 1
    return T


def part1():
    print("1. Elements of the group with a given trace")
    ok = tried = 0
    for p in (3, 5, 7, 11, 13):
        c = [0] * p
        for X in range(1, p):
            c[(X + pow(X, p - 2, p)) % p] += 1
        n = [0] * p
        for a in range(p):
            for b in range(p):
                for cc in range(p):
                    for d in range(p):
                        if (a * d - b * cc) % p == 1:
                            n[(a + d) % p] += 1
        for u in range(p):
            tried += 1
            ok += n[u] == p * p - p + p * c[u]
    print(f"   SL(2, Z/p), p = 3 to 13: count = p^2 - p + p c(u) in {ok} of {tried} cases")
    sl3 = kernels()
    ok = tried = 0
    for p in (3, 5, 7, 11):
        N = sl3(p).sum(axis=0)
        T = torus(p)
        assert int(N.sum()) == p ** 3 * (p * p - 1) * (p ** 3 - 1)
        for M in range(p):
            want = p ** 7 - 2 * p ** 5 - 3 * p ** 4 + 4 * p ** 3 + p ** 3 * T[M]
            if (M + 2) % p == 0:
                want += p ** 6 + p ** 5 - 2 * p ** 4
            tried += 1
            ok += int(N[M]) == want
        if p == 7:
            print(f"   example p = 7: T(M) = {T}, elements of SL(3, Z/7) by M = {[int(x) for x in N]}")
    print(f"   SL(3, Z/p), p = 3, 5, 7, 11: count = p^7 - 2p^5 - 3p^4 + 4p^3 + p^3 T(M) in {ok} of {tried} cases")


def part2():
    from cypari import pari
    print("2. The numbers of the triangular net against the curves of the knowledge base")
    fam = json.load(open(os.path.join(HERE, "..", "..", "kb", "families", "triangular.json")))
    fib = sorted(fam["fibres"], key=lambda f: abs(int(f["t"])) if str(f["t"]).lstrip("-").isdigit() else 10 ** 9)
    primes = [p for p in range(5, 100) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
    tor = {p: torus(p) for p in primes}
    shown = 0
    for f in fib:
        if not str(f["t"]).lstrip("-").isdigit() or shown == 8:
            continue
        M, E = int(f["t"]), pari.ellinit(f["curve"])
        good = [p for p in primes if f["conductor"] % p]
        hit = sum(int(pari.ellap(E, p)) == p - 5 - tor[p][M % p] for p in good)
        print(f"   M = {M}: curve {f['label']}, T(M) = p - 5 - a_p at {hit} of {len(good)} primes below 100")
        shown += 1


def part3():
    from route import identify
    print("3. The states of the gluon field of SU(3) on a loop")
    low = sorted((x * x + x * y + y * y, x, y) for x in range(1, 6) for y in range(1, 6))[:6]
    for N, x, y in low:
        a, b = x - 1, y - 1
        casimir = (a * a + a * b + b * b) / 3 + a + b
        assert abs(casimir - (N / 3 - 1)) < 1e-12
        print(f"   state ({x}, {y}): N = {N}, energy N/3 - 1 = {N - 3}/3, components {x * y * (x + y) // 2}")
    top = 3000
    r = [0] * (top + 1)                                   # number of ideals of norm n: sum of chi_-3 over divisors
    chi = (0, 1, -1)
    for d in range(1, top + 1):
        for n in range(d, top + 1, d):
            r[n] += chi[d % 3]
    plain = [0] * (top + 1)
    weighted = [0] * (top + 1)
    for x in range(1, 60):
        for y in range(1, 60):
            N = x * x + x * y + y * y
            if N <= top:
                plain[N] += 1
                weighted[N] += (x * y * (x + y)) ** 2
    sq = {k * k for k in range(1, 60)}
    ok = sum(plain[n] == r[n] - (n in sq) for n in range(1, top + 1))
    print(f"   states with N = n: r(n) - [n is a square] at {ok} of {top} values of n,")
    print("   so the sum of N^-s over the states is zeta(s) L(chi_-3, s) - zeta(2s)")
    blind = [0] * (top + 1)                               # states on which the centre acts trivially: x = y mod 3
    for x in range(1, 60):
        for y in range(1, 60):
            N = x * x + x * y + y * y
            assert (N % 3 == 0) == ((x - y) % 3 == 0)
            if N <= top and (x - y) % 3 == 0:
                blind[N] += 1
    ok = sum(blind[n] == ((r[n // 3] - (n % 9 == 0 and n // 9 in sq)) if n % 3 == 0 else 0) for n in range(1, top + 1))
    print(f"   3 divides N exactly on the states where the centre acts trivially; their number with N = n is")
    print(f"   r(n/3) - [n/9 is a square] at {ok} of {top} values of n: the sum is 3^-s zeta L - 9^-s zeta(2s)")
    rows = identify._query("SELECT label, dim, traces[1:100] FROM mf_newforms WHERE weight = 7 AND level = 3", ())
    if not rows:
        print("   the form of weight 7 and level 3 was not fetched")
        return
    for label, dim, traces in rows:
        a = [0] + [int(t) for t in traces]
        ok = sum(27 * weighted[n] == 2 * (n ** 3 * r[n] - a[n]) for n in range(1, 101))
        print(f"   form {label} (dimension {dim}): a_2..a_7 = {a[2:8]}; "
              f"sum of (xy(x+y))^2 over states with N = n equals (2/27)(n^3 r(n) - a_n) at {ok} of 100 values of n")


if __name__ == "__main__":
    part1()
    part2()
    part3()
