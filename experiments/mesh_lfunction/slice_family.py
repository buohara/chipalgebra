"""How the rule of a slice changes with the photon wave (two_loop_slices.py, photon along one space direction).

The 3D part of the slice depends on the photon's step factor z only through  l = z + 2 + 1/z  (l = L^2):
    S_l :   x0 + l/x0 + u2 + u3 = 5,        u = x + 1/x.

A. One counting rule for the whole family. Over q = p^k elements,
       count = q^2 + (-3 + c1^k) q + 5 + (k-th powers of four numbers of size p),     c1 = chi(25 - 4 l),
   chi(a) = +1, -1 as a is or is not a square modulo p. The four numbers are computed from four counts with no
   assumption; the later counts are the test. It fails only at l = 1/4, 25/4, 81/4.
B. Two signs fix the shape of the four numbers: c1 and c2 = chi((4l - 1)(4l - 81)).
       c1 c2 = -1:       p, -p and one pair r, p^2/r
       c1 = c2 = +1:     the products of two pairs with sums a1, a2, both whole numbers
       c1 = c2 = -1:     the same with a1, a2 whole numbers times sqrt 2
   With the shape known, the counts over p and p^2 give the numbers (C uses this).
C. Photon waves where the rule is smaller at every prime: a1 = +-a2 (searched over simple fractions l).
D. Exact solutions with fraction step factors, checked in fractions:
   the plane part, X = (t, t, 2, 2) for any t; and the 3D part, through plane curves u2 + u3 = c whose L-function
   vanishes at s = 1 (c = 10, 18: families.py found their fraction waves).

Usage: python3 slice_family.py [largest prime for B and C, default 60]      (about a minute)
"""
import sys
from fractions import Fraction as F
from math import isqrt

import numpy as np

from two_loop_slices import field
from wzh_lfunction import primes


def chi(a, p):
    return 0 if a % p == 0 else (1 if pow(a % p, (p - 1) // 2, p) == 1 else -1)


def counts(p, K, ells):
    """number of (x0, x2, x3) over p^k elements with u2 + u3 = 5 + x0 + l/x0, for k = 1..K"""
    out = {l: [] for l in ells}
    for k in range(1, K + 1):
        q, seq = p ** k, field(p, k)
        n = q - 1
        inv = seq[(-np.arange(n)) % n]
        pw = p ** np.arange(k)
        g = np.bincount(((seq + inv) % p) @ pw, minlength=q).astype(np.float64).reshape((p,) * k)
        Fg = np.fft.fftn(g)
        A2 = np.rint(np.fft.ifftn(Fg * Fg).real).astype(np.int64).ravel()
        for l in ells:
            r = (seq + l * inv) % p
            r[:, 0] = (r[:, 0] + 5) % p
            out[l].append(int(A2[r @ pw].sum()))
    return out


def power_sums(p, l, B):
    c1 = chi(25 - 4 * l, p)
    return [B[k - 1] - p ** (2 * k) - (-3 + c1 ** k) * p ** k - 5 for k in range(1, len(B) + 1)]


def four_numbers(p, l, B):
    """(e1..e4, all of size p, later counts agree) from the counts alone"""
    P = power_sums(p, l, B)
    e = [F(1)]
    for k in range(1, 5):
        e.append(sum((-1) ** (i - 1) * e[k - i] * P[i - 1] for i in range(1, k + 1)) / k)
    if any(x.denominator != 1 for x in e):
        return None, False, False
    e = [int(x) for x in e[1:]]
    r = np.roots([1, -e[0], e[1], -e[2], e[3]])
    pred = list(P[:4])
    for k in range(5, len(B) + 1):
        pred.append(e[0] * pred[-1] - e[1] * pred[-2] + e[2] * pred[-3] - e[3] * pred[-4])
    return e, bool(np.allclose(abs(r), p, rtol=1e-5)), pred == P


def is_sq(n):
    return n >= 0 and isqrt(n) ** 2 == n


def shape(p, l, B):
    """from the counts over p and p^2: ('mixed', c) | ('whole', a1, a2) | ('root2', a1/sqrt2, a2/sqrt2) | None"""
    c1, c2 = chi(25 - 4 * l, p), chi((4 * l - 1) * (4 * l - 81), p)
    if c1 == 0 or c2 == 0 or l % p == 0:
        return "bad"
    P = power_sums(p, l, B)
    e1, twice_e2 = P[0], P[0] ** 2 - P[1]
    if c1 * c2 == -1:
        return ("mixed", e1) if twice_e2 == 0 else None
    if twice_e2 % (2 * p):
        return None
    sp, sm = twice_e2 // (2 * p) + 2 * p + 2 * e1, twice_e2 // (2 * p) + 2 * p - 2 * e1
    if c1 == -1:
        if sp % 2 or sm % 2:
            return None
        sp, sm = sp // 2, sm // 2
    if not (is_sq(sp) and is_sq(sm)) or (isqrt(sp) + isqrt(sm)) % 2:
        return None
    return ("whole" if c1 == 1 else "root2", (isqrt(sp) + isqrt(sm)) // 2, (isqrt(sp) - isqrt(sm)) // 2)


if __name__ == "__main__":
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    print("A. one rule for every photon wave: four numbers of size p from four counts, later counts agree")
    for p, K in ((7, 7), (11, 6), (13, 5), (17, 5), (19, 5), (23, 5)):
        res = counts(p, K, range(1, p))
        i4 = pow(4, -1, p)
        special = {i4 % p: "1/4", 25 * i4 % p: "25/4", 81 * i4 % p: "81/4"}
        good, bad, prod_rule = 0, [], True
        for l in range(1, p):
            e, size, later = four_numbers(p, l, res[l])
            if e and size and later:
                good += 1
                prod_rule &= e[3] == chi(25 - 4 * l, p) * chi((4 * l - 1) * (4 * l - 81), p) * p ** 4
            else:
                bad.append(special.get(l, f"l = {l}"))
        print(f"   p = {p}, counts to p^{K}: holds for {good} of {p - 1} waves; fails at l = {sorted(set(bad))};"
              f"  product of the four = c1 c2 p^4: {prod_rule}")

    print("B. the shape of the four numbers, from the two signs")
    tally, table = {}, {}
    for p in primes(7, top):
        res = counts(p, 2, range(1, p))
        for l in range(1, p):
            s = shape(p, l, res[l])
            if s != "bad":
                table[p, l] = s
                key = s[0] if s else "does not fit"
                tally[key] = tally.get(key, 0) + 1
    print(f"   primes 7 to {top - 1}, every wave: {tally}")
    z = 2                                                    # one wave in full: z = 2, l = 9/2
    row = []
    for p in primes(7, 44):
        s = table.get((p, 9 * pow(2, -1, p) % p))
        row.append(f"{p}: {s[0]} {s[1:]}" if s else f"{p}: -")
    print(f"   z = {z} (l = 9/2):  " + ";  ".join(row))

    print("C. waves where a1 = +-a2 at every prime tested (simple fractions l = n/d, |n| <= 40, d <= 8)")
    found = []
    for d in range(1, 9):
        for n in range(-40, 41):
            l0 = F(n, d)
            if l0.denominator != d or n == 0 or l0 in (F(1, 4), F(25, 4), F(81, 4)):
                continue
            seen, ok = 0, True
            for p in primes(7, top):
                if d % p == 0:
                    continue
                s = table.get((p, n * pow(d, -1, p) % p))
                if s and s[0] in ("whole", "root2"):
                    seen += 1
                    ok &= abs(s[1]) == abs(s[2])
                if not ok:
                    break
            if ok and seen >= 4:
                found.append((str(l0), seen))
    print(f"   {found}   (l, number of primes with two pairs)")

    print("D. exact solutions in fractions: electron X, electron X' = X/Z, photon Z")
    u = lambda x: x + 1 / x
    E = lambda X: u(X[0]) - u(X[1]) - u(X[2]) - u(X[3]) + 4 + 1          # electron, m^2 = 1
    Ph = lambda Z: u(Z[0]) - u(Z[1]) - u(Z[2]) - u(Z[3]) + 4              # photon
    div = lambda X, Z: tuple(a / b for a, b in zip(X, Z))
    cases = [("plane part, t = 3/7, z = 5", (F(3, 7), F(3, 7), F(2), F(2)), (F(5), F(5), F(1), F(1))),
             ("plane part, t = -11, z = 2/3", (F(-11), F(-11), F(1, 2), F(2)), (F(2, 3), F(2, 3), F(1), F(1))),
             ("3D part, z = 4, plane curve c = 10", (F(2), F(-2), F(-3, 4), F(12)), (F(4), F(4), F(1), F(1))),
             ("3D part, z = 4, plane curve c = 18", (F(10), F(-2, 5), F(-4, 5), F(20)), (F(4), F(4), F(1), F(1)))]
    for name, X, Z in cases:
        Xp = div(X, Z)
        print(f"   {name}: X = {tuple(str(a) for a in X)}, X' = {tuple(str(a) for a in Xp)}:"
              f" all three equations hold: {E(X) == 0 and E(Xp) == 0 and Ph(Z) == 0}")
