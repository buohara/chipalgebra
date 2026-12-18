"""Stage 4, Frobenius: solutions counted modulo primes, and what the counts say.

For a curve F(t; X, Y) = 0 and a prime p, N_p is the number of pairs X, Y (neither zero) modulo p that solve it.
The whole curve has a few more points, at infinity. For a curve of genus one

    N_p + (points at infinity) = p + 1 - a_p,       characteristic equation at p:  x^2 - a_p x + p = 0.

check_counts compares the direct count with a_p from the curve's standard form: the difference
N_p + a_p - p - 1 must be the same at every good prime (it is minus the number of points at infinity).
statistics gives the spread of a_p over many primes, which tells the group: for a curve without extra
symmetry a_p = 0 is rare; with complex multiplication half of the a_p vanish.
"""
from fractions import Fraction

import cypari
import numpy as np
import sympy as sp

pari = cypari.pari
PRIMES = [p for p in range(5, 100) if all(p % q for q in range(2, int(p ** 0.5) + 1))]


def count_torus(F, t, p):
    """number of (X, Y), both nonzero modulo p, with F(t; X, Y) = 0; t a Fraction with denominator prime to p"""
    t = Fraction(t)
    x = np.arange(1, p, dtype=np.int64)
    inv = np.array([pow(int(v), -1, p) for v in x], dtype=np.int64)

    def power(e):
        base, out = (x if e >= 0 else inv), np.ones(p - 1, dtype=np.int64)
        for _ in range(abs(e)):
            out = out * base % p
        return out

    total = np.zeros((p - 1, p - 1), dtype=np.int64)
    for (i, j), c in F.items():
        v = Fraction(str(c.eval(t.numerator) if t.denominator == 1 else c.eval(sp.Rational(t.numerator, t.denominator))))
        if v.denominator % p == 0:
            return None
        total = (total + (v.numerator * pow(v.denominator, -1, p) % p) * np.outer(power(i), power(j))) % p
    return int((total == 0).sum())


def points_at_infinity(F, t, p):
    """points of the whole curve outside the torus, modulo p: roots of the polynomial on each edge of the picture.
    None when the curve is degenerate at infinity modulo p."""
    from .equation import hull
    t = Fraction(t)
    val = {}
    for k, c in F.items():
        v = Fraction(str(c.eval(sp.Rational(t.numerator, t.denominator))))
        if v.denominator % p == 0:
            return None
        val[k] = v.numerator * pow(v.denominator, -1, p) % p
    h = hull(list(F))
    total = 0
    for k in range(len(h)):
        v0, v1 = h[k], h[(k + 1) % len(h)]
        g = np.gcd(abs(v1[0] - v0[0]), abs(v1[1] - v0[1]))
        d = ((v1[0] - v0[0]) // g, (v1[1] - v0[1]) // g)
        co = [val.get((v0[0] + m * d[0], v0[1] + m * d[1]), 0) for m in range(g + 1)]
        if co[0] == 0 or co[-1] == 0:
            return None
        z = np.arange(1, p, dtype=np.int64)
        e, de = np.zeros_like(z), np.zeros_like(z)
        for m in range(g, -1, -1):
            de = (de * z + e) % p
            e = (e * z + co[m]) % p
        roots = z[e == 0]
        if np.any(de[e == 0] == 0):
            return None                                       # a repeated root: degenerate at this prime
        total += len(roots)
    return total


def check_counts(F, t, a_p):
    """the direct count against a_p:  N_p + (points at infinity) = p + 1 - a_p  at every prime where it applies.
    When an edge of the picture has a repeated root at every prime, the points at infinity are not counted
    independently; then the number implied by a_p is recorded, with the largest number the picture allows."""
    from .equation import hull
    ok, seen, used, implied = True, set(), 0, set()
    for p, a in a_p.items():
        p = int(p)
        n = count_torus(F, t, p)
        if n is None:
            continue
        implied.add(p + 1 - a - n)
        inf = points_at_infinity(F, t, p)
        if inf is None:
            continue
        used += 1
        seen.add(inf)
        ok &= n + inf == p + 1 - a
    if used:
        return {"points at infinity": sorted(seen), "counts match": bool(ok), "primes counted": used}
    h = hull(list(F))
    bound = sum(int(np.gcd(abs(h[k][0] - h[(k + 1) % len(h)][0]), abs(h[k][1] - h[(k + 1) % len(h)][1]))) for k in range(len(h)))
    return {"points at infinity": None, "counts match": None, "primes counted": 0,
            "points at infinity implied by a_p": sorted(implied), "largest number the picture allows": bound,
            "implied numbers within the bound": bool(implied) and min(implied) >= 0 and max(implied) <= bound}


def statistics(E, N, bound=3000):
    ps = [p for p in range(5, bound) if N % p and all(p % q for q in range(2, int(p ** 0.5) + 1))]
    ap = np.array([int(pari.ellap(E, p)) for p in ps], float)
    zero = float(np.mean(ap == 0))
    return {"share of primes with a_p = 0": round(zero, 4),
            "mean of a_p^2 / p": round(float(np.mean(ap ** 2 / np.array(ps))), 4),
            "group": "N(U(1)), complex multiplication" if zero > 0.3 else "SU(2)"}
