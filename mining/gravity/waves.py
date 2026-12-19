"""Exact waves with step factors in Q(sqrt d): the rank part of the conjecture for a pair of conjugate shells.

A wave on (curved mesh) x (square net) in the shell mu has step factors (X, Y) with X + 1/X + Y + 1/Y = t,
t = c + mu. This script searches X = n / m with n, m = a + b sqrt(d), |a|, |b| <= B, for which Y also lies in
Q(sqrt d): the number (t - X - 1/X)^2 - 4 must be a square there. Candidates are sieved modulo eight primes and
then tested exactly. The strips of pieces.py say which c have a zero at the centre.

Each wave is then carried to the model y^2 = x^3 + (t^2 - 8) x^2 + 16 x by
    x = -4 / (X Y),    y = 4 (Y - X)(1 + X Y) / (X^2 Y^2)      (checked symbolically)
and PARI says whether the point comes back to the start after finitely many additions (a torsion wave) or never.

Run time: 20 s.   python3 waves.py
"""
import json, os, sys
from fractions import Fraction
from math import isqrt
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
import cypari                        # noqa: E402
pari = cypari.pari
pari.allocatemem(10 ** 9)
pari("ord(d, t, x, y) = { my(K = nfinit(w^2 - d), E = ellinit([0, t^2 - 8, 0, 16, 0], K), P = [x, y]); if (!ellisoncurve(E, P), -1, ellorder(E, P)); }")

B = 8


def fsqrt(x):
    x = Fraction(x)
    return Fraction(isqrt(x.numerator), isqrt(x.denominator))


def sqrtK(r, s, d):
    """a square root of r + s sqrt(d) in the field, as a pair of fractions, or None"""
    n2 = r * r - d * s * s
    if n2 < 0 or not is_sq_frac(n2):
        return None
    n = fsqrt(n2)
    for e in (1, -1):
        a, b = (r + e * n) / 2, (r - e * n) / (2 * d)
        if is_sq_frac(a) and is_sq_frac(b):
            x, y = fsqrt(a), fsqrt(b)
            if 2 * x * y != s:
                y = -y
            if 2 * x * y == s:
                return x, y
    return None


def inv(x, d):
    den = x[0] * x[0] - d * x[1] * x[1]
    return (x[0] / den, -x[1] / den)


def weier(Xv, t, d):
    """the wave with this X as a point (x, y) of y^2 = x^3 + (t^2 - 8) x^2 + 16 x, as PARI text; also Y"""
    X = (Fraction(Xv[0]), Fraction(Xv[1]))
    Xi = inv(X, d)
    h = (t[0] - X[0] - Xi[0], t[1] - X[1] - Xi[1])                 # Y + 1/Y
    D = mulK(h, h, d)
    r = sqrtK(D[0] - 4, D[1], d)
    Y = ((h[0] + r[0]) / 2, (h[1] + r[1]) / 2)
    el = lambda v: f"Mod(({v[0]}) + ({v[1]})*w, w^2 - {d})"
    XY = mulK(X, Y, d)
    xw = tuple(-4 * v for v in inv(XY, d))
    X2Y2 = inv(mulK(XY, XY, d), d)
    yw = mulK(mulK((4 * (Y[0] - X[0]), 4 * (Y[1] - X[1])), (1 + XY[0], XY[1]), d), X2Y2, d)
    return el(t), el(xw), el(yw), Y


def order(Xv, t, d):
    """order of the wave with this X on the curve at t (0 = never returns), by PARI"""
    ts, xs, ys, _ = weier(Xv, t, d)
    return int(pari(f"ord({d}, {ts}, {xs}, {ys})"))


def is_sq_frac(x):
    x = Fraction(x)
    if x < 0:
        return False
    a, b = x.numerator, x.denominator
    return isqrt(a) ** 2 == a and isqrt(b) ** 2 == b


def is_square(r, s, d):
    """is r + s sqrt(d) a square in Q(sqrt d)? (r, s whole numbers)"""
    n2 = r * r - d * s * s
    if n2 < 0 or isqrt(n2) ** 2 != n2:
        return False
    n = isqrt(n2)
    return any(is_sq_frac(Fraction(r + e * n, 2)) and is_sq_frac(Fraction(r - e * n, 2 * d)) for e in (1, -1))


def mulK(x, y, d):
    return (x[0] * y[0] + d * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def search(t0, t1, k, d):
    """X = n / m with Y in the field, for t = (t0 + t1 sqrt d) / k: list of (n, m) as pairs of whole numbers"""
    rng = np.arange(-B, B + 1)
    a, b, e, f = (g.ravel() for g in np.meshgrid(rng, rng, rng, rng, indexing="ij"))
    keep = ((a != 0) | (b != 0)) & ((e != 0) | (f != 0))
    primes = [p for p in range(7, 400) if all(p % q for q in range(2, int(p ** 0.5) + 1)) and d % p and pow(d, (p - 1) // 2, p) == 1][:8]
    for p in primes:
        w = next(x for x in range(1, p) if x * x % p == d % p)
        qr = np.zeros(p, dtype=bool)
        qr[(np.arange(p) ** 2) % p] = True
        for ww in (w, p - w):
            n = (a + b * ww) % p
            m = (e + f * ww) % p
            T = (t0 + t1 * ww) % p
            nm = n * m % p
            A = ((T * nm - k * n * n - k * m * m) ** 2 - 4 * k * k * nm * nm) % p
            keep &= qr[A]
    out = []
    for i in np.nonzero(keep)[0]:
        n, m = (int(a[i]), int(b[i])), (int(e[i]), int(f[i]))
        nm = mulK(n, m, d)
        base = mulK((t0, t1), nm, d)
        n2, m2 = mulK(n, n, d), mulK(m, m, d)
        L = (base[0] - k * n2[0] - k * m2[0], base[1] - k * n2[1] - k * m2[1])
        sq = mulK(L, L, d)
        nm2 = mulK(nm, nm, d)
        A = (sq[0] - 4 * k * k * nm2[0], sq[1] - 4 * k * k * nm2[1])
        if is_square(A[0], A[1], d):
            out.append((n, m))
    return out


def value(n, m, d):
    """n / m as r + s sqrt d"""
    den = m[0] * m[0] - d * m[1] * m[1]
    num = mulK(n, (m[0], -m[1]), d)
    return Fraction(num[0], den), Fraction(num[1], den)


if __name__ == "__main__":
    P = json.load(open(os.path.join(HERE, "pieces.json")))
    fams = {"dodecahedron vertices, shells T1 and T2": (lambda c: (c + 3, -1, 1), 5),
            "Klein vertices, shells 8 and 8": (lambda c: (c + 2, -1, 1), 2),
            "Klein vertices, shells 7 and 7": (lambda c: (2 * c + 7, -1, 2), 17),
            "Klein faces, shells 8 and 8": (lambda c: (c + 7, -1, 1), 7)}
    res, tally = {}, {"zero, a wave that never returns": 0, "zero, none found": 0, "no zero, a wave that never returns": 0,
                      "no zero, torsion waves only": 0, "no zero, no wave": 0}
    for name, (tf, d) in fams.items():
        rows = []
        for r in P[name]["strip"]:
            if "order_of_zero" not in r:
                continue
            c = r["c"]
            found = search(*tf(c), d)
            xs = sorted({value(n, m, d) for n, m in found}, key=lambda v: (max(abs(v[0].numerator), v[0].denominator, abs(v[1].numerator), v[1].denominator)))
            zero = r["order_of_zero"] > 0
            t0, t1, k = tf(c)
            orders = [order(x, (Fraction(t0, k), Fraction(t1, k)), d) for x in xs]
            free = [x for x, o in zip(xs, orders) if o == 0]
            assert -1 not in orders
            if zero:
                tally["zero, a wave that never returns" if free else "zero, none found"] += 1
            else:
                tally["no zero, a wave that never returns" if free else "no zero, torsion waves only" if xs else "no zero, no wave"] += 1
            rows.append(dict(c=c, order_of_zero=r["order_of_zero"], waves=len(xs), orders=sorted(set(orders)),
                             first_that_never_returns=f"{free[0][0]} + ({free[0][1]}) sqrt({d})" if free else None))
            print(f"{name}, c = {c:3d}: zero of order {r['order_of_zero']}, X found: {len(xs)}, orders {sorted(set(orders))}" + (f", X = {free[0][0]} + ({free[0][1]}) sqrt({d}) never returns" if free else ""))
            sys.stdout.flush()
        res[name] = rows
    res["tally"] = tally
    print(tally)
    json.dump(res, open(os.path.join(HERE, "waves.json"), "w"), indent=1)
