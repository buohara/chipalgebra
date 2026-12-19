"""Background B: the special values of M (transitions), the bands, and the degree computed from the special fibres.

The 4D equation is a family of pairs of curves over the line of s (vertex block) or over the conic
v^2 = 27 (16 - s^2) (all cells):   the plane 12 at tau,  and the free plane 34 at M - s.
The plane 12 is singular at tau = 0 (saddle) and tau = +-4 (band edges). The free plane is singular at
M - s = 0 (saddle) and M - s = +-4 (band edges). M is special when two of these meet: M = x + y.

Degree computed from the special fibres (not a count). For the piece a0 the two families of curves give a
family of 4-dimensional spaces over the base. Each special point takes 2 from 4 x (number of special points - 2):

    degree = 2 x (number of special points, the points at infinity included) - 8

and a point where the family is twisted by a sign (W = 0 and infinity in the minus pieces) takes 4 instead of 2.
The rule is checked against every case that was counted (euler_B.py):
    free field              7 points  -> 6  = 4 new numbers + 2 (q times the plane at M)        counted: 6
    B vertex, M = 0, plus   7 points  -> 6                                                       counted: 6
    B vertex, M = 0, minus  5 points and 2 twisted -> 10                                         counted: 10
    the same at p = 11      one point fewer -> 4 and 8                                           counted: 4 and 8

Run from the repository root:  python3 mining/strong-su3/strip_B.py        (about 1 minute)
"""
import itertools

import sympy as sp

s, tau = sp.symbols("s tau")
vertex = s ** 3 - 6 * s - tau
cells = tau ** 2 - (2 * s ** 3 - 21 * s) * tau + s ** 6 - 21 * s ** 4 + 117 * s ** 2 - 108


def special_s(eq):
    """{tau0: [(factor, multiplicity)]} and the real roots, for tau0 = 0, 4, -4"""
    out = {}
    for t0 in (0, 4, -4):
        poly = sp.Poly(eq.subs(tau, t0), s)
        fac = sp.factor_list(poly.as_expr())[1]
        roots = sorted({r for f, _ in fac for r in sp.Poly(f, s).nroots(n=12)}, key=lambda z: (sp.re(z), sp.im(z)))
        distinct = sum(sp.Poly(f, s).degree() for f, _ in fac)
        out[t0] = (fac, roots, distinct)
    return out


def bands(eq, lo=-4.5, hi=4.5, n=18001):
    """the real s for which some root tau of the equation lies in [-4, 4]: the spectrum of the plane 12"""
    import numpy as np
    xs = np.linspace(lo, hi, n)
    inside = np.zeros(n, dtype=bool)
    for i, x in enumerate(xs):
        for r in np.roots([float(c) for c in sp.Poly(eq.subs(s, x), tau).all_coeffs()]):
            if abs(r.imag) < 1e-9 and -4 - 1e-9 <= r.real <= 4 + 1e-9:
                inside[i] = True
    out, start = [], None
    for i in range(n):
        if inside[i] and start is None:
            start = xs[i]
        if start is not None and (not inside[i] or i == n - 1):
            out.append((round(float(start), 3), round(float(xs[i - 1 if not inside[i] else i]), 3)))
            start = None
    return out


def main():
    for name, eq in (("vertex block (named check)", vertex), ("all cells (the field)", cells)):
        print(name + ":  " + str(sp.Eq(eq, 0)))
        sp_s = special_s(eq)
        pts = 0
        allroots = []
        for t0, (fac, roots, distinct) in sp_s.items():
            pts += distinct
            real = [float(sp.re(r)) for r in roots if abs(sp.im(r)) < 1e-9]
            allroots += real
            print(f"   tau = {t0:+d}: " + " ".join(f"({f})" + (f"^{m}" if m > 1 else "") for f, m in fac)
                  + f"   {distinct} distinct values of s, real: {[round(r, 4) for r in real]}")
        b = bands(eq)
        print(f"   bands of the plane 12 in s: {b}")
        top = max(e for _, e in b)
        print(f"   bands on the 4D mesh in M: from {-(top + 4):.3f} to {top + 4:.3f}; the field without mass sits at the upper edge M = {top + 4:.4f}")
        special = sorted({round(x + y, 4) for x in allroots for y in (0, 4, -4)})
        whole = [int(v) for v in special if abs(v - round(v)) < 1e-9]
        print(f"   special values of M (real): {len(special)}; the whole numbers among them: {whole}")
        if eq is vertex:
            n_inf, n_free = 1, 3
        else:
            n_inf, n_free = 2, 6              # the conic has two points at infinity; M - s = y has two points on it
        total = pts + n_free + n_inf
        print(f"   degree of the piece a0 at a general M, computed: 2 x ({pts} + {n_free} + {n_inf}) - 8 = {2 * total - 8}")
        if eq is cells:
            print("   further special values for all cells: M = 0, +-4, +-8, where M - s = y is met at s = +-4, the two")
            print("   ends of the conic v^2 = 27 (16 - s^2). At M = 0: 2 x (16 + 4 + 2) - 8 = 36, as 16 (plus) + 20 (minus).")
        else:
            print("   at M = 0: 16, as 6 (plus) + 10 (minus); both counted")
        print()


if __name__ == "__main__":
    main()
