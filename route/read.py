"""Stage 6, read: direct sums on the mesh against the numbers of the curve.

Direct sums, for a family F(t; X, Y) on real waves X = e^(ia), Y = e^(ib) (F = t - tau for a fixed equation):

    outside the band    Green function at the origin   G(t) = average of (dF/dt) / F
                        free energy                    f(t) = average of log |F|
    inside the band     density of states              rho(t) = (1 / 4 pi^2) x integral along the level curve F = 0
                                                       of |dF/dt| / |dF/db|

Numbers of the curve (PARI): its real period w1, its imaginary period w2, L(1), N L(2) / 4 pi^2 (which is L'(0)
up to the sign of the functional equation, and is recorded under the name L'(0)), and
L(1) of the curve twisted by a small discriminant D.

Each direct sum is divided by the candidate it should match, and the ratio is accepted only when it is a
fraction with a small denominator to nine digits. Every such ratio in an entry is a measured one.
"""
import math
from fractions import Fraction

import cypari
import mpmath as mp
import numpy as np
import sympy as sp

pari = cypari.pari
TWISTS = (-3, -4, -7, -8, -11, -15, -19, -20, -23, -24)


def rational(x, height=10 ** 5, tol=1e-9):
    """x as a fraction p/q when it is one to nine digits and p q is at most `height`; otherwise None.
    The fraction is the first continued-fraction step that reaches nine digits, so a ratio is accepted only
    when it is far simpler than the precision would allow by chance."""
    if x is None or not math.isfinite(x) or x == 0:
        return None
    sign, y = (1 if x > 0 else -1), abs(x)
    p0, q0, p1, q1, r = 0, 1, 1, 0, y
    for _ in range(40):
        a = math.floor(r)
        p0, q0, p1, q1 = p1, q1, a * p1 + p0, a * q1 + q0
        if p1 * q1 > height:
            return None
        if abs(p1 / q1 - y) < tol * y:
            return Fraction(sign * p1, q1)
        if r - a < 1e-15:
            return None
        r = 1 / (r - a)
    return None


def _grids(fam, t, n=1600):
    """F and dF/dt on a grid of real waves"""
    a = (np.arange(n) + 0.5) * 2 * np.pi / n
    A, B = np.meshgrid(a, a, indexing="ij")
    f, df = np.zeros_like(A), np.zeros_like(A)
    tt = sp.Rational(t.numerator, t.denominator)
    for (i, j), c in fam.F.items():
        w = np.cos(i * A + j * B)
        f += float(c.eval(tt)) * w
        df += float(fam.dF[(i, j)].eval(tt)) * w
    return f, df


def green(fam, t):
    f, df = _grids(fam, t)
    return float(np.mean(df / f))


def free_energy(fam, t):
    f, _ = _grids(fam, t)
    return float(np.mean(np.log(np.abs(f))))


def dos(fam, t, dps=34):
    """density of states at t (inside the band), by a one-dimensional integral along the level curve"""
    mp.mp.dps = dps
    tt = sp.Rational(t.numerator, t.denominator)
    cf = {k: mp.mpf(sp.Rational(c.eval(tt)).p) / sp.Rational(c.eval(tt)).q for k, c in fam.F.items()}
    df = {k: mp.mpf(sp.Rational(c.eval(tt)).p) / sp.Rational(c.eval(tt)).q for k, c in fam.dF.items()}
    js = sorted({j for _, j in cf})
    jmin, jmax = js[0], js[-1]
    if jmax == jmin:
        return None

    def weight(a):
        coef = {j: mp.mpc(0) for j in range(jmin, jmax + 1)}
        dco = {j: mp.mpc(0) for j in range(jmin, jmax + 1)}
        for (i, j), c in cf.items():
            e = mp.expj(i * a)
            coef[j] += c * e
            dco[j] += df[(i, j)] * e
        poly = [coef[j] for j in range(jmax, jmin - 1, -1)]
        while poly and abs(poly[0]) < mp.mpf(10) ** (-dps + 6):
            poly = poly[1:]
        if len(poly) < 2:
            return mp.mpf(0), 0
        try:
            roots = mp.polyroots(poly, maxsteps=300, extraprec=120)
        except mp.libmp.libhyper.NoConvergence:
            return mp.mpf(0), 0
        total, n = mp.mpf(0), 0
        for y in roots:
            if abs(abs(y) - 1) < mp.mpf(10) ** -22:
                slope = abs(sum(j * coef[j] * y ** j for j in coef))          # |dF/db|
                if slope > 0:
                    total += abs(sum(dco[j] * y ** j for j in dco)) / slope   # |dF/dt| / |dF/db|
                    n += 1
        return total, n

    grid = [-mp.pi + k * 2 * mp.pi / 720 + mp.mpf("0.0001234") for k in range(721)]
    counts = [weight(a)[1] for a in grid]
    breaks = [grid[0]]
    for k in range(720):
        if counts[k] != counts[k + 1]:
            lo, hi, clo = grid[k], grid[k + 1], counts[k]
            for _ in range(120):
                mid = (lo + hi) / 2
                if weight(mid)[1] == clo:
                    lo = mid
                else:
                    hi = mid
            breaks.append((lo + hi) / 2)
    breaks.append(grid[-1])
    total = mp.mpf(0)
    for u, v in zip(breaks, breaks[1:]):
        if weight((u + v) / 2)[1] > 0:
            total += mp.quad(lambda a: weight(a)[0], [u, (u + v) / 2, v])
    return float(total / (4 * mp.pi ** 2))


def readings(fam, t, E, N, density=True, twists=True):
    """the direct sums at t and their ratios to the curve's numbers"""
    out = {}
    L = pari.lfuncreate(E)
    L1 = float(pari.lfun(L, 1))
    om = E.omega()
    w1, w2 = abs(float(pari.real(om[0]))), abs(float(pari.imag(om[1])))
    out["L(1)"] = round(L1, 12) if abs(L1) > 1e-12 else 0.0
    out["real period"] = round(w1, 12)
    out["imaginary period"] = round(w2, 12)
    r = rational(L1 / w1)
    out["L(1) / real period"] = str(r) if r else ("0" if abs(L1) < 1e-12 else None)
    if not fam.waves.real:
        return out
    if fam.where(t) == "outside the band":
        G = green(fam, t)
        out["Green function at the origin"] = round(G, 12)
        for name, w in (("imaginary period", w2), ("real period", w1)):
            r = rational(2 * math.pi * abs(G) / w)
            if r:
                out[f"Green function x 2 pi / {name}"] = str(r)
                break
        for D in (TWISTS if twists else ()):
            Lt = float(pari.lfun(pari.lfuncreate(pari.elltwist(E, D)), 1))
            if abs(Lt) > 1e-9:
                r = rational(2 * math.pi * abs(G) / (math.sqrt(abs(D)) * Lt))
                if r:
                    out["Green function as L(1) of a twist"] = {"D": D, "2 pi G / (sqrt|D| L(twist, 1))": str(r)}
                    break
        F = free_energy(fam, t)
        Lp0 = N * float(pari.lfun(L, 2)) / (4 * math.pi ** 2)
        out["free energy"] = round(F, 12)
        out["L'(0)"] = round(Lp0, 12)
        r = rational(F / Lp0)
        out["free energy / L'(0)"] = str(r) if r else None
    elif density:
        rho = dos(fam, t)
        if rho is not None:
            out["density of states"] = round(rho, 12)
            for name, w in (("real period", w1), ("imaginary period", w2)):
                r = rational(4 * math.pi ** 2 * rho / w)
                if r:
                    out[f"density of states x 4 pi^2 / {name}"] = str(r)
                    break
    return out
