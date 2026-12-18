"""Stages 3 to 6 for one family of curves  F(t; X, Y) = 0:  special values, Frobenius, identification, readings.

A family is a Laurent polynomial in the step factors X, Y whose coefficients are polynomials in one parameter t.
The common case is a fixed equation, F = t - tau(X, Y); several systems can share it (equation.py).

3. Family. The curve is brought to the standard cubic form of its Jacobian (PARI's ellfromeqn, after a change of
   the two step directions that fits the exponents into a cubic or a biquadratic). The discriminant of that form
   vanishes at the special values of t. For each curve the primes of its conductor are compared with the primes
   at which t meets a special value (the primes dividing a factor of the discriminant at t). meaning() says what happens on real waves (|X| = |Y| = 1) at a special
   value: a band edge, a saddle, two bands touching, or nothing real.
4. Frobenius. For whole t the solutions are counted modulo p; the count is p + 1 - a_p less the points at
   infinity, and x^2 - a_p x + p = 0 is the characteristic equation at p (frobenius.py).
5. Identify. The curve is looked up in the LMFDB (identify.py).
6. Read. Direct sums on the mesh against the curve's numbers (read.py).
"""
import math
from fractions import Fraction

import cypari
import numpy as np
import sympy as sp
from scipy import optimize

from . import equation as eq
from . import frobenius, identify, read

pari = cypari.pari
pari.allocatemem(10 ** 9)
T = sp.Symbol("t")
BIG = 10 ** 8          # above this conductor the L-values are not computed


def to_fraction(g):
    s = str(g)
    return Fraction(int(s.split("/")[0]), int(s.split("/")[1])) if "/" in s else Fraction(int(s))


def fixed(tau):
    """the family t - tau(X, Y)"""
    F = {k: sp.Poly(-c, T) for k, c in tau.items()}
    F[(0, 0)] = sp.Poly(T, T)
    return F


def reduce_lattice(F):
    """re-express the exponents in a basis of the lattice they span: (F, index of that lattice)"""
    keys = list(F)
    base = keys[0]
    u, v = eq._lattice_basis([(k[0] - base[0], k[1] - base[1]) for k in keys])
    if u is None or v is None:
        return F, 1
    det = u[0] * v[1] - u[1] * v[0]
    out = {}
    for (i, j), c in F.items():
        i, j = i - base[0], j - base[1]
        out[(int(sp.Rational(i * v[1] - j * v[0], det)), int(sp.Rational(u[0] * j - u[1] * i, det)))] = c
    xs, ys = [k[0] for k in out], [k[1] for k in out]
    cx, cy = (max(xs) + min(xs)) // 2, (max(ys) + min(ys)) // 2
    return {(i - cx, j - cy): c for (i, j), c in out.items()}, abs(det)


def weierstrass(F):
    """a-invariants (PARI, in t) of the Jacobian of F = 0, or None when the picture does not fit"""
    support = list(F)
    best = None
    for (a, b), (c, d) in eq._UNI:
        moved = [(a * i + b * j, c * i + d * j) for i, j in support]
        mx, my = min(m[0] for m in moved), min(m[1] for m in moved)
        moved = [(m[0] - mx, m[1] - my) for m in moved]
        cubic = all(i + j <= 3 for i, j in moved)
        if cubic or all(i <= 2 and j <= 2 for i, j in moved):
            best = moved
            if cubic:
                break
    if best is None:
        return None
    terms = [f"({str(c.as_expr()).replace('**', '^')})*x^{i}*y^{j}" for (i, j), c in zip(best, F.values())]
    try:
        return pari(f"ellfromeqn({' + '.join(terms)})")
    except Exception:
        return None


def special_values(ell):
    """values of t where the discriminant vanishes or the form breaks: (rational ones, the others as text,
    the factors of the discriminant as polynomials in t)"""
    disc = pari(f"ellinit({ell}).disc")
    rational, other, factors = set(), [], []
    for part in (pari.numerator(disc), pari.denominator(disc)):
        if int(pari.poldegree(part)) < 1:
            continue
        fa = pari.factor(part)
        for k in range(len(fa[0])):
            pol = fa[0][k]
            deg = int(pari.poldegree(pol))
            if deg >= 1 and str(pol) not in factors:
                factors.append(str(pol))
            if deg == 1:
                rational.add(to_fraction(-pari.polcoef(pol, 0) / pari.polcoef(pol, 1)))
            elif deg > 1:
                roots = [complex(r) for r in pari.polroots(pol)]
                other.append({"roots of": str(pol), "real roots": sorted(round(r.real, 10) for r in roots if abs(r.imag) < 1e-12)})
    return sorted(rational), other, factors


def meeting_primes(factors, t):
    """the primes at which t meets a special value: those dividing a factor of the discriminant at t"""
    val = 1
    for pol in factors:
        v = to_fraction(pari(f"subst({pol}, t, {t})"))
        val *= abs(v.numerator * v.denominator)
    return [int(q) for q in sp.primefactors(val)] if val else []


class Waves:
    """F on real waves X = e^(ia), Y = e^(ib): values, whether a level has a real wave, what a special value means"""

    def __init__(self, F, param=T):
        self.keys = np.array(list(F), float)
        self.polys = [sp.lambdify(param, c.as_expr(), "numpy") for c in F.values()]
        self.real = all(sp.expand(F.get((-i, -j), sp.Poly(0, param)).as_expr() - c.as_expr()) == 0 for (i, j), c in F.items())
        a = (np.arange(240) + 0.5) * 2 * np.pi / 240
        self.A, self.B = np.meshgrid(a, a, indexing="ij")

    def coeffs(self, t):
        return np.array([float(f(float(t))) for f in self.polys])

    def grid(self, t):
        out = np.zeros_like(self.A)
        for (i, j), c in zip(self.keys, self.coeffs(t)):
            out += c * np.cos(i * self.A + j * self.B)
        return out

    def inside(self, t, extra=()):
        """is there a real wave at this level: does F take both signs (grid, plus any extra points given)"""
        g = self.grid(t)
        lo, hi = g.min(), g.max()
        if len(extra):
            cs = self.coeffs(t)
            v = [float(np.sum(cs * np.cos(self.keys @ np.array(ab)))) for ab in extra]
            lo, hi = min(lo, min(v)), max(hi, max(v))
        return bool(lo < -1e-9 and hi > 1e-9)

    def meaning(self, t):
        if not self.real:
            return "not a real family"
        cs, ks = self.coeffs(t), self.keys
        val = lambda ab: float(np.sum(cs * np.cos(ks @ ab)))
        grad = lambda ab: -(cs * np.sin(ks @ ab)) @ ks
        hess = lambda ab: -(ks.T * (cs * np.cos(ks @ ab))) @ ks
        kinds, points = set(), []
        for a0 in np.linspace(-np.pi, np.pi, 13):
            for b0 in np.linspace(-np.pi, np.pi, 13):
                sol, _, ok, _ = optimize.fsolve(grad, [a0, b0], fprime=hess, full_output=True, xtol=1e-13)
                if ok != 1 or np.linalg.norm(grad(sol)) > 1e-9 or abs(val(sol)) > 1e-7:
                    continue
                ev = np.linalg.eigvalsh(hess(sol))
                kinds.add("saddle" if ev[0] < -1e-7 and ev[1] > 1e-7 else "extremum" if ev[0] * ev[1] > 1e-12 else "flat point")
                points.append(tuple(sol))
        if not kinds:
            return "no real wave degenerates here"
        eps = 1e-3
        below, above = self.inside(float(t) - eps, points), self.inside(float(t) + eps, points)
        out = []
        if "extremum" in kinds:
            out.append({(True, False): "band edge", (False, True): "band edge", (True, True): "two bands touch",
                        (False, False): "touches zero at one wave and does not cross"}[(below, above)])
        if "saddle" in kinds:
            out.append("saddle energy")
        if "flat point" in kinds:
            out.append("flat point")
        return ", ".join(out)


class Family:
    def __init__(self, name, F, key=None, tau=None, index=1):
        self.name, self.F, self.key, self.tau, self.index = name, F, key, tau, index
        self.genus = eq.genus(list(F))
        self.ell = weierstrass(F) if self.genus == 1 else None
        self.special, self.special_other, self.disc_factors = special_values(self.ell) if self.ell is not None else ([], [], [])
        self.waves = Waves(F)
        self.dF = {k: c.diff(T) for k, c in F.items()}
        self.fibres, self.systems = {}, []

    def equation(self):
        if self.tau is not None:
            return f"{eq.show(self.tau)} = t"
        parts = []
        for (i, j), c in sorted(self.F.items(), key=lambda kv: (abs(kv[0][0]) + abs(kv[0][1]), kv[0])):
            mono = eq.show({(i, j): 1}) if (i, j) != (0, 0) else ""
            parts.append(f"({c.as_expr()})" + (f" {mono}" if mono else ""))
        return " + ".join(parts).replace("**", "^") + " = 0"

    def where(self, t):
        if not self.waves.real:
            return "unknown"
        return "inside the band" if self.waves.inside(t) else "outside the band"

    def default_range(self, pad_low=2, pad_high=4, limit=12):
        pts = [float(s) for s in self.special if self.waves.meaning(s) != "no real wave degenerates here"]
        if not pts:
            pts = [float(s) for s in self.special] or [0.0]
        lo, hi = max(math.floor(min(pts)) - pad_low, -limit), min(math.ceil(max(pts)) + pad_high, limit)
        return [Fraction(n) for n in range(lo, hi + 1)]

    def fibre(self, t, readings=True, density=True, twists=True):
        """everything measured for the curve at t (a Fraction); kept on the family"""
        t = Fraction(t)
        if t in self.fibres:
            return self.fibres[t]
        if self.ell is None or t in self.special:
            return None
        try:
            E = pari(f"ellminimalmodel(ellinit(subst({self.ell}, t, {t})))")
        except Exception:
            return None
        if len(E) < 5:
            return None
        ainvs = [int(c) for c in E[0:5]]
        N = int(pari.ellglobalred(E)[0])
        f = {"t": str(t), "curve": ainvs, "conductor": N, "where": self.where(t)}
        f.update(identify.curve(ainvs, N))
        f["primes of the conductor"] = [int(q) for q in sp.primefactors(N)]
        f["primes where t meets a special value"] = meeting_primes(self.disc_factors, t)
        f["the two sets of primes agree"] = f["primes of the conductor"] == f["primes where t meets a special value"]
        good = [p for p in frobenius.PRIMES if N % p and t.denominator % p]
        f["a_p"] = {str(p): int(pari.ellap(E, p)) for p in good}
        f.update(frobenius.check_counts(self.F, t, f["a_p"]))
        f.update(frobenius.statistics(E, N))
        if N > BIG:
            f["note"] = f"conductor above {BIG}: rank and L-values not computed"
        else:
            f["rank"] = int(pari.ellanalyticrank(E)[0])
            if readings:
                f.update(read.readings(self, t, E, N, density=density, twists=twists))
        self.fibres[t] = f
        return f

    def entry(self):
        return {
            "id": self.name, "equation": self.equation(), "genus": self.genus,
            "sublattice index": self.index,
            "standard form (a1, a2, a3, a4, a6 in t)": str(self.ell) if self.ell is not None else None,
            "special values": [{"t": str(s), "meaning": self.waves.meaning(s)} for s in self.special],
            "special values, not rational": self.special_other,
            "fibres": [self.fibres[t] for t in sorted(self.fibres)],
            "systems": sorted(self.systems, key=lambda d: d["system"]),
        }
