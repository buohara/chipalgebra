"""Stage 2, equation: a field and an operator on the cells of a net give one whole-number equation.

Operators on a wave (arrays in the step factors X, Y, from nets.py):

    hopping   H = sum over bonds of the step to the neighbour            (an electron hopping between sites)
    laplace   L = boundary sum of the interior sum on vertices = degree - H   (the mesh's own second difference)
    loops     1 - v K, K = steps along directed edges with half the turning angle at each corner
              (the Ising magnet: v = tanh of the coupling; Kac and Ward)

The equation of the system is the characteristic equation  P(E; X, Y) = 0  of the operator: for which values E
of the operator does a wave with step factors X, Y exist. It is split into its factors over the whole numbers.
A factor without X and Y is a flat band. A factor of the form  c(E) - h(E) tau(X, Y)  is the fixed equation
tau(X, Y) = t  read at  t = c(E) / h(E):  tau names the family, and t(E) is the map from the system to it.

tau is brought to a standard form (lattice of its exponents reduced, then the smallest picture under changes
of the two step directions and of the signs of X and Y), so that two systems with the same family get the same
key whatever cell and axes they were drawn with.
"""
import cmath
import itertools
import math

import sympy as sp

from .nets import X, Y, dag

E, V = sp.symbols("E v")


# ---------------------------------------------------------------- operators
def hopping(net):
    n = len(net.sites)
    H = sp.zeros(n, n)
    for b, (i, j, (dx, dy)) in enumerate(net.bonds):
        w = net.weights[b]
        H[i, j] += w * X ** dx * Y ** dy
        H[j, i] += sp.conjugate(w) * X ** (-dx) * Y ** (-dy)
    return H


def laplace(net):
    d0 = net.d0()
    return (dag(d0) * d0).applyfunc(sp.expand)


def loops(net):
    """the Ising loop array on directed edges; phases are half the turning angles (floats, rounded afterwards)"""
    H = net.half_edges()
    n = len(H)
    ang = []
    for i, j, o, b, s in H:
        p, q = net.cart(net.sites[i]), net.cart((net.sites[j][0] + o[0], net.sites[j][1] + o[1]))
        ang.append(math.atan2(q[1] - p[1], q[0] - p[0]))
    K = sp.zeros(n, n)
    for a, (i, j, o, b, s) in enumerate(H):                  # arrive along a, leave along c
        for c, (i2, j2, o2, b2, s2) in enumerate(H):
            if i2 != j or c == a ^ 1:
                continue
            turn = (ang[c] - ang[a] + math.pi) % (2 * math.pi) - math.pi
            ph = cmath.exp(0.5j * turn)
            K[c, a] = sp.Float(ph.real, 30) * X ** o2[0] * Y ** o2[1] + sp.I * sp.Float(ph.imag, 30) * X ** o2[0] * Y ** o2[1]
    return K


# ---------------------------------------------------------------- Laurent polynomials as dicts
def laurent(expr, param):
    """expr in X, Y and param -> {(i, j): polynomial in param}"""
    expr = sp.together(sp.expand(expr))
    num, den = sp.fraction(expr)
    pn = sp.Poly(sp.expand(num), X, Y)
    pd = sp.Poly(sp.expand(den), X, Y)
    if len(pd.monoms()) != 1:
        raise ValueError("denominator is not a single monomial")
    (dx, dy), dc = pd.monoms()[0], pd.coeffs()[0]
    return {(i - dx, j - dy): sp.Poly(sp.expand(c / dc), param) for (i, j), c in zip(pn.monoms(), pn.coeffs())}


def characteristic(M, param=E):
    """factors of the characteristic equation: list of ({(i, j): Poly in param}, multiplicity)"""
    n = M.shape[0]
    P = sp.expand((param * sp.eye(n) - M).berkowitz_det()) if n > 1 else param - M[0, 0]
    return factors(P, param)


def factors(P, param):
    num, den = sp.fraction(sp.together(sp.expand(P)))
    _, facs = sp.factor_list(sp.expand(num), X, Y, param)
    out = []
    for f, m in facs:
        if not (f.free_symbols & {X, Y, param}):
            continue
        if f in (X, Y):
            continue                                         # a monomial, not an equation
        d = laurent(f, param)
        # centre the picture: divide by the monomial at the centre of the support
        xs, ys = [k[0] for k in d], [k[1] for k in d]
        cx, cy = (max(xs) + min(xs)) // 2, (max(ys) + min(ys)) // 2
        out.append(({(i - cx, j - cy): c for (i, j), c in d.items()}, m))
    return out


def ising_equation(net, tol=1e-9):
    """det(1 - v K) with its coefficients rounded to whole numbers (they are whole; the phases cancel)"""
    K = loops(net)
    n = K.shape[0]
    det = sp.expand((sp.eye(n) - V * K).berkowitz_det())
    poly = sp.Poly(det, X, 1 / X, Y, 1 / Y, V)
    out = 0
    for mon, c in zip(poly.monoms(), poly.coeffs()):
        c = complex(c)
        if abs(c.imag) > tol or abs(c.real - round(c.real)) > tol:
            raise ValueError(f"a coefficient is not a whole number: {c}")
        if round(c.real):
            out += round(c.real) * X ** (mon[0] - mon[1]) * Y ** (mon[2] - mon[3]) * V ** mon[4]
    return factors(out, V)


# ---------------------------------------------------------------- shape of a factor
def is_flat(fac):
    return set(fac) == {(0, 0)}


def hull(points):
    pts = sorted(set(points))
    if len(pts) <= 2:
        return pts
    cross = lambda o, a, b: (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def genus(support):
    """number of whole points strictly inside the picture of the exponents (Pick's count)"""
    h = hull(support)
    if len(h) < 3:
        return 0
    area2 = abs(sum(h[k][0] * h[(k + 1) % len(h)][1] - h[(k + 1) % len(h)][0] * h[k][1] for k in range(len(h))))
    edge = sum(math.gcd(abs(h[k][0] - h[(k + 1) % len(h)][0]), abs(h[k][1] - h[(k + 1) % len(h)][1])) for k in range(len(h)))
    return (area2 - edge + 2) // 2


def split_family(fac, param):
    """fac = c(E) - h(E) tau(X, Y)  ->  (tau as {(i, j): whole number}, t(E) as a sympy ratio), or None"""
    rest = {k: c for k, c in fac.items() if k != (0, 0)}
    if not rest:
        return None
    ref = next(iter(rest.values()))
    ratios = {}
    for k, c in rest.items():
        q = sp.cancel(c.as_expr() / ref.as_expr())
        if q.free_symbols:
            return None
        ratios[k] = sp.Rational(q)
    den = sp.ilcm(*[r.q for r in ratios.values()])
    ints = {k: int(r * den) for k, r in ratios.items()}
    g = sp.igcd(*ints.values())
    lead = ints[min(ints)]
    sgn = 1 if lead > 0 else -1
    tau = {k: sgn * v // g for k, v in ints.items()}
    h = ref.as_expr() * sp.Rational(den, g) ** -1 * sgn        # fac = c00 + h * tau
    c00 = fac.get((0, 0), sp.Poly(0, param)).as_expr()
    return tau, sp.cancel(-c00 / h)


def _lattice_basis(vectors):
    M = [list(v) for v in vectors if any(v)]
    while sum(1 for v in M if v[0] != 0) > 1:
        M.sort(key=lambda v: (v[0] == 0, abs(v[0])))
        p = M[0]
        for v in M[1:]:
            if v[0] != 0:
                q = v[0] // p[0]
                v[0] -= q * p[0]
                v[1] -= q * p[1]
    u = next((v for v in M if v[0] != 0), None)
    g = 0
    for v in M:
        if v[0] == 0:
            g = math.gcd(g, abs(v[1]))
    return u, ([0, g] if g else None)


_UNI = [((a, b), (c, d)) for a, b, c, d in itertools.product(range(-2, 3), repeat=4) if abs(a * d - b * c) == 1]


def standard_form(tau):
    """(key, tau in standard form, index of the sublattice): the same for every drawing of one family"""
    u, v = _lattice_basis(list(tau))
    index = 1
    if u is not None and v is not None:
        index = abs(u[0] * v[1] - u[1] * v[0])
        det = u[0] * v[1] - u[1] * v[0]
        red = {}
        for (i, j), c in tau.items():
            m, n = sp.Rational(i * v[1] - j * v[0], det), sp.Rational(u[0] * j - u[1] * i, det)
            red[(int(m), int(n))] = c
        tau = red
    best = None
    for (a, b), (c, d) in _UNI:
        moved = {(a * i + b * j, c * i + d * j): val for (i, j), val in tau.items()}
        for sx, sy in ((1, 1), (-1, 1), (1, -1), (-1, -1)):
            pic = tuple(sorted((k, val * sx ** (k[0] % 2) * sy ** (k[1] % 2)) for k, val in moved.items()))
            size = (max(abs(k[0]) + abs(k[1]) for k, _ in pic), sum(abs(k[0]) + abs(k[1]) for k, _ in pic))
            cand = (size, tuple(-v for _, v in pic), pic)
            if best is None or cand < best:
                best = cand
    pic = best[2]
    return " ".join(f"{v:+d}:{i},{j}" for (i, j), v in pic), dict(pic), index


def show(tau):
    """tau as text, e.g. X + 1/X + Y + 1/Y"""
    def mono(i, j):
        parts = []
        for name, e in (("X", i), ("Y", j)):
            if e > 0:
                parts.append(name if e == 1 else f"{name}^{e}")
        num = " ".join(parts) or "1"
        dparts = []
        for name, e in (("X", -i), ("Y", -j)):
            if e > 0:
                dparts.append(name if e == 1 else f"{name}^{e}")
        if dparts:
            den = " ".join(dparts)
            return f"{num}/{den}" if len(dparts) == 1 else f"{num}/({den})"
        return num
    terms = []
    for (i, j), c in sorted(tau.items(), key=lambda kv: (-(kv[0][0] + kv[0][1]), -kv[0][0])):
        m = mono(i, j)
        coef = "" if abs(c) == 1 else f"{abs(c)} "
        terms.append(("- " if c < 0 else "+ ") + coef + m)
    s = " ".join(terms)
    return s[2:] if s.startswith("+ ") else s
