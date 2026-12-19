"""The electron's equation on the 4D mesh, free and in a fixed potential of half-unit fluxes: derivation and checks.

Run from the repository root:  python3 mining/qed-electron/equation.py        (about 1.5 minutes)

Cells and labels. Directions 0 (time), 1, 2, 3; squares +1, -1, -1, -1. A cell is a site and a set of directions
(a basis k-vector); psi is even (vertices, faces, 4-volumes), the equation sits on the odd cells (edges, 3-volumes).

A. Free electron, first order (source: NOTES.md "Mass term as one trivector", trivector_mass.py):
       k psi = m psi T,   k = sum_i (y_i - 1/y_i) g_i,   T = g0 g1 g2,   y_i = factor per half step.
   Multiplying by k once more gives k^2 psi = -m^2 psi, and k^2 is the number sum_i sig_i (u_i - 2):
       F(x; m) = u0 - u1 - u2 - u3 + m^2 + 4 = 0,      u_i = x_i + 1/x_i,  x_i = y_i^2.
   Checks: sign and limit (small waves: k0^2 = k1^2 + k2^2 + k3^2 + m^2; the wave at rest at m = 1 has period 6),
   and the number of patterns that carry a field against the number of solutions of F, p = 5, 7, 11.

B. Turns. A is one turn (+1 or -1) on every edge; a step along an edge is multiplied by the edge's turn, in the
   interior sum and in the boundary sum alike (placement4d.py). The turned derivative D maps even to odd and odd to
   even. Its square on the even cells needs whole steps only, and the equation counted is
       D D psi = -m^2 psi,    psi even,
   which every solution of D psi = m psi T satisfies as long as multiplication by T on the right commutes with D.
   D D = (second difference with turns) + (flux term that carries a cell across a face of the flux plane).
   B1. the flux plane alone, exactly (symbols): the values lam of D D in a plane with half a unit of flux
   B2. the gauge test for psi even: three sets of turns with the same fluxes, and turns in one sum only
   B3. the equation on the enlarged cell against the field count, p = 5, 7:
         no field             F = 0; on a 2 x 2 cell: (r^2 - 4 - U1 - U2)^2 = 4 (U1 + 2)(U2 + 2), r = u0 - u3 + m^2 + 4
         flux in plane 1-2    (u0 - u3 + m^2 + 4)^2 = 8 + U1 + U2                 (space-space: magnetic)
         flux in plane 0-3    (u1 + u2 - m^2 - 4)^2 = U0 + U3                     (time-space: electric)
         flux in both         (a - b)^2 - 2 c^2 (a + b) + c^4 = 0,  a = 8 + U1 + U2,  b = U0 + U3,  c = m^2 + 4
       U_i = X_i + 1/X_i with X_i the factor for two steps (the enlarged cell is two sites long in the flux plane).
   B4. the same identity at random points with exact fractions (the condition for a nonzero psi is a power of the
       equation), and the same code with every turn +1 (no flux on the enlarged cell: the free equation).
"""
import itertools
import os
import sys
from fractions import Fraction

import numpy as np
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "experiments", "mesh_lfunction"))

from meshga import Mesh, all_patterns, rank_mod                    # noqa: E402
from route import count                                            # noqa: E402

ME = Mesh(4, time=(1, 2, 3))                                       # squares +1, -1, -1, -1
SIG = ME.sig
EVEN = [a for a in range(16) if ME.grade(a) % 2 == 0]
ODD = [a for a in range(16) if ME.grade(a) % 2 == 1]
T = ME.mul(ME.mul({1: 1}, {2: 1}), {4: 1})                         # g0 g1 g2: time and the spin plane


# ------------------------------------------------------------------------------------------------ A. free
def free_first_order_count(m, p):
    """patterns (y_0..y_3) that carry a nonzero even psi with k psi = m psi T, and the number of fields"""
    L = [ME.left({1 << i: 1})[np.ix_(ODD, EVEN)] for i in range(4)]
    RT = ME.right(T)[np.ix_(ODD, EVEN)]
    Y, Yi = all_patterns(4, p)
    K = np.zeros((len(Y), 8, 8), dtype=np.int64) - m * RT[None]
    for i in range(4):
        K += ((Y[:, i] - Yi[:, i]) % p)[:, None, None] * L[i][None]
    null = 8 - rank_mod(K % p, p)
    return int((null > 0).sum()), int(null.sum())


def F_free(m):
    return lambda x0, x1, x2, x3, p: _u(x0, p) - _u(x1, p) - _u(x2, p) - _u(x3, p) + m * m + 4


def _inv_table(p):
    return np.array([0] + [pow(a, -1, p) for a in range(1, p)], dtype=np.int64)


def _u(x, p):
    return x + _inv_table(p)[x]


def torus(f, p):
    return count.torus_count(lambda *xs: f(*xs, p), p, 4)


# ------------------------------------------------------------------------------------------------ B. turns
def sites_of(n, doubled):
    return list(itertools.product(*[(0, 1) if i in doubled else (0,) for i in range(n)]))


def _fwd(s, i, doubled):
    """the site reached by one step along i, and whether the step leaves the enlarged cell"""
    if i not in doubled:
        return s, True
    t = list(s)
    t[i] ^= 1
    return tuple(t), s[i] == 1


def turned_derivative(mesh, doubled, turn, X, Xi, place="both", one=1):
    """D on the enlarged cell, corner labels: entries are built from X[i], Xi[i] (the factor of the enlarged cell
    along i and its inverse) with + and *. turn(i, site) is the turn on the edge that leaves `site` along i.
    Returns a nested list [row][col] of entries (numbers, symbols or arrays)."""
    n, D = mesh.n, mesh.size
    W = [mesh.interior(i) for i in range(n)]
    C = [mesh.boundary(i) for i in range(n)]
    sites = sites_of(n, doubled)
    idx = {s: k for k, s in enumerate(sites)}
    size = len(sites) * D
    K = [[0 * one for _ in range(size)] for _ in range(size)]

    def add(r0, c0, M, factor):
        for r in range(D):
            for c in range(D):
                if M[r, c]:
                    K[r0 + r][c0 + c] = K[r0 + r][c0 + c] + int(M[r, c]) * factor

    for s in sites:
        r = D * idx[s]
        for i in range(n):
            add(r, r, -W[i] + C[i], one)
            t, leaves = _fwd(s, i, doubled)
            u = turn(i, s) if place in ("interior", "both") else 1
            add(r, D * idx[t], W[i], u * (X[i] if leaves else one))
            b = t                                                   # the site behind s (cells are 1 or 2 long)
            leaves_b = _fwd(b, i, doubled)[1]
            u = turn(i, b) if place in ("boundary", "both") else 1
            add(r, D * idx[b], C[i], -u * (Xi[i] if leaves_b else one))
    return K, sites


def gaugeA(planes):                       # turn on the edges along b: (-1)^(x_a)
    return lambda i, s: int(np.prod([(-1) ** s[a] for a, b in planes if i == b]))


def gaugeB(planes):                       # turn on the edges along a: (-1)^(x_b)
    return lambda i, s: int(np.prod([(-1) ** s[b] for a, b in planes if i == a]))


def no_turns(i, s):
    return 1


def regauged(turn, doubled, flip):        # the field is multiplied by -1 at the sites in `flip`
    g = lambda s: -1 if s in flip else 1

    def t(i, s):
        nxt = list(s)
        if i in doubled:
            nxt[i] ^= 1
        return turn(i, s) * g(s) * g(tuple(nxt))
    return t


def second_order_count(doubled, turn, m, p, place="both", chunk=600):
    """patterns of the enlarged cell that carry a nonzero even psi with D D psi = -m^2 psi, and the number of
    independent fields. Patterns: one factor per direction for a whole pass through the enlarged cell."""
    X, Xi = all_patterns(4, p)
    nsite = 2 ** len(doubled)
    ev = [16 * s + a for s in range(nsite) for a in EVEN]
    od = [16 * s + a for s in range(nsite) for a in ODD]
    pat = fields = 0
    for a in range(0, len(X), chunk):
        x, xi = X[a:a + chunk], Xi[a:a + chunk]
        one = np.ones(len(x), dtype=np.int64)
        K, _ = turned_derivative(ME, doubled, turn, [x[:, i] for i in range(4)], [xi[:, i] for i in range(4)],
                                 place, one)
        N = np.stack([np.stack(row, -1) for row in K], -2) % p         # (batch, size, size)
        DD = (N[:, ev][:, :, od] @ N[:, od][:, :, ev]) % p
        DD = (DD + (m * m) * np.eye(len(ev), dtype=np.int64)[None]) % p
        null = len(ev) - rank_mod(DD, p)
        pat += int((null > 0).sum())
        fields += int(null.sum())
    return pat, fields


def Q_free(m):
    return F_free(m)


def Q_free_enlarged(m):                   # no field, read on a cell of 2 x 2 sites in plane 1-2: the product of F
    def f(x0, X1, X2, x3, p):             # over the four choices of sign of x1, x2 (x1^2 = X1, x2^2 = X2)
        r = (_u(x0, p) - _u(x3, p) + m * m + 4) % p
        U1, U2 = _u(X1, p) % p, _u(X2, p) % p
        return (r * r - 4 - U1 - U2) ** 2 - 4 * (U1 + 2) * (U2 + 2)
    return f


def Q_magnetic(m):                        # flux in plane 1-2; X1, X2 are two-step factors
    return lambda x0, X1, X2, x3, p: (_u(x0, p) - _u(x3, p) + m * m + 4) ** 2 - 8 - _u(X1, p) - _u(X2, p)


def Q_electric(m):                        # flux in plane 0-3; X0, X3 are two-step factors
    return lambda X0, x1, x2, X3, p: (_u(x1, p) + _u(x2, p) - m * m - 4) ** 2 - _u(X0, p) - _u(X3, p)


def Q_both(m):                            # flux in planes 1-2 and 0-3; all four are two-step factors
    c = m * m + 4

    def f(X0, X1, X2, X3, p):
        a = (8 + _u(X1, p) + _u(X2, p)) % p
        b = (_u(X0, p) + _u(X3, p)) % p
        return (a - b) ** 2 - 2 * c * c * (a + b) + c ** 4
    return f


def exact_power(doubled, turn, m, Qsym, points):
    """at points with whole-number step factors: is the condition for a nonzero even psi (the 'volume' of D D + m^2
    on the even cells, computed by exact elimination in PARI) equal to Q^r times a step factor? Returns r or None."""
    import cypari
    pari = cypari.pari
    pari.allocatemem(8 * 10 ** 6, 10 ** 9, silent=True)
    nsite = 2 ** len(doubled)
    ev = [16 * s + a for s in range(nsite) for a in EVEN]
    od = [16 * s + a for s in range(nsite) for a in ODD]
    rs = set()
    for pt in points:
        X = [Fraction(v) for v in pt]
        Xi = [1 / v for v in X]
        K, _ = turned_derivative(ME, doubled, turn, X, Xi, "both", Fraction(1))
        K = [[Fraction(v) for v in row] for row in K]
        A = [[K[r][c] for c in od] for r in ev]
        B = [[K[r][c] for c in ev] for r in od]
        n = len(ev)
        DD = [[sum(A[r][j] * B[j][c] for j in range(n)) + (m * m if r == c else 0) for c in range(n)] for r in range(n)]
        s = "[" + ";".join(",".join(f"{v.numerator}/{v.denominator}" for v in row) for row in DD) + "]"
        vol = Fraction(str(pari(f"matdet({s})")))
        q = Fraction(Qsym(*X))
        if q == 0 or vol == 0:
            return None
        r = None
        for cand in range(1, n + 1):                        # vol = q^cand exactly (the step factors cancel)
            if vol == q ** cand:
                r = cand
                break
        rs.add(r)
    return rs.pop() if len(rs) == 1 else None


def main():
    print("A. free electron")
    k = sp.symbols("k0:4", real=True)
    m, eps = sp.symbols("m eps", positive=True)
    Fs = sum(SIG[i] * (2 * sp.cos(eps * k[i]) - 2) for i in range(4)) + (eps * m) ** 2
    lead = sp.series(Fs, eps, 0, 4).removeO()
    print("   small waves, x_i = exp(i eps k_i), mass eps m:  F =", sp.factor(lead), " + O(eps^4)")
    print("   -> k0^2 = k1^2 + k2^2 + k3^2 + m^2:", sp.simplify(lead + eps ** 2 * (k[0] ** 2 - k[1] ** 2 - k[2] ** 2 - k[3] ** 2 - m ** 2)) == 0)
    x = sp.Symbol("x")
    print("   wave at rest, m = 1: u0 = 2 - m^2 = 1, x0^2 - x0 + 1 = 0, x0^6 = 1:", sp.rem(x ** 6 - 1, x ** 2 - x + 1, x) == 0,
          "  (modulo 7: x0 = 3, and 3 + 1/3 = 3 + 5 = 8 = 1)")
    for mm in (1, 2):
        rows = []
        for p in (5, 7, 11):
            pat, fld = free_first_order_count(mm, p)
            # the same equation in half-step factors: x_i = y_i^2
            ny = count.torus_count(lambda *ys: F_free(mm)(*[(y * y) % p for y in ys], p), p, 4)
            nx = torus(F_free(mm), p)
            so = second_order_count((), no_turns, mm, p)
            rows.append((p, pat, fld, ny, nx, so))
        print(f"   m = {mm}: (p, patterns in y that carry a field, fields, solutions of F in y, solutions of F in x,"
              f" (patterns, fields) of D D psi = -m^2 psi in x)")
        for r in rows:
            print("      ", r, " ok" if r[1] == r[3] and r[2] == 4 * r[1] and r[5] == (r[4], 8 * r[4]) else " MISMATCH")

    print("\nB1. the flux plane alone: values lam of D D on a 2 x 2 cell with half a unit of flux (exact, symbols)")
    lam = sp.Symbol("lam")
    Xs = sp.symbols("X_a X_b")
    for label, time in (("squares +1, +1", ()), ("squares -1, -1 (plane 1-2)", (0, 1)), ("squares +1, -1 (plane 0-3)", (1,))):
        me2 = Mesh(2, time=time)
        K, _ = turned_derivative(me2, (0, 1), gaugeA([(0, 1)]), list(Xs), [1 / v for v in Xs], "both", sp.Integer(1))
        N = sp.Matrix(K)
        cp = sp.factor((N * N - lam * sp.eye(16)).det(method="berkowitz"))
        q = [b for b, e in sp.factor_list(sp.numer(sp.together(cp)))[1] if b.has(lam)]
        expo = [e for b, e in sp.factor_list(sp.numer(sp.together(cp)))[1] if b.has(lam)]
        # q / (X_a X_b) = U_a + U_b - (a polynomial in lam alone)
        poly = sp.simplify(Xs[0] + 1 / Xs[0] + Xs[1] + 1 / Xs[1] - sp.expand(q[0] / (Xs[0] * Xs[1])))
        if poly.has(*Xs):
            poly = sp.simplify(-(Xs[0] + 1 / Xs[0] + Xs[1] + 1 / Xs[1]) - sp.expand(q[0] / (Xs[0] * Xs[1])))
            poly = -poly
        print(f"   {label}:  U_a + U_b = {sp.expand(poly)} = {sp.factor(poly + 8)} - 8,   to the power {expo[0]}")

    print("\nB2. gauge test, psi even, flux in plane 1-2, m = 1: (patterns, fields) for three sets of turns")
    one = [(1, 2)]
    for place in ("interior", "boundary", "both"):
        ok, rows = True, []
        for p in (5, 7):
            c = [second_order_count((1, 2), t, 1, p, place) for t in
                 (gaugeA(one), gaugeB(one), regauged(gaugeA(one), (1, 2), [(0, 0, 1, 0)]),
                  regauged(gaugeB(one), (1, 2), [(0, 1, 0, 0), (0, 1, 1, 0)]))]
            ok &= len(set(c)) == 1
            rows.append(f"p = {p}: " + " | ".join(f"{a},{b}" for a, b in c))
        print(f"   turns in {place:8s}: {'same for all' if ok else 'DIFFER'}   " + "   ".join(rows), flush=True)

    print("\nB3. equation on the enlarged cell against the field count (patterns), m = 1 and m = 2")
    cases = [("no field, cell 2 x 2 in plane 1-2", (1, 2), no_turns, Q_free_enlarged),
             ("flux in plane 1-2", (1, 2), gaugeA([(1, 2)]), Q_magnetic),
             ("flux in plane 0-3", (0, 3), gaugeA([(0, 3)]), Q_electric),
             ("flux in planes 1-2 and 0-3", (0, 1, 2, 3), gaugeA([(1, 2), (0, 3)]), Q_both)]
    for label, doubled, turn, Q in cases:
        for mm in (1, 2):
            rows = []
            for p in (5, 7):
                if len(doubled) == 4 and p == 7 and mm == 2:
                    continue
                pat, fld = second_order_count(doubled, turn, mm, p, chunk=600 if len(doubled) < 4 else 60)
                rows.append((p, pat, torus(Q(mm), p)))
            ok = all(r[1] == r[2] for r in rows)
            print(f"   {label}, m = {mm}: {'equal' if ok else 'MISMATCH'}  {rows}", flush=True)

    print("\nB4. exact check at whole-number points: the condition for a nonzero even psi is a power of the equation")
    m_ = 3
    u = lambda v: v + 1 / Fraction(v)
    pts = [(2, 3, 5, 7), (3, 7, 2, 5), (5, 2, 11, 3)]
    cm = m_ * m_ + 4
    checks = [("no field, cell 2 x 2 in plane 1-2", (1, 2), no_turns,
               lambda x0, X1, X2, x3: ((u(x0) - u(x3) + cm) ** 2 - 4 - u(X1) - u(X2)) ** 2 - 4 * (u(X1) + 2) * (u(X2) + 2)),
              ("flux in plane 1-2", (1, 2), gaugeA([(1, 2)]), lambda x0, X1, X2, x3: (u(x0) - u(x3) + cm) ** 2 - 8 - u(X1) - u(X2)),
              ("flux in plane 1-2, other turns", (1, 2), gaugeB([(1, 2)]), lambda x0, X1, X2, x3: (u(x0) - u(x3) + cm) ** 2 - 8 - u(X1) - u(X2)),
              ("flux in plane 0-3", (0, 3), gaugeA([(0, 3)]), lambda X0, x1, x2, X3: (u(x1) + u(x2) - cm) ** 2 - u(X0) - u(X3)),
              ("flux in planes 1-2 and 0-3", (0, 1, 2, 3), gaugeA([(1, 2), (0, 3)]),
               lambda X0, X1, X2, X3: ((8 + u(X1) + u(X2)) - (u(X0) + u(X3))) ** 2 - 2 * cm ** 2 * (8 + u(X1) + u(X2) + u(X0) + u(X3)) + cm ** 4)]
    for label, doubled, turn, Q in checks:
        r = exact_power(doubled, turn, m_, Q, pts[:2] if len(doubled) == 4 else pts)
        print(f"   {label}, m = {m_}: the condition equals (equation)^{r}" if r else f"   {label}: NOT a power of the equation", flush=True)


if __name__ == "__main__":
    main()
