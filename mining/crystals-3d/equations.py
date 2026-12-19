"""Tasks 1 and 2: the hopping equations of the four space nets, the maps between them, and the special values.

Cells. The nets pcu (simple cubic), bcu (body-centred cubic), fcu (face-centred cubic) and dia (diamond) are read
from the RCSR file. Each has one kind of vertex and one kind of edge. The edge given in the file is moved by the
point group of the vertex (the 48 operations of the cube; for dia the 24 that keep the tetrahedron), which gives
the neighbours. The number of neighbours is checked against the number RCSR states (6, 8, 12, 4).

Equation. The field sits on the vertices and a hop is a sum over the edges at a vertex. A wave multiplies the
field by X, Y, Z for a step along the three primitive directions, so the sum over neighbours becomes a Laurent
polynomial tau(X, Y, Z), and the wave has energy E = tau. For dia there are two vertices in the cell and the hop
is a 2 x 2 array with f = 1 + X + Y + Z off the diagonal, so E^2 = f(X, Y, Z) f(1/X, 1/Y, 1/Z).

Checks before counting: the uniform wave X = Y = Z = 1 has E = number of neighbours; the forms in the half steps
x, y, z along the cube axes; E^2 - 4 of dia is tau of fcu.

Special values. The values of t at which t - tau = 0 has a singular point on the torus are the critical values
of tau (over the complex numbers). They are found by elimination, and compared with the band on real waves:
edges from a grid, saddle energies from the critical points with the signs of the second derivatives.

Run:  python3 mining/crystals-3d/equations.py        (about 5 seconds)
"""
import itertools
import json
import os
import sys

import numpy as np
import sympy as sp
from scipy import optimize

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HERE = os.path.dirname(os.path.abspath(__file__))
CGD = os.path.join(ROOT, "data", "rcsr", "RCSRnets-2019-06-01.cgd")
X, Y, Z, x, y, z, E, t = sp.symbols("X Y Z x y z E t")

# primitive steps of the three cubic lattices, in units of the cube edge
PRIMITIVE = {
    "pcu": [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
    "bcu": [(-0.5, 0.5, 0.5), (0.5, -0.5, 0.5), (0.5, 0.5, -0.5)],
    "fcu": [(0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)],
    "dia": [(0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)],
}
NAMES = {"pcu": "simple cubic", "bcu": "body-centred cubic", "fcu": "face-centred cubic", "dia": "diamond"}


def rcsr(name):
    """(stated number of neighbours, edge vector) of a net with one kind of vertex and edge"""
    lines = open(CGD).read().split("\n")
    i = next(k for k, l in enumerate(lines) if l.strip() == f"NAME {name}")
    node = edge = None
    for l in lines[i:i + 12]:
        w = l.split()
        if w[:1] == ["NODE"]:
            node = (int(w[2]), np.array(w[3:6], float))
        if w[:1] == ["EDGE"]:
            edge = np.array(w[4:7], float) - np.array(w[1:4], float)
        if w[:1] == ["END"]:
            break
    return node[0], edge


def cube_group():
    ops = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            M = np.zeros((3, 3))
            for r in range(3):
                M[r, perm[r]] = signs[r]
            ops.append(M)
    return ops


def neighbours(name):
    stated, edge = rcsr(name)
    ops = cube_group()
    if name == "dia":                      # the vertex of diamond has the symmetry of the tetrahedron only:
        ops = [M for M in ops if np.prod(M.sum(axis=1)) > 0]      # the 24 operations that keep the sign of x y z
    out = sorted({tuple(np.round(M @ edge, 6)) for M in ops})
    assert len(out) == stated, (name, len(out), stated)
    return stated, out


def tau_of(name):
    """the sum over neighbours as a Laurent polynomial in the primitive step factors"""
    n, nb = neighbours(name)
    A = np.array(PRIMITIVE[name], float).T
    if name != "dia":
        expr = 0
        for v in nb:
            c = np.linalg.solve(A, np.array(v))
            assert np.allclose(c, np.round(c))
            c = [int(round(k)) for k in c]
            expr += X ** c[0] * Y ** c[1] * Z ** c[2]
        return n, sp.expand(expr)
    # diamond: vertex A at 0, its four neighbours are B vertices; B of the home cell is the first neighbour
    d0 = np.array(nb[0])
    f = 0
    for v in nb:
        c = np.linalg.solve(A, np.array(v) - d0)
        assert np.allclose(c, np.round(c))
        c = [int(round(k)) for k in c]
        f += X ** c[0] * Y ** c[1] * Z ** c[2]
    return n, sp.expand(f)


def critical_values(tau):
    """values of t at which t - tau has a singular point on the torus, by elimination"""
    W = sp.Symbol("W")
    eqs = [sp.numer(sp.together(v * sp.diff(tau, v))) for v in (X, Y, Z)]
    eqs += [sp.numer(sp.together(t - tau)), 1 - W * X * Y * Z]
    G = sp.groebner(eqs, W, X, Y, Z, t, order="lex")
    pols = [g for g in G.exprs if g.free_symbols <= {t}]
    assert pols, "no polynomial in t alone"
    roots = set()
    for g in pols:
        roots |= set(sp.roots(sp.Poly(g, t)).keys())
    return sorted(roots, key=lambda r: float(sp.re(r)))


def band(tau_np, n=96):
    a = (np.arange(n) + 0.5) * 2 * np.pi / n
    A, B, C = np.meshgrid(a, a, a, indexing="ij")
    return tau_np(A, B, C)


def real_critical(expr):
    """critical points of the band on real waves: {energy: set of (number of negative, zero, positive curvatures)}"""
    a, b, c = sp.symbols("a b c", real=True)
    e = sp.simplify(sp.re(sp.expand(expr.subs({X: sp.exp(sp.I * a), Y: sp.exp(sp.I * b), Z: sp.exp(sp.I * c)}, simultaneous=True).rewrite(sp.cos))))
    f = sp.lambdify((a, b, c), e, "numpy")
    g = sp.lambdify((a, b, c), [sp.diff(e, v) for v in (a, b, c)], "numpy")
    h = sp.lambdify((a, b, c), sp.hessian(e, (a, b, c)), "numpy")
    found = {}
    pts = np.linspace(-np.pi, np.pi, 9)
    for a0 in pts:
        for b0 in pts:
            for c0 in pts:
                start = np.array([a0, b0, c0]) + 0.05
                sol, _, ok, _ = optimize.fsolve(lambda v: g(*v), start, fprime=lambda v: np.array(h(*v), float), full_output=True, xtol=1e-13)
                if ok != 1 or np.linalg.norm(g(*sol)) > 1e-9:
                    continue
                ev = np.linalg.eigvalsh(np.array(h(*sol), float))
                sig = (int(np.sum(ev < -1e-6)), int(np.sum(np.abs(ev) <= 1e-6)), int(np.sum(ev > 1e-6)))
                found.setdefault(round(float(f(*sol)), 6) + 0.0, set()).add(sig)
    return f, found


def kind(sigs, edge):
    """what a special value is on real waves, from the signs of the curvatures at its critical waves"""
    if not sigs:
        return "no real wave degenerates here"
    out = "band edge" if edge else "saddle energy"
    if any(zero for _, zero, _ in sigs):
        out += ", reached along lines of waves"
    return out


def main():
    out = {}
    taus = {}
    for name in ("pcu", "bcu", "fcu", "dia"):
        n, tau = tau_of(name)
        taus[name] = tau
        if name == "dia":
            f = tau
            fbar = f.subs({X: 1 / X, Y: 1 / Y, Z: 1 / Z}, simultaneous=True)
            e2 = sp.expand(f * fbar)
            uniform = sp.sqrt(e2.subs({X: 1, Y: 1, Z: 1}))
            print(f"{name} ({NAMES[name]}): neighbours {n}; f = {f}; E^2 = f f* ; uniform wave E = +-{uniform}")
            assert uniform == n
            diff = sp.simplify(e2 - 4 - taus["fcu"])
            print(f"   E^2 - 4 - tau(fcu) = {diff}   (diamond is the fcu family at t = E^2 - 4)")
            assert diff == 0
            out[name] = {"neighbours": n, "f": str(f), "equation": "E^2 = (1 + X + Y + Z)(1 + 1/X + 1/Y + 1/Z)",
                         "uniform wave": f"E = +-{uniform}", "family": "fcu", "map": "t = E^2 - 4"}
            continue
        uniform = tau.subs({X: 1, Y: 1, Z: 1})
        print(f"{name} ({NAMES[name]}): neighbours {n}; tau = {tau}; uniform wave E = {uniform}")
        assert uniform == n
        out[name] = {"neighbours": n, "tau": str(tau), "uniform wave": f"E = {uniform}"}

    # forms in the half steps x, y, z along the cube axes
    u = [v + 1 / v for v in (x, y, z)]
    half = {"bcu": ({X: y * z / x, Y: x * z / y, Z: x * y / z}, u[0] * u[1] * u[2]),
            "fcu": ({X: y * z, Y: x * z, Z: x * y}, u[0] * u[1] + u[1] * u[2] + u[0] * u[2])}
    for name, (sub, form) in half.items():
        d = sp.simplify(taus[name].subs(sub, simultaneous=True) - form)
        print(f"{name} in half steps along the cube axes: tau - form = {d}")
        assert d == 0
    out["bcu"]["half-step form"] = "(x + 1/x)(y + 1/y)(z + 1/z), with X = yz/x, Y = xz/y, Z = xy/z"
    out["fcu"]["half-step form"] = "u1 u2 + u2 u3 + u1 u3 with u = x + 1/x, ..., and X = yz, Y = xz, Z = xy"

    # special values and the band on real waves
    for name in ("pcu", "bcu", "fcu"):
        tau = taus[name]
        crit = critical_values(tau)
        f, real = real_critical(tau)
        g = band(f)
        lo, hi = float(g.min()), float(g.max())
        rows = []
        for cv in crit:
            cvf = float(cv)
            sigs = real.get(round(cvf, 6) + 0.0, set())
            edge = abs(cvf - lo) < 1e-2 or abs(cvf - hi) < 1e-2
            rows.append({"t": str(cv), "on real waves": kind(sigs, edge)})
        direct = sorted(real)
        print(f"{name}: special values {[str(c) for c in crit]}; band on the grid [{lo:.4f}, {hi:.4f}]; "
              f"energies of critical points on real waves {direct}")
        for r in rows:
            print("    t =", r["t"], ":", r["on real waves"])
        out[name]["special values"] = rows
        out[name]["band from the grid"] = [round(lo, 3), round(hi, 3)]
        out[name]["critical energies on real waves"] = direct
        out[name]["agree"] = sorted(float(c) for c in crit) == direct
    # diamond: E = +-sqrt(t + 4)
    dia_special = sorted({s * sp.sqrt(sp.nsimplify(r["t"]) + 4) for r in out["fcu"]["special values"] for s in (1, -1)}, key=float)
    a = (np.arange(96) + 0.5) * 2 * np.pi / 96
    A, B, C = np.meshgrid(a, a, a, indexing="ij")
    absf = np.abs(1 + np.exp(1j * A) + np.exp(1j * B) + np.exp(1j * C))
    print(f"dia: special energies {[str(s) for s in dia_special]}; |E| on the grid runs over [{absf.min():.4f}, {absf.max():.4f}]")
    out["dia"]["special values"] = [str(s) for s in dia_special]
    out["dia"]["band from the grid"] = [round(float(absf.min()), 3), round(float(absf.max()), 3)]
    json.dump(out, open(os.path.join(HERE, "equations.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
