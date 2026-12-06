"""Two readings of mass, tested.

2b. Mass as a hidden direction. The plane with mass, x + 1/x + y + 1/y = 4 + m^2, is the massless 3D
    mesh with the third step frozen at x3 + 1/x3 = 2 - m^2. For m^2 = 1, 2, 3, 4 the hidden direction
    closes into a loop of 6, 4, 3, 2 sites. Are those masses special? Conductor and bad primes of the
    curve for m^2 = 1 .. 12.

3c. Mass as a tie to the dual mesh, on the triangular mesh (dual: honeycomb). Per site: 1 vertex,
    3 edges, 2 triangles; the dual has 2 vertices, 3 edges, 1 hexagon. D = d - d* on each mesh, with
    d* the adjoint for cell weights (dual size / size). Two ways to add mass:
       plain:   (D + m) on the triangular mesh alone           -> det on 6 parts per site
       tied:    (D + m J) on mesh + dual, J swapping each cell with its dual partner -> 12 parts
    If J anticommutes with D and J^2 = -1, tied = plain squared (no new equation).
"""
import itertools

import numpy as np
import sympy as sp

import cypari

pari = cypari.pari

print("2b. plane, x + 1/x + y + 1/y = 4 + m^2: is the curve simpler when the hidden direction loops?")
for m2 in range(1, 13):
    c = 4 + m2
    pari(f"E=ellinit(ellfromeqn(x^2*y + y + x*y^2 + x - {c}*x*y))")
    N = int(pari("ellglobalred(E)[1]"))
    bad = [int(q) for q in pari(f"factor({N})[,1]~")]
    loop = {1: 6, 2: 4, 3: 3, 4: 2}.get(m2, "-")
    print(f"   m^2 = {m2:2d}  loop {str(loop):>2s}   conductor {N:6d} = {pari(f'factor({N})')}   bad primes {bad}")

print("3c. triangular mesh: mass plain, or tying each cell to its dual partner")
X, Y, m = sp.symbols("X Y m")
d0 = sp.Matrix([[X - 1], [Y - 1], [Y / X - 1]])                      # vertex -> edges a1, a2, a2 - a1
d1 = sp.Matrix([[1, -1, X], [-Y, X, -X]])                            # edges -> up, down triangles
print("   d1 d0 = 0:", sp.simplify(d1 * d0) == sp.zeros(2, 1))
dag = lambda A: A.T.subs({X: 1 / X, Y: 1 / Y}, simultaneous=True)


def complex_D(e0, e1, w):
    """D = d - d* on parts (0-cells, 1-cells, 2-cells), cell weights w = (w0, w1, w2)"""
    n0, n1, n2 = e0.shape[1], e0.shape[0], e1.shape[0]
    W = sp.diag(*([w[0]] * n0 + [w[1]] * n1 + [w[2]] * n2))
    d = sp.zeros(n0 + n1 + n2)
    d[n0:n0 + n1, :n0] = e0
    d[n0 + n1:, n0:n0 + n1] = e1
    return d - W.inv() * dag(d) * W, (n0, n1, n2)


s3 = sp.sqrt(3)
for label, w in (("unit weights", (1, 1, 1)), ("true sizes", (s3 / 2, 1 / s3, 4 / s3))):
    Dp, (a, b, c_) = complex_D(d0, d1, w)
    Dd, _ = complex_D(dag(d1), dag(d0), tuple(1 / t for t in reversed(w)))
    Lap0 = sp.simplify(-(Dp * Dp)[0, 0])
    plain = sp.factor(sp.simplify((Dp + m * sp.eye(6)).det()))
    print(f"   {label}: vertex part of -D^2 = {sp.factor(Lap0)}")
    print(f"      plain: det(D + m) = {plain}")
    # J: primal k-cell i <-> dual (2-k)-cell i, signs searched so that J^2 = -1 and J D = -D J
    best = None
    rng = np.random.default_rng(0)
    pt = {X: complex(np.exp(1j * 0.7)), Y: complex(np.exp(1j * 1.9))}
    Dn = np.array(sp.diag(Dp, Dd).subs(pt).evalf(), dtype=complex)
    for sg in itertools.product((1, -1), repeat=3):
        J = np.zeros((12, 12))
        pairs = [((0,), (11,)), ((1, 2, 3), (8, 9, 10)), ((4, 5), (6, 7))]   # vertex-hexagon, edge-edge, triangle-dual vertex
        for k, (prim, dual) in enumerate(pairs):
            for pi_, di in zip(prim, dual):
                J[di, pi_] = sg[k]
                J[pi_, di] = -sg[k]
        if not np.allclose(J @ J, -np.eye(12)):
            continue
        err = np.abs(J @ Dn + Dn @ J).max()
        if best is None or err < best[0]:
            best = (err, sg, J)
    err, sg, J = best
    print(f"      tied: best signs {sg}, largest entry of J D + D J = {err:.3g}  (0 means tied = plain, nothing new)")
    if err > 1e-9:
        Js = sp.Matrix(J.astype(int))
        tied = sp.factor(sp.simplify((sp.diag(Dp, Dd) + m * Js).det()))
        print(f"      tied: det(D + m J) = {tied}")
