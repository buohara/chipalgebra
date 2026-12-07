"""Right multiplication on the mesh as a half-step slide.

A cell with mask a at site n has its centre at n + a/2. Right multiplication by e_j moves it half a step along j:
    j not in a:  a -> a + j at the same site          (vertex -> edge ahead, ...)
    j in a:      a -> a - j at the next site along j  (edge -> vertex at its far end, ...)
with the sign of the algebra product (cell) e_j. On a pattern (factor x_j per step) the slide S_j is the array of
right multiplication by e_j with the entries that cross to the next site weighted by x_j.

Checks (symbolic, 4D, signature + - - -):
  1. S_j commutes with nabla (interior + boundary sums)
  2. S_i S_j = - S_j S_i (i != j),  S_j^2 = sigma_j / x_j
  3. Hestenes' equation with slides, uncharged: nabla psi S(I sigma3) = m S(gamma0) psi on even psi.
     Its determinant against the plain mass equation.
"""
import itertools

import sympy as sp

from meshga import Mesh


def nabla(mesh, X):
    N = sp.zeros(mesh.size)
    for i in range(mesh.n):
        N += sp.Matrix(mesh.interior(i)) * (X[i] - 1) + sp.Matrix(mesh.boundary(i)) * (1 - 1 / X[i])
    return N


def slide(mesh, j, X):
    R = sp.Matrix(mesh.right({1 << j: 1}))
    for c in range(mesh.size):                 # column c = cell slid from
        if c >> j & 1:                         # j in the cell: lands at the next site
            R[:, c] = R[:, c] / X[j]      # the value arrives from the site behind
    return R


def slide_of(mesh, mv, X):
    """the slide for a multivector: product of single slides, in the order of the basis k-vector"""
    out = sp.zeros(mesh.size)
    for a, v in mv.items():
        S = sp.eye(mesh.size)
        for j in range(mesh.n):
            if a >> j & 1:
                S = S * slide(mesh, j, X)      # psi e_j1 e_j2 ...: first slide applied first
        out += v * S
    return out


if __name__ == "__main__":
    me = Mesh(4, time=(1, 2, 3))               # sig + - - -
    X = sp.symbols("x0:4")
    N = nabla(me, X)
    S = [slide(me, j, X) for j in range(4)]
    print("1. S_j nabla = nabla S_j:", [sp.simplify(S[j] * N - N * S[j]) == sp.zeros(16) for j in range(4)])
    print("   S_j nabla = -nabla S_j:", [sp.simplify(S[j] * N + N * S[j]) == sp.zeros(16) for j in range(4)])
    print("2. S_i S_j = -S_j S_i:", all(sp.simplify(S[i] * S[j] + S[j] * S[i]) == sp.zeros(16)
                                        for i, j in itertools.combinations(range(4), 2)))
    print("   S_j^2 = sigma_j / x_j:", [sp.simplify(S[j] ** 2 - me.sig[j] / X[j] * sp.eye(16)) == sp.zeros(16) for j in range(4)])

    # 3. Hestenes, uncharged: K psi = nabla S(I sigma3) psi - m S(gamma0) psi, psi even, K psi odd
    m = sp.symbols("m")
    I = {15: 1}
    Is3 = me.mul(I, me.mul({8: 1}, {1: 1}))            # I gamma3 gamma0
    print("3. I sigma3 =", me.show(Is3))
    SJ, S0 = slide_of(me, Is3, X), S[0]
    print("   S(I sigma3)^2 =", sp.factor((SJ * SJ)[0, 0]), " (times 1:", sp.simplify(SJ * SJ - (SJ * SJ)[0, 0] * sp.eye(16)) == sp.zeros(16), ")")
    EVEN = [a for a in range(16) if bin(a).count("1") % 2 == 0]
    ODD = [a for a in range(16) if bin(a).count("1") % 2 == 1]
    K = (N * SJ - m * S0).extract(ODD, EVEN)
    u = [X[i] + 1 / X[i] for i in range(4)]
    plain = sum(me.sig[i] * (u[i] - 2) for i in range(4))
    print("   nabla^2 = sum sig_i (u_i - 2) times 1:", sp.simplify(N * N - plain * sp.eye(16)) == sp.zeros(16))
    # squaring: slides commute with nabla, so on solutions nabla^2 S(J)^2 = m^2 S0^2
    J2, S02 = sp.simplify((SJ * SJ)[0, 0]), sp.simplify((S0 * S0)[0, 0])
    pred = plain * J2 - m ** 2 * S02
    print("   predicted equation:", plain, "*", J2, "=", m ** 2 * S02)
    for vals in ((2, 3, 5, 7, 1), (3, 2, 7, 11, 2), (5, 4, 3, 2, 3)):
        pt = dict(zip(list(X) + [m], vals))
        dK = sp.nsimplify(K.subs(pt).det())
        print(f"   at x, m = {vals}: det K / pred^4 =", sp.nsimplify(dK / pred.subs(pt) ** 4))
