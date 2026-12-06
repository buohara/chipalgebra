"""The W's self-interaction on the mesh: a W moving through a W field.

The W carries weak charge, so a background W field turns it. A doublet is turned by the rotor
R = (1 + B)/sqrt 2 itself; the W, a bivector, is turned by w -> R w R~, a rotation of 3D vectors
(the so(3) form). For the quarter-turn field of su2_mesh.py these rotations are quarter turns about
the three axes: arrays of 0 and +-1, so the equations have whole-number coefficients with no sqrt 2.

A. With ga.py on the 4D mesh (turns on directions 1, 2, 3): blocks of nabla^2.
   vertex block  = hopping - 8, hopping = diag(u1, u2, u3) + u4 + cross-product array of (d1, d2, d3)
   edge block    : fourth-direction edges obey the vertex equation; space edges (9 x 9) carry the
                   extra term from the flux of the background (flux of a flux is not zero).
B. The vector field's equation, s = M - u4:
       (s - u1)(s - u2)(s - u3) + sum_a (s - u_a)(u_a^2 - 4) = 0
   against the doublet's  (s - u1 - u2 - u3)^2 + u1^2 + u2^2 + u3^2 = 12  in the same background.
C. Counts modulo p in two directions. The count splits into four sums over the cubic curve in
   (u1, u2): the curve itself (an elliptic curve; conductor from PARI) and three twisted sums.
D. One loop with the self-interaction: average of log det over waves for W fluctuations
   (space edges, fourth-direction edges) and the vertex (ghost) field, at M_W^2 = 10, against no background.
"""
import numpy as np
import sympy as sp

import ga
from mesh4d import chi_table, primes


def rot(a):
    M = sp.zeros(3)
    b, c = (a + 1) % 3, (a + 2) % 3
    M[a, a] = 1
    M[c, b] = 1
    M[b, c] = -1
    return M


print("A. blocks of nabla^2 with vector turns")
qi = sp.Matrix([[sp.I, 0], [0, -sp.I]]); qj = sp.Matrix([[0, 1], [-1, 0]]); qk = qi * qj
R = (sp.eye(2) + qi) / sp.sqrt(2)
ad = sp.Matrix(3, 3, lambda r, c: sp.simplify(-((R * [qi, qj, qk][c] * R.inv()) * [qi, qj, qk][r]).trace() / 2))
print("   w -> R w R~ for R = (1 + i)/sqrt 2 is a quarter turn about axis 1:", ad == rot(0))
X = sp.symbols("X1:5")
s = sp.symbols("s")
D2 = ga.nabla(4, X, turns=[rot(0), rot(1), rot(2), sp.eye(3)]) ** 2
idx = lambda cells: [3 * a + t for a in cells for t in range(3)]
g1 = [1, 2, 4, 8]
V = sp.simplify(D2.extract(idx([0]), idx([0])))
u = [x + 1 / x for x in X]
d = [x - 1 / x for x in X]
cross = sp.Matrix([[0, -d[2], d[1]], [d[2], 0, -d[0]], [-d[1], d[0], 0]])
hop = sp.diag(u[0], u[1], u[2]) + u[3] * sp.eye(3) + cross
print("   vertex block = hopping - 8:", sp.simplify(V - (hop - 8 * sp.eye(3))) == sp.zeros(3))
E = sp.simplify(D2.extract(idx(g1), idx(g1)))
print("   fourth-direction edges decouple and obey the vertex equation:",
      E.extract(list(range(9, 12)), list(range(9))) == sp.zeros(3, 9) and sp.simplify(E.extract(list(range(9, 12)), list(range(9, 12))) - V) == sp.zeros(3))
E9 = E.extract(list(range(9)), list(range(9)))
free = sp.kronecker_product(sp.eye(3), V)
print("   space-edge block differs from three copies of the vertex block (the flux term):", sp.simplify(E9 - free) != sp.zeros(9))

print("B. the vector field's equation")
P0 = (s - u[0]) * (s - u[1]) * (s - u[2]) + sum((s - u[a]) * (u[a] ** 2 - 4) for a in range(3))
K0 = s * sp.eye(3) - (sp.diag(u[0], u[1], u[2]) + cross)
print("   det(s - hopping) = prod (s - u_a) + sum (s - u_a)(u_a^2 - 4):", sp.simplify(K0.det() - P0) == 0)

print("C. two directions, modulo p:  s (s-u1)(s-u2) + (s-u1)(u1^2-4) + (s-u2)(u2^2-4) = 0")
try:
    import cypari
    pari = cypari.pari
except ImportError:
    pari = None


def pieces(p, sv):
    ch = chi_table(p)
    uu = np.arange(p)
    U1, U2 = np.meshgrid(uu, uu, indexing="ij")
    on = ((sv * (sv - U1) * (sv - U2) + (sv - U1) * (U1 * U1 - 4) + (sv - U2) * (U2 * U2 - 4)) % p) == 0
    g = ch[(uu * uu - 4) % p]
    return int(on.sum()), int((on * g[U1]).sum()), int((on * g[U2]).sum()), int((on * g[U1] * g[U2]).sum())


P = primes(7, 48)
for sv in (4, 5, 6):
    rows = [pieces(p, sv) for p in P]
    line = f"   s = {sv}: N_p = {[sum(r) for r in rows]}"
    if pari:
        pari(f"E=ellinit(ellfromeqn({sv}*({sv}-x)*({sv}-y)+({sv}-x)*(x^2-4)+({sv}-y)*(y^2-4)))")
        cond = int(pari("ellglobalred(E)[1]"))
        diffs = sorted(set((p - r[0]) - int(pari(f"ellap(E,{p})")) for p, r in zip(P, rows)))
        line += f";  the cubic is an elliptic curve of conductor {cond}; p - (points on it) - a_p takes values {diffs}"
    print(line)
    print(f"          twisted sums (p = 7..23): by u1 {[r[1] for r in rows[:6]]}, by u2 {[r[2] for r in rows[:6]]}, by both {[r[3] for r in rows[:6]]}")

print("D. one loop, M_W^2 = 10 (M = 18): average of log det over waves, per site")
n = 14
th = (np.arange(n) + 0.5) * 2 * np.pi / n
grid = np.stack(np.meshgrid(th, th, th, th, indexing="ij"), -1).reshape(-1, 4)
Xv = np.exp(1j * grid)
def avg_logdet(Mx, size):
    fs = [[sp.lambdify(X, Mx[i, j], "numpy") for j in range(size)] for i in range(size)]
    arr = np.empty((len(Xv), size, size), dtype=complex)
    for i in range(size):
        for j in range(size):
            arr[:, i, j] = fs[i][j](*Xv.T)
    K = 10.0 * np.eye(size) - arr
    return float(np.mean(np.linalg.slogdet(K)[1]))


lv, le = avg_logdet(V, 3), avg_logdet(E9, 9)
cs = 2 * np.cos(th)
two = (cs[:, None] + cs[None, :]).reshape(-1)
free4 = np.mean(np.log(18 - two[:, None] - two[None, :]))
print(f"   vertex (ghost) field, 3 parts:   {lv:.6f}   (no background: {3 * free4:.6f})")
print(f"   space edges, 9 parts:            {le:.6f}   (no background: {9 * free4:.6f})")
print(f"   W fluctuations, (space edges + fourth-direction edges)/2 - vertex: {0.5 * (le + lv) - lv:.6f}   (no background: {0.5 * 12 * free4 - 3 * free4:.6f})")
