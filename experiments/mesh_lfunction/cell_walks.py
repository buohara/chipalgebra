"""The field on every kind of cell (vertices, edges, faces) of a square mesh, and its walks.

A hop goes from a cell to a cell touching it, one dimension higher (coboundary) or lower (boundary).
nabla = coboundary + boundary is the sum of all hops, and 1/(m + nabla) is a sum over walks of hops.

A. No gauge field. Two hops in the same sense cancel (the boundary of a boundary is zero), so nabla^2
   keeps each kind of cell to itself and is (sum of the four neighbours of the same kind) - 4. For
   an edge the neighbours along it are reached through a vertex and the neighbours beside it through
   a face; turning a corner through the vertex and through the face cancel.
B. Half a unit of flux through every face. Two hops in the same sense no longer cancel: a face is
   reached from its far corner round either side, and the two routes differ by the turn round the
   face. With double steps S2 = X^2 + X^-2 + Y^2 + Y^-2 and M = 4 + m^2:
       field on the vertices only:   M^2 - 4 = S2
       field on all the cells:       M^2 - 8 = S2      (nabla^2 + 4)^2 = 8 + S2
C. Counts modulo p of u + v = c for the values of c that appear, and the free energy of the
   massless field on all cells in half a unit of flux against the L-function of u + v = 8.
   The electron's constraint at M = 2 (first draft) has the same count as u + v = 8.
D. Checks. Systems with p levels on the k-cells of a periodic mesh in d dimensions, checked by the
   boundary sums on the (k-1)-cells and the coboundary sums on the (k+1)-cells. Protected systems:
   the number of ways to choose k of the d directions, one for each kind of k-cell at a site.
"""
import itertools
from math import comb
import numpy as np

L = 8
n = L * L
v = lambda x, y: (x % L) * L + (y % L)
ex = lambda x, y: v(x, y)                 # edge from (x, y) to (x + 1, y)
ey = lambda x, y: n + v(x, y)             # edge from (x, y) to (x, y + 1)


def mesh(u1, u2):
    """Coboundary with a factor u1(x, y) on the edge leaving (x, y) along x, u2 along y.
    Values are carried to the corner (x, y) of each cell before they are added."""
    d0 = np.zeros((2 * n, n)); d1 = np.zeros((n, 2 * n))
    for x in range(L):
        for y in range(L):
            d0[ex(x, y), v(x + 1, y)] += u1(x, y); d0[ex(x, y), v(x, y)] -= 1
            d0[ey(x, y), v(x, y + 1)] += u2(x, y); d0[ey(x, y), v(x, y)] -= 1
            f = v(x, y)
            d1[f, ey(x + 1, y)] += u1(x, y); d1[f, ey(x, y)] -= 1
            d1[f, ex(x, y + 1)] -= u2(x, y); d1[f, ex(x, y)] += 1
    up = np.zeros((4 * n, 4 * n)); up[n:3 * n, :n] = d0; up[3 * n:, n:3 * n] = d1
    return d0, d1, up - up.T


def neighbours(u1, u2):
    S = np.zeros((n, n))
    for x in range(L):
        for y in range(L):
            S[v(x, y), v(x + 1, y)] += u1(x, y); S[v(x + 1, y), v(x, y)] += u1(x, y)
            S[v(x, y), v(x, y + 1)] += u2(x, y); S[v(x, y + 1), v(x, y)] += u2(x, y)
    return S


one = lambda x, y: 1.0
print("A. no gauge field")
d0, d1, nabla = mesh(one, one)
S = neighbours(one, one)
print("   two coboundary hops, vertex to face:", np.abs(d1 @ d0).max())
n2 = nabla @ nabla
blocks = {"vertices": slice(0, n), "x edges": slice(n, 2 * n), "y edges": slice(2 * n, 3 * n), "faces": slice(3 * n, 4 * n)}
for name, b in blocks.items():
    print(f"   nabla^2 on {name:8s} = (neighbours of the same kind) - 4:", np.abs(n2[b, b] - (S - 4 * np.eye(n))).max() < 1e-12)
off = n2.copy()
for b in blocks.values():
    off[b, b] = 0
print("   nabla^2 between different kinds of cell:", np.abs(off).max())
xe, ye = slice(0, n), slice(n, 2 * n)                                    # within the edges
through_vertex = -(d0 @ d0.T)[xe, ye]                                    # x edge <- vertex <- y edge
through_face = -(d1.T @ d1)[xe, ye]                                      # x edge <- face <- y edge
print("   edge turning a corner: through the vertex", through_vertex[v(0, 0), v(0, 0)],
      " through the face", through_face[v(0, 0), v(0, 0)], " sum", np.abs(through_vertex + through_face).max())
m = 3.0
walk_sum = sum(np.linalg.matrix_power(-nabla / m, k) for k in range(400)) / m
print("   1/(m + nabla) = sum over walks of hops, each hop -1/m (m = 3):", np.abs(walk_sum - np.linalg.inv(m * np.eye(4 * n) + nabla)).max() < 1e-12)

print("\nB. half a unit of flux through every face")
sign = lambda x, y: 1.0 if x % 2 == 0 else -1.0
d0, d1, nabla = mesh(one, sign)
SA = neighbours(one, sign)
F = d1 @ d0
print("   two coboundary hops, vertex to face: entries", sorted(set(np.round(np.abs(F[F != 0]), 12))), " one per face:", (np.count_nonzero(F, axis=1) == 1).all())
x, y = 2, 3
print("   the face with corner (2,3) is reached from vertex", divmod(int(np.nonzero(F[v(x, y)])[0][0]), L), "(the far corner)")
# double steps in the same gauge: two steps along y cross no sign change; two along x neither
S2 = np.zeros((n, n))
for x in range(L):
    for y in range(L):
        for dx, dy in ((2, 0), (-2, 0), (0, 2), (0, -2)):
            S2[v(x, y), v(x + dx, y + dy)] += 1
I1, I4 = np.eye(n), np.eye(4 * n)
print("   vertices only: (neighbour sum)^2 = 4 + double steps:", np.abs(SA @ SA - 4 * I1 - S2).max() < 1e-12)
W = nabla @ nabla + 4 * I4
S2all = np.kron(np.eye(4), S2)
print("   all cells: (nabla^2 + 4)^2 = 8 + double steps:", np.abs(W @ W - 8 * I4 - S2all).max() < 1e-12)
ks = 2 * np.pi * np.arange(L) / L
for m2 in (0.0, 1.0):
    M = 4 + m2
    K = m2 * I4 - nabla @ nabla
    waves = sum(np.log(M * M - 8 - 2 * np.cos(2 * a) - 2 * np.cos(2 * b)) for a in ks for b in ks)
    print(f"   m^2 = {m2}: log det (m^2 - nabla^2) = {np.linalg.slogdet(K)[1]:.9f},  sum over waves of log(M^2 - 8 - S2) = {waves:.9f}")
    Kv = M * I1 - SA
    waves = sum(np.log(M * M - 4 - 2 * np.cos(2 * a) - 2 * np.cos(2 * b)) for a in ks for b in ks) / 4
    print(f"            vertices only: log det = {np.linalg.slogdet(Kv)[1]:.9f},  (1/4) sum of log(M^2 - 4 - S2) = {waves:.9f}")

print("\nC. counts modulo p of X + 1/X + Y + 1/Y = c")
def count(p, c):
    inv = [0] + [pow(a, -1, p) for a in range(1, p)]
    return sum((X + inv[X] + Y + inv[Y] - c) % p == 0 for X in range(1, p) for Y in range(1, p))
primes = (7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
print("   p      " + " ".join(f"{p:3d}" for p in primes))
for c in (5, 1, 8, 12):
    print(f"   c = {c:2d} " + " ".join(f"{count(p, c):3d}" for p in primes))

big = [p for p in range(5, 200) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
def count_electron(p):                     # (X - 1)^2 (Y - 1)^2 + 2XY = 0
    return sum(((X - 1) ** 2 * (Y - 1) ** 2 + 2 * X * Y) % p == 0 for X in range(1, p) for Y in range(1, p))
print("   u + v = 1 and u + v = 5 have the same count at every prime from 7 to 199:", all(count(p, 1) == count(p, 5) for p in big if p > 5))
print("   u + v = 8 and the electron at M = 2 have the same count at every prime from 5 to 199:", all(count(p, 8) == count_electron(p) for p in big))
print("   one direction with unit vector squaring to -1, v - u = m^2: same count as u + v = m^2 (X -> -X):",
      all(sum((Y + pow(Y, -1, p) - X - pow(X, -1, p) - 5) % p == 0 for X in range(1, p) for Y in range(1, p)) == count(p, 5) for p in primes))

try:
    import cypari
    import mpmath as mp
    pari = cypari.pari
    pari.set_real_precision(40)
    mp.mp.dps = 34
    # u + v = 8: the curve y^2 = x (x^2 + (k^2/4 - 2) x + 1) with k = 8
    E = pari("ellinit([0, 14, 0, 1, 0])")
    cond = int(pari.ellglobalred(E)[0])
    ap = {p: int(pari.ellap(E, p)) for p in primes}
    print(f"   curve of u + v = 8: conductor {cond};  p - 3 - N_p = a_p at every prime above: {all(p - 3 - count(p, 8) == ap[p] for p in primes)}")
    Ee = pari("ellinit([0, -7, 0, -8, 0])")          # y^2 = x (x + 1)(x - 8): the electron at M = 2 (NOTES.md)
    related = any(pari.ellinit(c[0]).j() == E.j() for c in pari.ellisomat(Ee)[0])
    print(f"   the electron's curve and the curve of u + v = 8 are joined by an isogeny (so the same a_p at every prime): {related}")
    L2 = mp.mpf(str(pari.lfun(pari.lfuncreate(E), 2)))
    # free energy: average over waves of log(8 - 2 cos a - 2 cos b), as a series in closed paths
    f = mp.log(8) - mp.nsum(lambda j: mp.binomial(2 * j, j) ** 2 / (2 * j * mp.mpf(8) ** (2 * j)), [1, mp.inf])
    print(f"   massless, all cells, half flux: average over waves of log(8 - u - v) = {mp.nstr(f, 30)}")
    print(f"   (24 / pi^2) L(2)                                                    = {mp.nstr(24 / mp.pi ** 2 * L2, 30)}")
except ImportError:
    print("   (cypari not installed: the L-value comparison was skipped)")

print("\nD. checks on every kind of cell")
def rank_mod(A, p):
    A = A.copy() % p; r = 0
    for c in range(A.shape[1]):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        A[[r, r + nz[0]]] = A[[r + nz[0], r]]
        A[r, c:] = (A[r, c:] * pow(int(A[r, c]), -1, p)) % p
        below = r + 1 + np.nonzero(A[r + 1:, c])[0]
        A[below, c:] = (A[below, c:] - np.outer(A[below, c], A[r, c:])) % p
        r += 1
        if r == A.shape[0]:
            break
    return r

def torus(dim, size):
    """Signed coboundary between the k-cells and (k+1)-cells of a periodic cubic mesh. A cell is (site, directions)."""
    sites = list(itertools.product(range(size), repeat=dim))
    cells = {k: [(s, ax) for ax in itertools.combinations(range(dim), k) for s in sites] for k in range(dim + 1)}
    index = {k: {c: i for i, c in enumerate(cells[k])} for k in cells}
    shift = lambda s, a: tuple((s[i] + (i == a)) % size for i in range(dim))
    d = {}
    for k in range(dim):
        D = np.zeros((len(cells[k + 1]), len(cells[k])), dtype=np.int64)
        for (s, ax), row in index[k + 1].items():
            for j, a in enumerate(ax):
                rest = tuple(b for b in ax if b != a)
                D[row, index[k][(shift(s, a), rest)]] += (-1) ** j
                D[row, index[k][(s, rest)]] -= (-1) ** j
        d[k] = D
    return d

for dim, size, ps in ((2, 4, (2, 3, 5)), (3, 3, (2, 3, 5)), (4, 3, (2, 3))):
    d = torus(dim, size)
    zero = all(not (d[k + 1] @ d[k]).any() for k in range(dim - 1))
    for p in ps:
        prot = []
        for k in range(dim + 1):
            ncell = d[k].shape[1] if k < dim else d[k - 1].shape[0]
            r_boundary = rank_mod(d[k - 1].T, p) if k > 0 else 0        # checks on the (k-1)-cells
            r_coboundary = rank_mod(d[k], p) if k < dim else 0          # checks on the (k+1)-cells
            prot.append(ncell - r_boundary - r_coboundary)
        print(f"   {dim} dimensions, {size} sites per side, p = {p}: coboundary twice = 0: {zero};  protected on k-cells, k = 0..{dim}: {prot}"
              f"  binomials: {prot == [comb(dim, k) for k in range(dim + 1)]}")
