"""Where the pieces go, derived from grade, and what the derivative then is.
Rule from the multivector: the grade-k part of a field is a k-dimensional oriented quantity, so it sits on
k-dimensional cells (grade 0: vertices, 1: edges, 2: faces, 3: volumes, 4: 4-cells).
The derivative raises or lowers grade by one, so it only ever connects a cell to the cells on its boundary
or the cells it bounds. Make a graph: one node per cell of every dimension, one link per (cell, boundary cell)
pair, carrying the orientation sign +1 or -1. Then:
  (a) the geometric derivative (d + its transpose) is exactly 'hop along a link, multiply by its sign';
  (b) 'boundary of a boundary is zero' is exactly: around every smallest loop of that graph (a cell, two
      cells between, and a cell two dimensions up) the four signs multiply to -1;
  (c) its square is the ordinary mesh Laplacian on every grade at once."""
import numpy as np, itertools, sys
rng = np.random.default_rng(0)

def cubic_complex(N, dim):
    """Periodic cubic mesh. A cell = (corner position, set of directions it extends along)."""
    cells = [(pos, dirs) for k in range(dim + 1) for dirs in itertools.combinations(range(dim), k)
             for pos in itertools.product(range(N), repeat=dim)]
    idx = {c: i for i, c in enumerate(cells)}
    D = np.zeros((len(cells), len(cells)))
    for (pos, dirs) in cells:
        for a in range(dim):
            if a in dirs: continue
            up = tuple(sorted(dirs + (a,)))
            sign = (-1) ** sum(1 for b in dirs if b < a)        # orientation sign of adding direction a
            lo = idx[(pos, dirs)]
            # the bigger cell at the same corner has this cell as its near side (-) ; the one a step back has it as far side (+)
            back = tuple((p - (1 if i == a else 0)) % N for i, p in enumerate(pos))
            D[idx[(pos, up)], lo] += -sign
            D[idx[(back, up)], lo] += sign
    D = D + D.T
    grade = np.array([len(c[1]) for c in cells])
    return cells, grade, D

def diamonds(grade, D):
    """All smallest loops: lower cell a, upper cell c two grades up, and the cells b between them."""
    n = len(grade); out = []
    nb = [np.nonzero(D[i])[0] for i in range(n)]
    for a in range(n):
        ups = [b for b in nb[a] if grade[b] == grade[a] + 1]
        seen = {}
        for b in ups:
            for c in nb[b]:
                if grade[c] == grade[a] + 2: seen.setdefault(c, []).append(b)
        for c, bs in seen.items():
            out.append((a, bs, c))
    return out

for dim, N in ((2, 4), (3, 3), (4, 3)):
    cells, grade, D = cubic_complex(N, dim)
    dm = diamonds(grade, D)
    two = all(len(bs) == 2 for _, bs, _ in dm)
    prod = set(int(round(D[a, bs[0]] * D[bs[0], c] * D[c, bs[1]] * D[bs[1], a])) for a, bs, c in dm)
    L = D @ D
    offgrade = max((abs(L[i, j]) for i in range(len(cells)) for j in np.nonzero(L[i])[0] if grade[i] != grade[j]), default=0.0)
    ev = np.sort(np.linalg.eigvalsh(L))
    k = 2 * np.pi * np.arange(N) / N
    lap = np.sort(np.array([sum(2 - 2 * np.cos(q) for q in ks) for ks in itertools.product(k, repeat=dim)]))
    expect = np.sort(np.repeat(lap, 2 ** dim))
    print("%dD cubic mesh: %d cells; smallest loops: %d, each with exactly two middle cells: %s, sign product around each: %s;"
          % (dim, len(cells), len(dm), two, prod))
    print("    derivative squared mixes grades: %.1e;  its spectrum = mesh Laplacian repeated %d times: %.1e" % (offgrade, 2 ** dim, np.abs(ev - expect).max()))

# the same on an irregular triangle mesh (the DSTA jittered mesh), with plain +-1 incidence
sys.path.insert(0, "/home/ben/Documents/resuem/dsta/code")
from dirac_primal_dual import hex_torus, mesh_ops
P, tris, Lx, Ly = hex_torus(6, 8, 0.1)
G, elen, dual, vstar = mesh_ops(P, tris, Lx, Ly)
nE, nV = G.shape
edge_of = {}
for e in range(nE):
    u = int(np.nonzero(G[e] < 0)[0][0]); v = int(np.nonzero(G[e] > 0)[0][0]); edge_of[(u, v)] = (e, 1); edge_of[(v, u)] = (e, -1)
C = np.zeros((len(tris), nE))
for t, (a, b, c) in enumerate(tris):
    for u, v in ((a, b), (b, c), (c, a)):
        e, s = edge_of[(u, v)]; C[t, e] = s
n = nV + nE + len(tris)
D = np.zeros((n, n)); D[nV:nV + nE, :nV] = G; D[nV + nE:, nV:nV + nE] = C; D = D + D.T
grade = np.r_[np.zeros(nV, int), np.ones(nE, int), 2 * np.ones(len(tris), int)]
dm = diamonds(grade, D)
prod = set(int(round(D[a, bs[0]] * D[bs[0], c] * D[c, bs[1]] * D[bs[1], a])) for a, bs, c in dm)
print("irregular triangle mesh (%d vertices, %d edges, %d triangles): smallest loops %d, two middle cells each: %s, sign products: %s"
      % (nV, nE, len(tris), len(dm), all(len(bs) == 2 for _, bs, _ in dm), prod))
