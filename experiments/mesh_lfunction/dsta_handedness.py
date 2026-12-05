"""Tests on the DSTA Dirac operator (imported read-only from ~/Documents/resuem/dsta/code), massless,
on a jittered periodic prism mesh.
 1. Handedness (right multiplication by sigma_3) as a map between the pieces on z-levels and the
    pieces on z-intervals, same xy cell. Does it commute with the operator? What is its square?
 2. Do the extra modes carry one hand or both?
 3. Which local operations commute with the operator (the symmetries the mesh actually supports)?"""
import sys, numpy as np, scipy.sparse as sp, time
sys.path.insert(0, "/home/ben/Documents/resuem/dsta/code")
from dirac_3p1 import build
np.set_printoptions(linewidth=200, precision=4, suppress=True)

nx, ny, Nz = 4, 4, 3
d = build(nx, ny, Nz, 1.0, 0.0, jitter=0.1)
S, Wt, nV, nE, hz = d["S"], d["Wt"], d["nV"], d["nE"], d["hz"]
n2 = 2 * nV + 2 * nE; half = n2 * Nz; n = 2 * half
W = np.diag(Wt)
rel = lambda A, B: np.abs(A - B).max() / max(np.abs(A).max(), np.abs(B).max(), 1e-300)
comm = lambda X: np.abs(X @ S - S @ X).max() / (np.abs(X).max() * np.abs(S).max())
print("mesh: %d xy vertices, %d xy edges, %d z layers, %d unknowns, jitter 0.1" % (nV, nE, Nz, n))
print("operator antisymmetric in the weights: %.1e" % rel(W @ S, -(W @ S).T))

# ---- 1. handedness
I2, Iz = np.eye(n2), np.eye(Nz)
T = np.roll(np.eye(Nz), 1, axis=1)                         # (T f)_k = f_{k+1}
Z = np.zeros((half, half))
best = None
for name, X in (("T", T), ("T^-1", T.T), ("1", Iz)):
    Gam = np.block([[Z, np.kron(I2, X) / hz**2], [np.kron(I2, Iz), Z]])
    c = comm(Gam)
    print("1. handedness candidate, intervals->levels using %-4s: commutator with the operator = %.1e" % (name, c))
    if best is None or c < best[0]: best = (c, name, Gam, X)
_, name, Gam, X = best
G2 = Gam @ Gam * hz**2
shift = np.kron(np.eye(2), np.kron(I2, X))
print("   handedness squared (rescaled by hz^2) equals a shift by one z layer: %.1e;  equals identity: %.1e" % (rel(G2, shift), rel(G2, np.eye(n))))
Gn = Gam * hz                                              # normalised: Gn^2 = one-layer shift
print("   symmetric in the weights (like a boost, not a rotation): %.1e" % rel(W @ Gn, (W @ Gn).T))

# ---- electromagnetic phase: the paper's quarter turn J with the sign pattern that makes it commute
J = d["J"]
E = np.diag(np.r_[np.ones(2 * nV), -np.ones(2 * nE)])
R3 = None
for s in (1, -1):
    cand = J @ np.block([[np.kron(E, Iz), Z], [Z, s * np.kron(E, Iz)]])
    if comm(cand) < 1e-10: R3 = cand
print("   phase rotation R3 (right mult. by I sigma_3): commutes %.1e, squares to -1: %.1e, antisymmetric in weights: %.1e, commutes with handedness: %.1e"
      % (comm(R3), rel(R3 @ R3, -np.eye(n)), rel(W @ R3, -(W @ R3).T), np.abs(R3 @ Gn - Gn @ R3).max()))
RI = Gn @ R3
print("   product (right mult. by I): commutes %.1e, antisymmetric in weights: %.1e" % (comm(RI), rel(W @ RI, -(W @ RI).T)))

# ---- 2. extra modes: edge pieces that the xy sums never reach
from dirac_primal_dual import hex_torus, mesh_ops, dirac_operator
P, tris, Lx, Ly = hex_torus(nx, ny, 0.1, 0)
G, elen, dual, vstar = mesh_ops(P, tris, Lx, Ly)
_, Wt2, Dw, Dh, Jw, Jh = dirac_operator(G, elen, dual, vstar, 1.0)
u, s, vt = np.linalg.svd(Dw)                                # Dw: edge pieces -> vertex pieces
null = vt[np.sum(s > 1e-9 * s[0]):].T                       # edge fields the xy sums send to zero
Pex2 = np.zeros((n2, n2)); Pex2[2 * nV:, 2 * nV:] = null @ np.linalg.pinv(null)
Pex = np.kron(np.eye(2), np.kron(Pex2, Iz))
print("2. extra modes: %d per z slot per group; the extra set is carried into itself by the operator: %.1e, and by handedness: %.1e"
      % (null.shape[1], np.abs((np.eye(n) - Pex) @ S @ Pex).max() / np.abs(S).max(), np.abs((np.eye(n) - Pex) @ Gn @ Pex).max()))
ev = np.linalg.eigvals(Pex @ Gn @ Pex)
ev = ev[np.abs(ev) > 1e-8]
print("   handedness eigenvalues inside the extra set: phases", np.unique(np.round(np.angle(ev) / np.pi, 3)), "x pi  (both signs present: both hands)")

# ---- 3. all local operations commuting with the operator
def idx(g, xy, k): return g * half + xy * Nz + k
sites = [("v", v, (v, nV + v)) for v in range(nV)] + [("e", e, (2 * nV + e, 2 * nV + nE + e)) for e in range(nE)]
def candidates(one_hop):
    out = []
    pairs = [(a, a) for a in range(len(sites))]
    if one_hop:
        for e in range(nE):
            for v in np.nonzero(G[e])[0]:
                pairs += [(nV + e, v), (v, nV + e)]
    for (to, fr) in pairs:
        for gt in (0, 1):
            for gf in (0, 1):
                shifts = (0,) if gt == gf else ((0, 1) if gt == 1 else (0, -1))   # same couplings the operator itself uses
                for sh in shifts:
                    for ct in (0, 1):
                        for cf in (0, 1):
                            rows = [idx(gt, sites[to][2][ct], k) for k in range(Nz)]
                            cols = [idx(gf, sites[fr][2][cf], (k + sh) % Nz) for k in range(Nz)]
                            out.append(sp.csr_matrix((np.ones(Nz), (rows, cols)), shape=(n, n)))
    return out
Ssp = sp.csr_matrix(S)
def symmetry_space(one_hop):
    B = candidates(one_hop)
    cols = [(b @ Ssp - Ssp @ b).reshape(1, -1) for b in B]
    A = sp.vstack(cols).T.tocsr()
    M = (A.T @ A).toarray()
    w, V = np.linalg.eigh(M)
    k = int(np.sum(w < 1e-10 * w[-1]))
    ops = [sum(c * b for c, b in zip(V[:, j], B) if abs(c) > 1e-12).toarray() for j in range(k)]
    return len(B), k, ops
known = {"identity": np.eye(n), "phase R3": R3, "handedness": Gn, "handedness x shift^-1": Gn @ np.linalg.inv(shift),
         "R3 x handedness": RI, "R3 x handedness x shift^-1": RI @ np.linalg.inv(shift)}
def report(label, one_hop, extra_known={}):
    t0 = time.time(); nb, k, ops = symmetry_space(one_hop)
    K = dict(known); K.update(extra_known)
    basis = np.array([o.ravel() for o in ops]).T
    print("3. %s: %d candidate operations, %d independent ones commute with the operator  (%.0fs)" % (label, nb, k, time.time() - t0))
    inside = {nm: np.linalg.norm(m.ravel() - basis @ np.linalg.lstsq(basis, m.ravel(), rcond=None)[0]) / np.linalg.norm(m) < 1e-8 for nm, m in K.items()}
    print("   of the named operations, found in that set:", [nm for nm, ok in inside.items() if ok])
    Kb = np.array([m.ravel() for nm, m in K.items() if inside[nm]]).T
    rank = np.linalg.matrix_rank(Kb, tol=1e-8)
    print("   the named operations span %d of the %d" % (rank, k))
    return ops
if __name__ == "__main__":
    report("each cell with its own partners only", False)
    report("also one step between a vertex and its edges", True, {"the operator itself": S, "R3 x operator": R3 @ S})
