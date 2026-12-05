"""Analyse the local operations that commute with the massless DSTA Dirac operator:
which of them preserve the conserved form (antisymmetric in the weights), and what algebra they form."""
import os, sys, io, contextlib, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
with contextlib.redirect_stdout(io.StringIO()):
    import dsta_handedness as H
S, W, n, Gn, R3, shift = H.S, H.W, H.n, H.Gn, H.R3, H.shift
Winv = np.diag(1 / np.diag(W))
adj = lambda X: Winv @ X.T @ W
print("handedness is an isometry of the weights (adjoint = inverse): %.1e" % np.abs(adj(Gn) @ Gn - np.eye(n)).max())

def analyse(label, one_hop):
    _, k, ops = H.symmetry_space(one_hop)
    B = np.array([o.ravel() for o in ops]).T
    proj = lambda M: np.linalg.lstsq(B, M.ravel(), rcond=None)
    # is the set closed under the adjoint?
    closed = all(np.linalg.norm(adj(o).ravel() - B @ proj(adj(o))[0]) < 1e-8 * np.linalg.norm(o) for o in ops)
    # antisymmetric and symmetric parts
    anti = [0.5 * (o - adj(o)) for o in ops]; sym = [0.5 * (o + adj(o)) for o in ops]
    ra = np.linalg.matrix_rank(np.array([a.ravel() for a in anti]), tol=1e-8)
    rs = np.linalg.matrix_rank(np.array([a.ravel() for a in sym]), tol=1e-8)
    print("\n%s: %d operations; closed under adjoint: %s; form-preserving generators: %d; symmetric ones: %d" % (label, k, closed, ra, rs))
    # orthonormal basis of the antisymmetric ones, then all commutators
    U, s, _ = np.linalg.svd(np.array([a.ravel() for a in anti]).T, full_matrices=False)
    gens = [U[:, j].reshape(n, n) for j in range(ra)]
    cmax = max(np.abs(a @ b - b @ a).max() / (np.abs(a).max() * np.abs(b).max()) for a in gens for b in gens)
    print("   largest commutator between two form-preserving generators (0 means they all commute): %.2e" % cmax)
    # joint structure: are they all functions of a few commuting things? eigenvalues of a random combination
    rng = np.random.default_rng(0)
    X = sum(rng.normal() * g for g in gens)
    ev = np.linalg.eigvals(X)
    print("   a random combination has eigenvalues with real part up to %.1e (purely imaginary = rotation-like)" % np.abs(ev.real).max())
    return ops, gens

ops, gens = analyse("each cell with its own partners", False)
# describe the operations beyond the six named ones: where do they act?
named = [np.eye(n), R3, Gn, Gn @ np.linalg.inv(shift), Gn @ R3, Gn @ R3 @ np.linalg.inv(shift)]
half, Nz, nV, nE = H.half, H.Nz, H.nV, H.nE
vmask = np.zeros(n, bool)
for g in (0, 1):
    vmask[g * half: g * half + 2 * nV * Nz] = True
Pv = np.diag(vmask.astype(float)); Pe = np.eye(n) - Pv
print("   operator maps vertex pieces to vertex pieces only through the z links: checking 'vertex-only' and 'edge-only' versions of the named operations")
B = np.array([o.ravel() for o in ops]).T
cnt = 0; cand = []
for nm in named:
    for Pm in (Pv, Pe):
        M = Pm @ nm @ Pm
        cand.append(M)
        cnt += np.linalg.norm(M.ravel() - B @ np.linalg.lstsq(B, M.ravel(), rcond=None)[0]) < 1e-8 * np.linalg.norm(M)
print("   of those 12 restricted operations, in the commuting set: %d; they span %d dimensions" % (cnt, np.linalg.matrix_rank(np.array([c.ravel() for c in cand]), tol=1e-8)))
print("   does the vertex-only identity commute with the operator? %.1e" % (np.abs(Pv @ S - S @ Pv).max() / np.abs(S).max()))

ops1, gens1 = analyse("plus one step between a vertex and its edges", True)
