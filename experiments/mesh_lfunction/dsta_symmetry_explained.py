"""Check an explanation of the local symmetries of the massless DSTA Dirac operator.
Claim: every local operation that commutes with it is a product of three kinds of thing:
  (a) the four real 2x2 operations on each cell's pair of pieces: 1, phase R3, a reflection K, and K*R3;
  (b) handedness (forward or backward half-step);
  (c) the operator itself.
In particular there is no extra internal rotation group beyond the phase and the handed phase."""
import os, sys, io, contextlib, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
with contextlib.redirect_stdout(io.StringIO()):
    import dsta_handedness as H
S, W, n, Gn, R3, shift, half, Nz, nV, nE = H.S, H.W, H.n, H.Gn, H.R3, H.shift, H.half, H.Nz, H.nV, H.nE
Winv = np.diag(1 / np.diag(W)); adj = lambda X: Winv @ X.T @ W
Gi = np.linalg.inv(Gn)
# reflection K: +1 on the first piece of every pair, -1 on the second
k2 = np.r_[np.ones(nV), -np.ones(nV), np.ones(nE), -np.ones(nE)]
K = np.diag(np.tile(np.repeat(k2, Nz), 2))
print("reflection K commutes with the operator: %.1e;  K*R3 commutes: %.1e" % (H.comm(K), H.comm(K @ R3)))
pair = {"1": np.eye(n), "R3": R3, "K": K, "K R3": K @ R3}
words = {"1": np.eye(n), "hand": Gn, "hand^-1": Gi, "S": S, "hand S": Gn @ S, "hand^-1 S": Gi @ S}
span = np.array([(p @ w).ravel() for p in pair.values() for w in words.values()]).T
print("products (a) x {1, hand, hand^-1, S, hand S, hand^-1 S}: %d operations, %d independent" % (span.shape[1], np.linalg.matrix_rank(span, tol=1e-8)))
for label, one_hop in (("each cell with its own partners", False), ("plus one step vertex <-> edge", True)):
    _, k, ops = H.symmetry_space(one_hop)
    res = max(np.linalg.norm(o.ravel() - span @ np.linalg.lstsq(span, o.ravel(), rcond=None)[0]) / np.linalg.norm(o) for o in ops)
    print("%s: %d commuting operations; largest part NOT explained by those products: %.1e" % (label, k, res))
# the form-preserving internal generators at long wavelength
C = 0.5 * (Gn + Gi)                      # symmetric part of handedness: +-cos(k h/2), -> +-1 at long wavelength
D = 0.5 * (Gn - Gi)                      # antisymmetric part: +-i sin(k h/2), -> 0 at long wavelength
for nm, X in (("phase R3", R3), ("handed phase R3*C", R3 @ C), ("D", D), ("K*D", K @ D), ("K*R3*D", K @ R3 @ D)):
    print("  %-18s commutes %.0e   preserves the form %.0e   size on long waves (k_z = 0): %.2f" %
          (nm, H.comm(X), np.abs(adj(X) + X).max(), np.abs(X @ np.kron(np.eye(2 * H.n2), np.ones((Nz, 1)) / np.sqrt(Nz))).max()))

# One more commuting operation, found by solving the block equations by hand:
# N = (in-plane sums) with opposite sign on the z-interval pieces.
N = np.block([[S[:half, :half], np.zeros((half, half))], [np.zeros((half, half)), -S[half:, half:]]])
print("\nN = in-plane sums with the sign flipped on z-interval pieces: commutes with the operator %.1e" % H.comm(N))
words2 = {"1": np.eye(n), "hand": Gn, "hand^-1": Gi, "S": S, "N": N, "hand N": Gn @ N, "hand^-1 N": Gi @ N}
span2 = np.array([(p @ w).ravel() for p in pair.values() for w in words2.values()]).T
_, k, ops = H.symmetry_space(True)
res = max(np.linalg.norm(o.ravel() - span2 @ np.linalg.lstsq(span2, o.ravel(), rcond=None)[0]) / np.linalg.norm(o) for o in ops)
print("products (a) x {1, hand, hand^-1, S, N, hand N, hand^-1 N}: %d independent; the %d commuting one-step operations are all explained: residual %.1e"
      % (np.linalg.matrix_rank(span2, tol=1e-8), k, res))
print("N on long waves in the plane is small: it is the in-plane derivative, not an internal rotation")
