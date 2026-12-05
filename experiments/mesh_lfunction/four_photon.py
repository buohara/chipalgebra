"""One electron loop with four photons attached, massless QED on a 2D mesh.
Known continuum result: in massless 2D QED an electron loop with more than two photons vanishes
(which is why the photon self-energy e^2/pi gets no higher corrections). No single diagram vanishes;
only the sum does.

Everything is generated from one expansion:  Gamma[A] = -log det D[A],  D = D0 + V1 A + V2 A^2 + ...
The coefficient of a1 a2 a3 a4 is a sum over ordered groupings of the photons into vertices:
   sum over ordered set partitions (B1..Bm) of {1,2,3,4} of  ((-1)^m / m) tr[ S V_B1 S V_B2 ... S V_Bm ].
A vertex with n photons (all along direction mu, total momentum Q) on an electron of momentum k is
   gamma_mu * (1/2) [ i^n e^{i t} - (-i)^n e^{-i t} ],   t = k_mu + Q_mu/2."""
import numpy as np, itertools, math, sys

g = [np.array([[0, 1], [1, 0]], dtype=complex), np.array([[0, -1j], [1j, 0]], dtype=complex)]

def ordered_partitions(items):
    if not items:
        yield []; return
    first, rest = items[0], items[1:]
    for r in range(len(rest) + 1):
        for others in itertools.combinations(rest, r):
            block = (first,) + others
            remaining = [x for x in rest if x not in others]
            for tail in ordered_partitions(remaining):
                for pos in range(len(tail) + 1):
                    yield tail[:pos] + [block] + tail[pos:]

def pieces(N, photons, mass=0.0):
    """photons: list of (mu, (n1, n2)). Returns dict: vertex pattern / ordering -> value (already divided by N^2)."""
    j = (np.arange(N) + 0.5) * 2 * np.pi / N
    K = np.stack(np.meshgrid(j, j, indexing="ij"))            # K[mu] on the grid
    def S(P):
        s = np.sin(P); den = s[0]**2 + s[1]**2 + mass**2
        out = np.zeros((N, N, 2, 2), dtype=complex)
        for mu in range(2): out += (-1j * s[mu] / den)[..., None, None] * g[mu]
        out += (mass / den)[..., None, None] * np.eye(2)
        return out
    out = {}
    idx = list(range(len(photons)))
    seen = set()
    for part in ordered_partitions(idx):
        key = tuple(part)
        if key in seen: continue
        seen.add(key)
        mus = [set(photons[i][0] for i in B) for B in part]
        if any(len(m) > 1 for m in mus): continue              # photons at one vertex must share a direction
        m = len(part)
        P = K.copy(); Mx = np.broadcast_to(np.eye(2, dtype=complex), (N, N, 2, 2)).copy()
        for B in reversed(part):
            mu = photons[B[0]][0]; n = len(B)
            Q = 2 * np.pi / N * np.sum([photons[i][1] for i in B], axis=0)
            t = P[mu] + Q[mu] / 2
            v = 0.5 * (1j**n * np.exp(1j * t) - (-1j)**n * np.exp(-1j * t))
            P = P + Q[:, None, None]
            Mx = np.einsum("xyab,bc,xycd->xyad", S(P), g[mu], Mx) * v[..., None, None]
        val = ((-1)**m / m) * np.einsum("xyaa->", Mx) / N**2
        sizes = tuple(sorted((len(B) for B in part), reverse=True))
        if sizes == (1, 1, 1, 1):                              # label a box by which photon sits opposite photon 0
            order = [B[0] for B in part]; i0 = order.index(0)
            name = "box, photon %d opposite photon 1" % (order[(i0 + 2) % 4] + 1)
        else:
            name = {(2, 1, 1): "triangles with one double vertex", (2, 2): "bubbles, two double vertices",
                    (3, 1): "bubbles, one triple vertex", (4,): "single quadruple vertex",
                    (1, 1): "loop", (2,): "contact"}.get(sizes, str(sizes))
        out[name] = out.get(name, 0) + val
    return out

if __name__ == "__main__":
    # check the machinery at second order: must give the photon self-energy, 4/pi
    P2 = pieces(256, [(1, (1, 0)), (1, (-1, 0))])
    print("second order check, N=256:", {k: round(v.real, 6) for k, v in P2.items()}, " sum = %.6f (4/pi = %.6f)" % (sum(P2.values()).real, 4 / math.pi))
    photons = [(1, (1, 0)), (0, (0, 1)), (0, (1, 1)), (1, (-2, -2))]
    print("\nfour photons, momenta (1,0),(0,1),(1,1),(-2,-2), directions y,x,x,y.  Values scaled by (2 pi/N)^2:")
    for N in (16, 32, 64, 128, 256):
        P4 = pieces(N, photons); sc = (2 * np.pi / N) ** 2
        tot = sum(P4.values())
        if N in (16, 256):
            for k, v in sorted(P4.items()): print("   N=%3d  %-36s % .6f %+.6fi" % (N, k, (v * sc).real, (v * sc).imag))
        print("   N=%3d  SUM = % .3e %+.3ei     largest piece = %.3f" % (N, (tot * sc).real, (tot * sc).imag, max(abs(v * sc) for v in P4.values())))
    # exact gauge invariance at finite N: replace photon 1's direction by its lattice momentum
    N = 16
    q1 = (1, 0); w = [2 * math.sin(math.pi * q1[mu] / N) for mu in range(2)]
    tot = sum(w[mu] * sum(pieces(N, [(mu, q1)] + photons[1:]).values()) for mu in range(2))
    big = max(abs(v) for mu in range(2) for v in pieces(N, [(mu, q1)] + photons[1:]).values())
    print("\ngauge invariance at N=16: |sum over directions| = %.2e   (individual pieces up to %.2e)" % (abs(tot), big))
