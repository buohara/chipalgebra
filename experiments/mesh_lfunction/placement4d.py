"""The plane's placement, carried to four dimensions.

Field on all 16 kinds of cell, K = interior + boundary + mass (meshga). Potential A: a turn (+1 or -1) on every
edge, used by every step along that edge, in both sums. Mass: m times 1 (vertices). Half a unit of flux through
every face of one plane (0-1), or of two planes that share no direction (0-1 and 2-3).

Directions inside a flux plane have a repeating block of 2 sites, so their pattern factor is the two-step factor
(written U = X + 1/X); the other directions keep the one-step factor (u).

1. gauge test in 4D (same flux, different turns, three placements)
2. the reduced equation against the field count
3. counts from the reduced equation, and their pieces
"""
import itertools
import sys

import numpy as np

from meshga import Mesh, all_patterns, primes, rank_mod


def build(mesh, doubled, turn, place="both"):
    """doubled: directions with a 2-site block. turn(i, site) = turn on the edge leaving `site` (full tuple of
    coordinates, 0/1 in doubled directions, 0 elsewhere) in direction i. Returns K(X, Xi, m, p)."""
    n, D = mesh.n, mesh.size
    W = [mesh.interior(i) for i in range(n)]
    C = [mesh.boundary(i) for i in range(n)]
    sites = [s for s in itertools.product(*[(0, 1) if i in doubled else (0,) for i in range(n)])]
    idx = {s: k for k, s in enumerate(sites)}

    def fwd(s, i):
        if i not in doubled:
            return s, True
        t = list(s)
        t[i] ^= 1
        return tuple(t), s[i] == 1

    def K(X, Xi, m, p):
        nb = len(X)
        out = np.zeros((nb, len(sites) * D, len(sites) * D), dtype=np.int64)
        one = np.ones(nb, dtype=np.int64)
        for s in sites:
            r = slice(D * idx[s], D * idx[s] + D)
            out[:, r, r] += m * np.eye(D, dtype=np.int64)[None]
            for i in range(n):
                out[:, r, r] += (-W[i] + C[i])[None]
                t, leaves = fwd(s, i)
                u = turn(i, s) if place in ("interior", "both") else 1
                out[:, r, slice(D * idx[t], D * idx[t] + D)] += (u * (X[:, i] if leaves else one))[:, None, None] * W[i][None]
                b = t                                                 # the site behind s (blocks are 1 or 2 long)
                leaves_b = fwd(b, i)[1]
                u = turn(i, b) if place in ("boundary", "both") else 1
                out[:, r, slice(D * idx[b], D * idx[b] + D)] -= (u * (Xi[:, i] if leaves_b else one))[:, None, None] * C[i][None]
        return out % p
    return K, len(sites) * D


def count_field(mesh, doubled, turn, m, p, place="both", chunk=400):
    K, dim = build(mesh, doubled, turn, place)
    X, Xi = all_patterns(mesh.n, p)
    pat = fields = 0
    for a in range(0, len(X), chunk):
        null = dim - rank_mod(K(X[a:a + chunk], Xi[a:a + chunk], m, p), p)
        pat += int((null > 0).sum())
        fields += int(null.sum())
    return pat, fields


# ---- turns: half flux in the plane (a, b) ---------------------------------------------------------------
def gaugeA(planes):                       # turn on direction-b edges: (-1)^(x_a)
    return lambda i, s: int(np.prod([(-1) ** s[a] for a, b in planes if i == b]))


def gaugeB(planes):                       # turn on direction-a edges: (-1)^(x_b)
    return lambda i, s: int(np.prod([(-1) ** s[b] for a, b in planes if i == a]))


def regauged(turn, doubled, flip):        # multiply the field by -1 at the block sites in `flip`
    def g(s):
        return -1 if s in flip else 1

    def t(i, s):
        nxt = list(s)
        if i in doubled:
            nxt[i] ^= 1
        return turn(i, s) * g(s) * g(tuple(nxt))
    return t


# ---- reduced equations -------------------------------------------------------------------------------
def mult(p):
    """number of X in 1..p-1 with X + 1/X = u, for every u"""
    d = np.zeros(p, dtype=np.int64)
    for x in range(1, p):
        d[(x + pow(x, -1, p)) % p] += 1
    return d


def conv(a, b, p, sign=1):
    out = np.zeros(p, dtype=np.int64)
    for s in range(p):
        if a[s]:
            out[(s + sign * np.arange(p)) % p] += a[s] * b
    return out


def reduced_one_plane(m, p, sig=(1, 1, 1, 1)):
    """flux in plane 0-1 (both of the same sign s01):  (m^2 - s2 (u2 - 2) - s3 (u3 - 2) + 4 s01)^2 = 8 + U0 + U1"""
    d = mult(p)
    AB = conv(d, d, p)                                       # distribution of U0 + U1
    s01 = sig[0]
    rest = np.zeros(p, dtype=np.int64)                       # distribution of s2 u2 + s3 u3
    for u2 in range(p):
        for u3 in range(p):
            rest[(sig[2] * u2 + sig[3] * u3) % p] += d[u2] * d[u3]
    tot = 0
    for r in range(p):
        if rest[r]:
            lam = (m * m - r + 2 * sig[2] + 2 * sig[3]) * s01      # lam = eigenvalue of the plane's nabla^2 / s01 ...
            w = (lam + 4) % p
            tot += rest[r] * AB[(w * w - 8) % p]
    return int(tot)


def reduced_two_planes(m, p):
    """flux in planes 0-1 and 2-3, all signs +: lam_a + lam_b = m^2 with (lam + 4)^2 = 8 + A (A = U0 + U1) and
    the same for B = U2 + U3. Cleared of square roots: (a - b)^2 - 2 c^2 (a + b) + c^4 = 0, a = 8 + A, b = 8 + B,
    c = m^2 + 8."""
    d = mult(p)
    AB = conv(d, d, p)
    c2 = (m * m + 8) ** 2 % p
    tot = 0
    for A in range(p):
        if AB[A]:
            a = (A + 8) % p
            b = (np.arange(p) + 8) % p
            hit = ((a - b) ** 2 - 2 * c2 * (a + b) + c2 * c2) % p == 0
            tot += AB[A] * int(AB[hit].sum())
    return int(tot)


if __name__ == "__main__":
    E4 = Mesh(4)
    M4 = Mesh(4, time=(2,))                                  # one time direction outside the flux plane
    one, two = [(0, 1)], [(0, 1), (2, 3)]

    print("1. gauge test, 4D, flux in plane 0-1, m = 1: (patterns, fields) in three sets of turns")
    flips = [(1, 0, 0, 0), (0, 1, 0, 0)]
    for place in ("interior", "boundary", "both"):
        rows, ok = [], True
        for p in (5, 7):
            c = [count_field(E4, (0, 1), t, 1, p, place) for t in
                 (gaugeA(one), gaugeB(one), regauged(gaugeA(one), (0, 1), [flips[1]]))]
            ok &= len(set(c)) == 1
            rows.append(f"p={p}: " + " | ".join(f"{a},{b}" for a, b in c))
        print(f"   turns in {place:8s}: {'PASS' if ok else 'FAIL'}   " + "   ".join(rows), flush=True)

    print("\n2. reduced equation against the field count (patterns)")
    for label, mesh, sig in (("all space", E4, (1, 1, 1, 1)), ("one time direction", M4, (1, 1, -1, 1))):
        for m in (0, 1):
            rows = [(p, count_field(mesh, (0, 1), gaugeA(one), m, p)[0], reduced_one_plane(m, p, sig)) for p in (5, 7)]
            print(f"   one plane, {label}, m = {m}: {all(a == b for _, a, b in rows)}  {rows}", flush=True)
    for m in (0, 1):
        rows = [(p, count_field(E4, (0, 1, 2, 3), gaugeA(two), m, p, chunk=40)[0], reduced_two_planes(m, p)) for p in (5, 7)]
        print(f"   two planes, all space, m = {m}: {all(a == b for _, a, b in rows)}  {rows}", flush=True)

    # 3. one plane, all space: N_p = sum over w of N2(w^2 - 8) N2(m^2 + 8 - w), N2(c) = #{U + V = c}.
    #    With alpha(c) = p - 3 - N2(c):  S1 = sum_w alpha(w^2 - 8) (the flux plane alone, a surface),
    #    T = sum_w alpha(w^2 - 8) alpha(m^2 + 8 - w) (the part that needs all four directions).
    print("\n3. one plane, all space: count and pieces   (p, N_p, S1, T)")
    for m in (0, 1):
        rows = []
        for p in primes(5, 75):
            d = mult(p)
            N2 = conv(d, d, p)
            al, w = (p - 3) - N2, np.arange(p)
            S1 = int(al[(w * w - 8) % p].sum())
            T = int((al[(w * w - 8) % p] * al[(m * m + 8 - w) % p]).sum())
            assert int((N2[(w * w - 8) % p] * N2[(m * m + 8 - w) % p]).sum()) == reduced_one_plane(m, p)
            rows.append((p, reduced_one_plane(m, p), S1, T))
        print(f"   m = {m}: {rows}")
