"""Where do the gauge turns and the mass go? The plane, half a unit of flux through every face.

Field: a multivector (vertex, two edges, face) at every site, K = interior + boundary + mass (meshga).
Potential A: a turn (+1 or -1) on every edge. A step along an edge is multiplied by the edge's turn.
Half flux: the product of the turns round every face is -1. Repeating block 2 x 2 sites, so patterns
are labelled by the two-step factors X, Y (one per direction).

Placements tried
    turns:  in the interior sum only / in the boundary sum only / in both
    mass:   m times 1 (vertices, grade 0)  /  m times the volume element (faces, grade 2)

Tests
    1. gauge: three different sets of turns with the same flux must give the same counts
    2. swap:  mesh <-> dual (X -> 1/X, Y -> 1/Y) must give the same counts
    3. counts: against the reduced equation and a known L-function
"""
import itertools
import sys

import numpy as np

from meshga import Mesh, all_patterns, primes, rank_mod

me = Mesh(2)
W = [me.interior(i) for i in range(2)]
C = [me.boundary(i) for i in range(2)]
ONE = np.eye(4, dtype=np.int64)
VOL = me.left({me.I: 1})
SITES = [(0, 0), (1, 0), (0, 1), (1, 1)]
IDX = {s: k for k, s in enumerate(SITES)}


def gauge(name):
    """turns[i][site] on the edge leaving `site` in direction i"""
    if name == "A":                                   # turn on direction-2 edges: (-1)^x1
        return [{s: 1 for s in SITES}, {s: (-1) ** s[0] for s in SITES}]
    if name == "B":                                   # turn on direction-1 edges: (-1)^x2
        return [{s: (-1) ** s[1] for s in SITES}, {s: 1 for s in SITES}]
    if name == "C":                                   # A, re-gauged by -1 at the site (0, 1)
        g = {s: -1 if s == (0, 1) else 1 for s in SITES}
        t = gauge("A")
        return [{s: t[i][s] * g[s] * g[step(s, i)[0]] for s in SITES} for i in range(2)]
    if name == "0":                                   # no flux
        return [{s: 1 for s in SITES}, {s: 1 for s in SITES}]


def step(s, i):
    """(site reached, does the step leave the block?)"""
    t = list(s)
    t[i] += 1
    out = t[i] == 2
    t[i] %= 2
    return tuple(t), out


def flux(turns):
    return {s: turns[0][s] * turns[1][step(s, 0)[0]] * turns[0][step(s, 1)[0]] * turns[1][s] for s in SITES}


def K(turns, place, m, kind, X, Xi, p):
    nb = len(X)
    out = np.zeros((nb, 16, 16), dtype=np.int64)
    Mm = m * (ONE if kind == "scalar" else VOL)
    one = np.ones(nb, dtype=np.int64)
    for s in SITES:
        r = slice(4 * IDX[s], 4 * IDX[s] + 4)
        out[:, r, r] += Mm[None]
        for i in range(2):
            out[:, r, r] += (-W[i] + C[i])[None]
            t, leaves = step(s, i)                                  # forward: s -> t along edge (s, i)
            u = turns[i][s] if place in ("interior", "both") else 1
            f = X[:, i] if leaves else one
            out[:, r, slice(4 * IDX[t], 4 * IDX[t] + 4)] += (u * f)[:, None, None] * W[i][None]
            b = next(q for q in SITES if step(q, i)[0] == s)        # backward: s -> b along edge (b, i)
            u = turns[i][b] if place in ("boundary", "both") else 1
            f = Xi[:, i] if step(b, i)[1] else one
            out[:, r, slice(4 * IDX[b], 4 * IDX[b] + 4)] -= (u * f)[:, None, None] * C[i][None]
    return out % p


def count(turns, place, m, kind, p, swap=False):
    X, Xi = all_patterns(2, p)
    if swap:
        X, Xi = Xi, X
    null = 16 - rank_mod(K(turns, place, m, kind, X, Xi, p), p)
    return int((null > 0).sum()), int(null.sum())


def reduced(c, p):
    """patterns with u + v = c, u = X + 1/X, modulo p"""
    X, Xi = all_patterns(2, p)
    return int((((X + Xi).sum(1) - c) % p == 0).sum())


if __name__ == "__main__":
    P = [p for p in primes(5, 40)]
    for g in "ABC":
        assert set(flux(gauge(g)).values()) == {-1}, g
    print("flux through every face is -1 in gauges A, B, C\n")

    print("1. gauge test: (patterns, fields) in gauges A | B | C, m = 1")
    for kind in ("scalar", "volume"):
        for place in ("interior", "boundary", "both"):
            ok, rows = True, []
            for p in P[:4]:
                c = [count(gauge(g), place, 1, kind, p) for g in "ABC"]
                ok &= len(set(c)) == 1
                rows.append(f"p={p}: " + " | ".join(f"{a},{b}" for a, b in c))
            print(f"   mass {kind:6s} turns in {place:8s}: {'PASS' if ok else 'FAIL'}   " + "   ".join(rows))

    print("\n2. mesh <-> dual swap (X -> 1/X), turns in both, gauge A")
    for kind in ("scalar", "volume"):
        for m in (0, 1):
            same = all(count(gauge("A"), "both", m, kind, p) == count(gauge("A"), "both", m, kind, p, swap=True) for p in P[:5])
            print(f"   mass {kind:6s} m = {m}: {'same counts' if same else 'DIFFERENT'}")

    print("\n3. counts, turns in both, gauge A  (patterns, fields); reduced: u + v = (4 + m^2)^2 - 8")
    for kind in ("scalar", "volume"):
        for m in (0, 1, 2):
            row = []
            for p in P:
                n, f = count(gauge("A"), "both", m, kind, p)
                row.append(f"{p}:{n},{f}")
            red = [reduced((4 + m * m) ** 2 - 8, p) for p in P]
            print(f"   mass {kind:6s} m = {m}: " + "  ".join(row))
            print(f"        reduced u + v = {(4 + m * m) ** 2 - 8}: " + "  ".join(str(r) for r in red))
    print("\n   no flux, for comparison (reduced: u + v = 4 + m^2 in one-step factors; block factors used here)")
    for kind in ("scalar", "volume"):
        for m in (0, 1):
            print(f"   mass {kind:6s} m = {m}: " + "  ".join(f"{p}:{','.join(map(str, count(gauge('0'), 'both', m, kind, p)))}" for p in P))

    # 4. L-functions and values. Reduced equation u + v = c; curve y^2 = x^3 + (c^2/4 - 2) x^2 + x.
    #    scalar mass m: c = (4 + m^2)^2 - 8.  volume-element mass m = 1: c = 25/4 (from the determinant,
    #    (m^2-1)^2 s^2 - 2 (m^6 - 3 m^4 - 4 m^2 + 8) s + (m^4 - 4 m^2 + 8)^2 = 0 with s = u + v).
    from fractions import Fraction

    import mpmath as mp
    from cypari import pari
    mp.mp.dps = 30
    P = [p for p in primes(5, 60)]

    def red(c, p):
        return None if c.denominator % p == 0 else reduced(c.numerator * pow(c.denominator, -1, p) % p, p)

    print("\n4. law and value; free energy per site f = average of log(c - u - v)")
    for label, c in (("scalar m=0", 8), ("scalar m=1", 17), ("scalar m=2", 56), ("volume m=1", Fraction(25, 4))):
        c = Fraction(c)
        sc = 2 * c.denominator
        pari(f"E = ellminimalmodel(ellinit([0,{(c * c / 4 - 2) * sc ** 2},0,{sc ** 4},0])); N = ellglobalred(E)[1]")
        N = int(pari("N"))
        law = all(red(c, p) is None or N % p == 0 or int(pari(f"ellap(E,{p})")) == p - 3 - red(c, p) for p in P)
        L2 = mp.mpf(str(pari("lfun(lfuncreate(E),2)")).replace(" E", "e"))
        k = c.numerator / mp.mpf(c.denominator)
        f = mp.re(mp.log(k) - 2 / k ** 2 * mp.hyper([1.5, 1.5, 1, 1], [2, 2, 2], 16 / k ** 2))
        r = f * mp.pi ** 2 / (N * L2)
        print(f"   {label}: c = {c}, conductor {N}, a_p = p - 3 - N_p: {law}, f = {mp.nstr(f, 12)},"
              f" f pi^2 / (N L(2)) = {mp.nstr(r, 15)} = {mp.identify(r)}")
