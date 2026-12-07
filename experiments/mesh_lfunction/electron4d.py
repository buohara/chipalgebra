"""The DSTA electron on the 4D mesh, neutral and charged, counted modulo primes.

Hestenes' equation as in the DSTA note:  nabla psi I sigma3 = m psi gamma0 + e A psi,  sigma3 = gamma3 gamma0.
Here: psi an even multivector (8 parts) at every site, nabla = interior + boundary sums (meshga), signature
(+, -, -, -) with gamma0 the first direction. The constraint maps even psi to odd multivectors:
    K psi = (nabla psi) I sigma3 - m psi gamma0.
Charge, the mesh way: a field of charge e stepping along an edge is turned by that edge's turn (the mesh form of
e A psi). Background: half a unit of flux through every face of one or two planes. A half turn is -1, so the
turn on an edge of direction 2 is (-1)^(x1) (flux in the 1-2 plane); the repeating block is 2 sites long in
direction 1 (or 2 x 2 sites with flux in two planes).

A. Neutral electron: counts against the plain equation sum_i sig_i (u_i - 2) = m^2.
B. Charged electron in half a unit of flux: counts, and the reduced equation.
"""
import itertools
import sys

import numpy as np
import sympy as sp

from meshga import Constraint, Mesh, all_patterns, count_fast, primes, rank_mod

me = Mesh(4, time=(1, 2, 3))                      # sig = [+1, -1, -1, -1]: gamma0^2 = +1, gamma_i^2 = -1
g0, g3 = {1: 1}, {8: 1}
I = {15: 1}
sigma3 = me.mul(g3, g0)
Isig3 = me.mul(I, sigma3)
EVEN = [a for a in range(16) if me.grade(a) % 2 == 0]
ODD = [a for a in range(16) if me.grade(a) % 2 == 1]
R_Is3 = me.right(Isig3)
R_g0 = me.right(g0)
W = [me.interior(i) for i in range(4)]
C = [me.boundary(i) for i in range(4)]
WE, CE = W, C                                     # whole-multivector form uses the library operator as it is


def electron_blocks(m, flux_planes, p, form="hestenes"):
    """returns a function of patterns giving the batch of arrays K (odd parts x even parts, per site of the block)"""
    # block of sites: one bit per flux plane, the site's coordinate parity along the plane's first direction
    planes = list(flux_planes)
    D = 8 if form == "hestenes" else 16
    nsite = 2 ** len(planes)
    first = {a: k for k, (a, b) in enumerate(planes)}          # direction a doubles the block
    second = {b: k for k, (a, b) in enumerate(planes)}         # direction b carries the sign (-1)^(x_a)

    def K(X, Xi):
        nb = len(X)
        out = np.zeros((nb, nsite * D, nsite * D), dtype=np.int64)
        for s in range(nsite):
            for i in range(4):
                # forward step from site s along direction i: target site, pattern factor, turn
                if i in first:
                    k = first[i]
                    t = s ^ (1 << k)
                    fwd = X[:, i] if s >> k & 1 else np.ones(nb, dtype=np.int64)     # leaving the block
                    bwd = Xi[:, i] if not s >> k & 1 else np.ones(nb, dtype=np.int64)
                    tf = tb = t
                    sign = 1
                else:
                    tf = tb = s
                    fwd, bwd = X[:, i], Xi[:, i]
                    sign = 1
                    if i in second:
                        sign = -1 if s >> second[i] & 1 else 1
                # interior_i (T_i - 1) + boundary_i (1 - T_i^-1), then right-multiply by I sigma3
                if form == "hestenes":
                    Wm = (R_Is3 @ W[i])[np.ix_(ODD, EVEN)]
                    Cm = (R_Is3 @ C[i])[np.ix_(ODD, EVEN)]
                else:                                           # whole multivector, (nabla + m) psi = 0
                    Wm, Cm = WE[i], CE[i]
                rs, cs = slice(D * s, D * s + D), slice(D * s, D * s + D)
                out[:, rs, cs] += (-Wm + Cm)[None]
                out[:, rs, slice(D * tf, D * tf + D)] += (sign * fwd % p)[:, None, None] * Wm[None]
                out[:, rs, slice(D * tb, D * tb + D)] -= (sign * bwd % p)[:, None, None] * Cm[None]
            if form == "hestenes":
                out[:, 8 * s:8 * s + 8, 8 * s:8 * s + 8] -= m * R_g0[np.ix_(ODD, EVEN)][None]
            else:
                out[:, D * s:D * s + D, D * s:D * s + D] += m * np.eye(D, dtype=np.int64)[None]
        return out % p
    return K, nsite


def count_electron(m, flux_planes, p, form="hestenes"):
    K, nsite = electron_blocks(m, flux_planes, p, form)
    X, Xi = all_patterns(4, p)
    null = (8 if form == "hestenes" else 16) * nsite - rank_mod(K(X, Xi), p)
    return int((null > 0).sum()), int(null.sum())


if __name__ == "__main__":
    full = "--full" in sys.argv
    print("A. Hestenes form on the mesh (right multiplication by I sigma3): squares to the plain equation?")
    for m in (1, 2):
        plain = Constraint(me, m)
        rows = [(p, count_electron(m, [], p)[0], count_fast(plain, p)) for p in primes(5, 12)]
        print(f"   m = {m}: {all(a == b for _, a, b in rows)}   {rows}")
    print("   (it does not: right multiplication does not commute with the mesh's forward/backward split)")
    print("A'. whole-multivector form (nabla + m) psi = 0, uncharged: = plain equation?")
    for m in (1, 2):
        plain = Constraint(me, m)
        rows = [(p, count_electron(m, [], p, "full")[0], count_fast(plain, p)) for p in primes(5, 12)]
        print(f"   m = {m}: {all(a == b for _, a, b in rows)}   {rows}")
    print("B. charged, whole-multivector form, half a unit of flux; (p, patterns, fields)")
    for planes in ([(1, 2)], [(1, 2), (0, 3)], [(1, 2), (1, 3)]):
        rows = [(p,) + count_electron(1, planes, p, "full") for p in primes(5, 12 if full else 10)]
        print(f"   flux in planes {planes}: {rows}", flush=True)
