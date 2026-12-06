"""Refinements that scale and turn: tilted grids on the plane and in four dimensions.

A grid is a sub-mesh L of the mesh; the patterns that repeat on it are the step factors (x, y) with
x^a y^b = 1 for every (a, b) in L. Z(L) = product over those patterns of (c - u - v): a whole number.

Plane, c = 5. The even multivector a + b e12 scales and turns the square mesh onto the tilted grid
with sides (a, b), (-b, a): a^2 + b^2 cells per tilted square.
A. Z of the tilted grids of 5, 13, 17, 29 cells, their mirror images, and the straight p x p grid.
B. Fermat's trick for one step of p cells: Z(step of L) = Z(L) modulo p, for tilted steps and for
   sheared steps (cells become parallelograms), at primes with and without a tilted grid.
C. Solutions modulo p on the grid of p - 1 and of p + 1 sites (x^(p+1) = 1): the same a_p.
D. The massless plane: the list of all tilted grids, summed, against zeta(s) L(chi_-4, s).

Four dimensions, massless (c = 8). A quaternion q with whole-number parts and |q|^2 = p turns the
mesh onto a grid with p^2 cells per tilted cell (v -> v q); there are p + 1 of them.
E. Their Z (the pattern x = 1 left out), the power of p in it, and a_p of the weight-4 form.
"""
import itertools
from math import gcd

import mpmath as mp
import numpy as np

from mesh4d import chi_table, eta_product


def patterns(B, N):
    """phases s/N (s a whole-number vector mod N) of the patterns that repeat on the rows of B"""
    B = np.array(B, dtype=np.int64)
    n = B.shape[1]
    grid = np.stack(np.meshgrid(*[np.arange(N)] * n, indexing="ij"), -1).reshape(-1, n)
    return grid[((grid @ B.T) % N == 0).all(1)]


def Z(B, c, skip_trivial=False):
    B = np.array(B, dtype=np.int64)
    idx = abs(round(float(np.linalg.det(B))))
    N = idx
    for m in range(1, idx + 1):                            # smallest N with N * mesh inside the grid
        if idx % m == 0 or True:
            adj = np.round(np.linalg.inv(B) * m).astype(np.int64)
            if (adj @ B == m * np.eye(B.shape[0], dtype=np.int64)).all():
                N = m
                break
    S = patterns(B, N)
    assert len(S) == idx, (len(S), idx)
    mp.mp.dps = int(idx * 1.4) + 60
    tot = mp.mpf(1)
    for s in S:
        if skip_trivial and not s.any():
            continue
        tot *= c - sum(2 * mp.cos(2 * mp.pi * int(t) / N) for t in s)
    r = mp.nint(tot)
    assert abs(tot - r) < mp.mpf(10) ** -20
    return int(r)


def val(n, p):
    k = 0
    while n and n % p == 0:
        n //= p
        k += 1
    return k


tilt = lambda a, b: [[a, b], [-b, a]]
mul = lambda A, B: (np.array(A) @ np.array(B)).tolist()

print("A. plane, c = 5: Z on tilted grids")
for p, (a, b) in ((5, (2, 1)), (13, (3, 2)), (17, (4, 1)), (29, (5, 2))):
    z1, z2, zs = Z(tilt(a, b), 5), Z(tilt(a, -b), 5), Z([[p, 0], [0, p]], 5)
    root = round(z1 ** 0.25)
    print(f"   p = {p:2d}, {a} + {b} e12: Z = {z1}  mirror image: {z2}  fourth power: {root ** 4 == z1} ({root}^4)"
          f"  Z(tilted) Z(mirror) divides Z(straight p x p): {zs % (z1 * z2) == 0}")

print("B. one step of p cells: Z(step of L) = Z(L) modulo p")
bases = {"mesh": [[1, 0], [0, 1]], "2 x 2": [[2, 0], [0, 2]], "3 x 3": [[3, 0], [0, 3]], "1 + 2 e12": tilt(1, 2), "3 + 2 e12": tilt(3, 2), "4 x 3": [[4, 0], [0, 3]]}
steps = [("tilted 2 + e12", 5, tilt(2, 1)), ("tilted 3 + 2 e12", 13, tilt(3, 2)),
         ("sheared", 5, [[5, 0], [1, 1]]), ("sheared", 3, [[3, 0], [1, 1]]), ("sheared", 7, [[7, 0], [3, 1]]), ("stretched", 7, [[7, 0], [0, 1]])]
for name, p, Sx in steps:
    res = []
    for bn, B0 in bases.items():
        z0, z1 = Z(B0, 5), Z(mul(Sx, B0), 5)
        res.append((z1 - z0) % p == 0)
    print(f"   {name:17s} p = {p:2d}: holds on {sum(res)} of {len(res)} starting grids")

print("C. solutions modulo p with x^(p-1) = 1 and with x^(p+1) = 1")
for p in (7, 11, 13, 17, 19, 23):
    ch = chi_table(p)
    g = [int(ch[(u * u - 4) % p]) for u in range(p)]
    plus = sum((1 + g[u]) * (1 + g[(5 - u) % p]) for u in range(p))
    minus = sum((1 - g[u]) * (1 - g[(5 - u) % p]) for u in range(p))
    print(f"   p = {p:2d}: grid of p - 1: {plus:3d}   grid of p + 1: {minus:3d}   difference {minus - plus}")

print("D. massless plane: all tilted grids, summed")
mp.mp.dps = 20
for s in (2, 3):
    R = 400
    direct = sum((a * a + b * b) ** (-float(s)) for a in range(-R, R + 1) for b in range(-R, R + 1) if a or b)
    Lchi = mp.nsum(lambda n: (-1) ** n / (2 * n + 1) ** s, [0, mp.inf])
    print(f"   s = {s}: (1/4) sum over a + b e12 of (cells)^-s = {direct / 4:.6f} (|a|,|b| <= {R});  zeta(s) L(chi_-4, s) = {mp.nstr(mp.zeta(s) * Lchi, 8)}")
print(f"   spanning-tree growth of the plane = (4/pi) L(chi_-4, 2) = {mp.nstr(4 / mp.pi * mp.catalan, 10)}")

print("E. four dimensions, massless: the p + 1 quaternion grids of p^2 cells")


def qmul(x, y):
    a1, b1, c1, d1 = x
    a2, b2, c2, d2 = y
    return (a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2, a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2, a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2)


UNITS = [tuple(1 if i == j else 0 for i in range(4)) for j in range(4)]
f6 = eta_product([(1, 2), (2, 2), (3, 2), (6, 2)], 40)
for p in (5, 7, 11, 13):
    r = int(p ** 0.5) + 1
    qs = [q for q in itertools.product(range(-r, r + 1), repeat=4) if sum(t * t for t in q) == p]
    grids = {}
    for q in qs:
        for side, B in (("right", [qmul(e, q) for e in UNITS]), ("left", [qmul(q, e) for e in UNITS])):
            S = patterns(B, p)
            key = (side, frozenset(map(tuple, S.tolist())))
            grids.setdefault(key, S)
    out = {"right": [], "left": []}
    for (side, _), S in grids.items():
        assert len(S) == p * p
        null = all(int((s * s).sum()) % p == 0 for s in S)
        mp.mp.dps = 400
        tot = mp.mpf(1)
        for s in S:
            if s.any():
                tot *= 8 - sum(2 * mp.cos(2 * mp.pi * int(t) / p) for t in s)
        z = int(mp.nint(tot))
        v = val(z, p)
        out[side].append((v, (z // p ** v) % p, null, z))
    for side in ("right", "left"):
        rows = out[side]
        print(f"   p = {p:2d}, {side:5s}: {len(rows)} grids (p + 1 = {p + 1});  every pattern has squared length 0 mod p: {all(r[2] for r in rows)};"
              f"  power of p in Z: {sorted(set(r[0] for r in rows))};  Z/p^power mod p: {sorted(r[1] for r in rows)}")
    allz = [r[3] for s in out for r in out[s]]
    print(f"           a_p(f) = {f6[p]} (mod p: {f6[p] % p});  distinct Z values: {len(set(allz))};"
          f"  sum of Z/p^power mod p over right grids: {sum(r[1] for r in out['right']) % p}")
