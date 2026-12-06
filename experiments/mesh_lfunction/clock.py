"""The three-state clock (Potts) model: flux conserved modulo 3, no known reduction to free paths.

A value 0, 1 or 2 on every vertex of the square mesh; an edge weighs y if its two ends agree and
1 if they differ. Z(y) is the sum over all arrangements, a polynomial in y with whole coefficients.

A. A step of size p, for any such model: on a periodic mesh of p L by N sites,
       Z_{pL x N}(y) = Z_{L x N}(y^p)   modulo p,
   coefficient by coefficient (arrangements come in sets of p under a shift by L sites, except
   those that repeat with period L). Checked for 2, 3, 4 and 5 states.
B. The critical point y = 1 + sqrt q. Baxter's integral for the free energy, checked against
   cylinders for q = 2 (where it must give Onsager's value) and q = 3, then a search for a
   whole-number relation between the q = 3 value and logarithms and L-values. Found:
       log Z per site = log 2 + (1/2) log 3 + (1/3) log(2 + sqrt 3) + (1/3)(4G/pi),
   where 4G/pi is the free energy of the free field at k = 4 (the spanning trees).
"""
import itertools
import math

import numpy as np

print("A. p layers of the mesh are one layer with y -> y^p, modulo p")
B = 1 << 200                                       # y = 2^200: polynomials as whole numbers


def transfer(q, N):
    states = list(itertools.product(range(q), repeat=N))
    T = np.empty((len(states), len(states)), dtype=object)
    for i, a in enumerate(states):
        row = sum(a[j] == a[(j + 1) % N] for j in range(N))
        for j, b in enumerate(states):
            T[i, j] = B ** (row + sum(x == z for x, z in zip(a, b)))
    return T


def coeffs(z):
    out = []
    while z:
        out.append(z % B)
        z //= B
    return out


def Z(T, L):
    P = T
    for _ in range(L - 1):
        P = P.dot(T)
    return coeffs(int(np.trace(P)))


for q, N in ((2, 3), (3, 2), (3, 3), (4, 2), (5, 2)):
    T = transfer(q, N)
    res = []
    for p in (2, 3, 5, 7):
        for L in (1, 2):
            if q ** N > 30 and p * L > 10:
                continue
            big, small = Z(T, p * L), Z(T, L)
            ok = all((c - (small[d // p] if d % p == 0 and d // p < len(small) else 0)) % p == 0 for d, c in enumerate(big))
            res.append(f"p={p},L={L}: {ok}")
    print(f"   {q} states, {N} sites round: " + "  ".join(res))
T = transfer(3, 2)
print("   example, 3 states, 2 sites round: Z for length 1:", Z(T, 1), " length 3:", Z(T, 3))

print("B. the critical point")
import mpmath as mp
mp.mp.dps = 50


def baxter(q):
    mu = mp.acos(mp.sqrt(q) / 2)
    g = lambda x: mp.tanh(mu * x) * mp.sinh((mp.pi - mu) * x) / (x * mp.sinh(mp.pi * x)) if x else mu * (mp.pi - mu) / mp.pi
    return mp.log(q) / 2 + 2 * mp.quad(g, mp.linspace(0, 500, 251))


def cylinder(q, y, N):
    states = np.array(list(itertools.product(range(q), repeat=N)))
    row = y ** (0.5 * np.sum(states == np.roll(states, 1, axis=1), axis=1))
    b = np.ones((q, q)) + (y - 1) * np.eye(q)
    v = np.ones(len(states))
    lam = 0.0
    for _ in range(3000):
        u = (row * v).reshape([q] * N)
        for ax in range(N):
            u = np.moveaxis(np.tensordot(b, u, axes=([1], [ax])), 0, ax)
        u = row * u.reshape(-1)
        new = np.linalg.norm(u)
        v = u / new
        if abs(new - lam) < 1e-13 * new:
            break
        lam = new
    return math.log(new) / N


G = mp.catalan
ons = mp.log(2) / 2 + 2 * G / mp.pi + mp.log(1 + mp.sqrt(2))
print(f"   q = 2: Baxter's integral {mp.nstr(baxter(2), 15)};  Onsager, in these weights {mp.nstr(ons, 15)}")
f3 = baxter(3)
print(f"   q = 3: Baxter's integral {mp.nstr(f3, 20)}")
yc = 1 + math.sqrt(3)
c = 4 / 5                                           # the finite-width correction is pi c / (6 N^2), c = 4/5
for N in (6, 8, 10):
    val = cylinder(3, yc, N)
    print(f"          cylinder, {N} sites round: {val:.7f};  less pi c/(6 N^2): {val - math.pi * c / (6 * N * N):.7f}")

cl = lambda th: mp.clsin(2, th)
names = ["f", "log 2", "log 3", "log(2+sqrt 3)", "G/pi", "Cl2(pi/3)/pi", "Cl2(pi/6)/pi"]
vals = [f3, mp.log(2), mp.log(3), mp.log(2 + mp.sqrt(3)), G / mp.pi, cl(mp.pi / 3) / mp.pi, cl(mp.pi / 6) / mp.pi]
rel = mp.pslq(vals, maxcoeff=10000, maxsteps=1000000)
print("   whole-number relation:", dict(zip(names, rel)) if rel else None)
closed = mp.log(2) + mp.log(3) / 2 + mp.log(2 + mp.sqrt(3)) / 3 + (4 * G / mp.pi) / 3
print(f"   log 2 + (1/2) log 3 + (1/3) log(2 + sqrt 3) + (1/3)(4G/pi) = {mp.nstr(closed, 20)};  difference from the integral: {mp.nstr(closed - f3, 3)}")
