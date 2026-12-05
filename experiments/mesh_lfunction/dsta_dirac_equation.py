"""Frequency equation of the DSTA Dirac layer map on a REGULAR prism mesh (equilateral triangles in xy,
layers in z, layers in time), checked against the DSTA code, then counted modulo primes.

With a wave that picks up z per time layer, t per z layer, and u, v along two triangle edges:
    z + 1/z - 2 = -[ alpha*(6 - T(u,v)) + beta*(2 - t - 1/t) + mu^2 ],
    T(u,v) = u + 1/u + v + 1/v + u/v + v/u,
    alpha = 2 dt^2 / (3 h^2),  beta = dt^2 / hz^2,  mu^2 = m^2 dt^2."""
import sys, math, cmath, itertools, numpy as np
sys.path.insert(0, "/home/ben/Documents/resuem/dsta/code")
from dirac_primal_dual import hex_torus, mesh_ops
from dirac_3p1 import build, mesh_freqs

# A. the in-plane sums of the DSTA code on unjittered triangles vs the formula (2/(3h^2)) (6 - T)
nx, ny = 6, 8
P, tris, Lx, Ly = hex_torus(nx, ny, 0.0)
G, elen, dual, vstar = mesh_ops(P, tris, Lx, Ly)
lap = np.sort(np.linalg.eigvals((G.T * (dual / elen)[None, :]) @ G / vstar[:, None]).real)
h = 1.0 / nx
pred = []
for a in range(nx):
    for b in range(ny // 2):
        for s in (0, 1):                                    # u^nx = 1 and (v^2/u)^(ny/2) = 1
            u = cmath.exp(2j * math.pi * a / nx)
            v = cmath.sqrt(u * cmath.exp(2j * math.pi * b / (ny // 2))) * (1 if s == 0 else -1)
            T = (u + 1 / u + v + 1 / v + u / v + v / u).real
            pred.append(2 / (3 * h * h) * (6 - T))
print("A. in-plane spectrum of the DSTA operators equals (2/3h^2)(6 - T):  max difference = %.1e" % np.max(np.abs(lap - np.sort(pred))))

# B. the full 3+1 DSTA Dirac operator on the regular mesh: frequencies^2 = in-plane + z + m^2
d = build(4, 4, 3, 1.0, 5.0, jitter=0.0)
om = np.unique(np.round(np.abs(np.linalg.eigvals(d["S"]).imag), 6))
want = np.unique(np.round(mesh_freqs(d, 5.0, 10**6), 6))
print("B. every frequency predicted by the equation occurs in the full DSTA Dirac operator:", all(np.min(np.abs(om - x)) < 1e-5 for x in want))

# C. walk counts of the in-plane part: constant term of (3 + T)^n, where 3 + T = (1+u+v)(1+1/u+1/v)
def const_terms(nmax):
    poly = {(0, 0): 1}; out = [1]
    step = {(0, 0): 3, (1, 0): 1, (-1, 0): 1, (0, 1): 1, (0, -1): 1, (1, -1): 1, (-1, 1): 1}
    for _ in range(nmax):
        new = {}
        for (i, j), c in poly.items():
            for (di, dj), w in step.items():
                new[(i + di, j + dj)] = new.get((i + di, j + dj), 0) + c * w
        poly = new; out.append(poly.get((0, 0), 0))
    return out
ct = const_terms(7)
bessel = [sum(math.comb(n, k) ** 2 * math.comb(2 * k, k) for k in range(n + 1)) for n in range(8)]
# coefficients of (sum x^n / n!^2)^3, times n!^2
from fractions import Fraction
I0 = [Fraction(1, math.factorial(n) ** 2) for n in range(8)]
cube = [sum(I0[i] * I0[j] * I0[n - i - j] for i in range(n + 1) for j in range(n + 1 - i)) * math.factorial(n) ** 2 for n in range(8)]
print("C. in-plane walk counts:", ct)
print("   cube of the Bessel series I0 (times n!^2):", [int(c) for c in cube], " equal:", ct == [int(c) for c in cube] == bessel)

# D. count solutions mod p for alpha = beta = mu^2 = 1/4 (inside the stability limit: 9/4 + 1 + 1/4 < 4):
#       4(z + 1/z) = T(u,v) + (t + 1/t) - 1
def psi(n, p): return cmath.exp(2j * math.pi * (n % p) / p)
print("D. p, solutions N, and N rebuilt from sums of roots of unity (one factor per mesh direction):")
for p in [5, 7, 11, 13, 17, 19, 23]:
    inv = [0] + [pow(x, -1, p) for x in range(1, p)]
    cz = [0] * p; ct_ = [0] * p; cT = [0] * p
    for x in range(1, p):
        cz[4 * (x + inv[x]) % p] += 1; ct_[(x + inv[x]) % p] += 1
        for y in range(1, p):
            cT[(x + inv[x] + y + inv[y] + x * inv[y] + y * inv[x]) % p] += 1
    N = sum(cz[(a + b - 1) % p] * cT[a] * ct_[b] for a in range(p) for b in range(p))
    # same count from character sums: N = (1/p) sum_a psi(-a) * Z(a) * conj-type factors
    tot = 0
    for a in range(p):
        Z = sum(cz[s] * psi(a * s, p) for s in range(p))            # time direction      (a Kloosterman sum)
        Tt = sum(ct_[s] * psi(-a * s, p) for s in range(p))          # z direction         (a Kloosterman sum)
        H = sum(cT[s] * psi(-a * s, p) for s in range(p))            # triangle directions (two-variable sum)
        tot += psi(a, p) * Z * Tt * H
    print("   p=%2d  N=%7d   rebuilt=%9.3f   N - (p-1)^4/p = %9.2f" % (p, N, (tot / p).real, N - (p - 1) ** 4 / p))
