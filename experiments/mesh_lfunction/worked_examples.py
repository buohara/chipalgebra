"""The small worked examples of the second draft (docs/lfunction/lfunction2.tex), each recomputed.

A. One face of a resistor network: differences round a loop add to zero.
B. Spanning trees of the periodic square mesh, and the massless free energy 4G/pi.
C. Counts of X + 1/X + Y + 1/Y = 4 modulo p.
D. Screening at M = 5: decay factor (3 - sqrt 5)/2 per site, and the numbers 1, 3, 8, 21, 55.
E. Three steps: how many paths end at each site.
F. Return sum at M = 5: sum of w_k / 5^(k+1) against the average of 1/(5 - u - v).
G. First terms of L(2) at M = 5.
H. Half flux, field on the vertices: energies are +-sqrt(4 + 2 cos a + 2 cos b).
I. The code on 2 x 2 and 3 x 3 periodic meshes: systems minus independent checks.
J. The line: counts of X + 1/X = 3, sqrt 5 L(1) = 2 log((1 + sqrt 5)/2), determinants on rings.
K. The counts a_p as coefficients of products (M = 5; half flux, u + v = 8).
L. The boundary sum is the coboundary sum of the dual mesh: boundary = I^-1 d(reversed steps) I.
"""
import itertools
import math
from fractions import Fraction

import numpy as np
import sympy as sp

print("A. one face: potentials 3, 5, 9, 4 round the corners")
bl, br, tr, tl = 3, 5, 9, 4
bottom, right, top, left = br - bl, tr - br, tr - tl, tl - bl
print("   edges (bottom, right, top, left):", bottom, right, top, left, " face sum:", bottom + right - top - left)


def laplacian(n):
    L = np.zeros((n * n, n * n))
    for x in range(n):
        for y in range(n):
            i = x * n + y
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                L[i, i] += 1
                L[i, ((x + dx) % n) * n + (y + dy) % n] -= 1
    return L


print("B. spanning trees of the n x n periodic mesh (product of nonzero eigenvalues / sites)")
G = sum((-1) ** k / (2 * k + 1) ** 2 for k in range(2000000))
for n in (3, 4, 5, 6, 30):
    ev = np.sort(np.linalg.eigvalsh(laplacian(n)))[1:]
    logt = np.sum(np.log(ev)) - math.log(n * n)
    count = f"{round(math.exp(logt)):d}" if n <= 5 else "-"
    print(f"   n = {n:2d}: trees = {count:>12s}   log(trees)/sites = {logt / (n * n):.4f}")
print(f"   4G/pi = {4 * G / math.pi:.6f}   (G = 1 - 1/9 + 1/25 - ... = {G:.6f})")
a = (np.arange(400) + 0.5) * 2 * math.pi / 400
f4 = np.mean(np.log(4 - 2 * np.cos(a)[:, None] - 2 * np.cos(a)[None, :]))
print(f"   average of log(4 - 2cos a - 2cos b), 400 x 400 midpoints: {f4:.4f}")

print("C. solutions of X + 1/X + Y + 1/Y = 4 modulo p")
for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
    inv = {x: pow(x, -1, p) for x in range(1, p)}
    N = sum((x + inv[x] + y + inv[y] - 4) % p == 0 for x in range(1, p) for y in range(1, p))
    print(f"   p = {p:2d} (p mod 4 = {p % 4}): N = {N:2d}, p - N = {p - N}")

print("D. screening at M = 5")
r = (3 - math.sqrt(5)) / 2
seq = [0, 1]
for _ in range(5):
    seq.append(3 * seq[-1] - seq[-2])
print(f"   Y + 1/Y = 3: Y = {r:.6f}, 1/Y = {1 / r:.6f};  phi(n+1) = 3 phi(n) - phi(n-1): {seq}")
n = 40
A = np.zeros((n, n))
for i in range(n):
    A[i, i] = 3
    A[i, (i + 1) % n] -= 1
    A[i, (i - 1) % n] -= 1
phi = np.linalg.solve(A, np.eye(n)[0])
print(f"   line source on a ring of 40 rows: ratios of successive rows {phi[1] / phi[0]:.6f}, {phi[2] / phi[1]:.6f}")

print("E. three steps: number of paths ending at each site (x, y >= 0 shown)")
X, Y = sp.symbols("X Y")
S3 = sp.Poly(sp.expand((X + 1 / X + Y + 1 / Y) ** 3 * X ** 3 * Y ** 3), X, Y)
for (i, j), c in sorted(S3.terms()):
    if i >= 3 and j >= 3:
        print(f"   to ({i - 3}, {j - 3}): {c}")

print("F. return sum at M = 5")
w = lambda k: math.comb(k, k // 2) ** 2 if k % 2 == 0 else 0
series = sum(Fraction(w(k), 5 ** (k + 1)) for k in range(0, 400))
g = np.mean(1 / (5 - 2 * np.cos(a)[:, None] - 2 * np.cos(a)[None, :]))
print(f"   w_k = C(k, k/2)^2: {[w(k) for k in (0, 2, 4, 6, 8)]};  sum w_k/5^(k+1) = {float(series):.6f};  average of 1/(5-u-v) = {g:.6f}")
closed4 = sum(1 for path in itertools.product(((1, 0), (-1, 0), (0, 1), (0, -1)), repeat=4)
              if sum(s[0] for s in path) == 0 and sum(s[1] for s in path) == 0)
print("   closed paths of four steps, listed and counted:", closed4)

print("G. first terms of L(2) at M = 5")
try:
    import cypari
    pari = cypari.pari
    E = pari("ellinit([1,1,1,-10,-10])")
    an = [int(x) for x in pari.ellan(E, 12)]
    print("   a_1..a_12:", an, " conductor:", pari.ellglobalred(E)[0])
    part = sum(an[k] / (k + 1) ** 2 for k in range(6))
    L2 = float(pari.lfun(E, 2))
    print(f"   six terms: {part:.4f};  L(2) = {L2:.6f};  45/(2 pi^2) L(2) = {45 / (2 * math.pi ** 2) * L2:.9f}")
except ImportError:
    print("   (cypari not installed)")

print("H. half flux on the vertices, 8 x 8 periodic mesh")
n = 8
H = np.zeros((n * n, n * n))
for x in range(n):
    for y in range(n):
        i = x * n + y
        H[i, ((x + 1) % n) * n + y] += 1
        H[((x + 1) % n) * n + y, i] += 1
        s = -1 if x % 2 else 1
        H[i, x * n + (y + 1) % n] += s
        H[x * n + (y + 1) % n, i] += s
ev = np.sort(np.linalg.eigvalsh(H) ** 2)
k = 2 * math.pi * np.arange(n) / n
# two-step factors: X = e^{2ia}, Y = e^{2ib}; each (a, b) and its three shifts by pi share one value
pred = np.sort(np.array([4 + 2 * math.cos(2 * ka) + 2 * math.cos(2 * kb) for ka in k for kb in k]))
print("   squares of the energies equal 4 + 2cos 2a + 2cos 2b:", np.allclose(ev, pred), f" largest energy {math.sqrt(ev[-1]):.4f} (2 sqrt 2 = {2 * math.sqrt(2):.4f})")


def rank2(Mx):
    Mx = Mx.copy() % 2
    r = 0
    for c in range(Mx.shape[1]):
        piv = next((i for i in range(r, Mx.shape[0]) if Mx[i, c]), None)
        if piv is None:
            continue
        Mx[[r, piv]] = Mx[[piv, r]]
        for i in range(Mx.shape[0]):
            if i != r and Mx[i, c]:
                Mx[i] ^= Mx[r]
        r += 1
    return r


print("I. the code on the edges of an n x n periodic mesh, two levels")
for n in (2, 3, 4):
    e = lambda x, y, d: 2 * ((x % n) * n + y % n) + d
    V = np.zeros((n * n, 2 * n * n), dtype=np.int64)
    F = np.zeros((n * n, 2 * n * n), dtype=np.int64)
    for x in range(n):
        for y in range(n):
            i = x * n + y
            for j in (e(x, y, 0), e(x - 1, y, 0), e(x, y, 1), e(x, y - 1, 1)):
                V[i, j] ^= 1
            for j in (e(x, y, 0), e(x, y + 1, 0), e(x, y, 1), e(x + 1, y, 1)):
                F[i, j] ^= 1
    rv, rf = rank2(V), rank2(F)
    print(f"   n = {n}: {2 * n * n} systems, {rv} + {rf} independent checks, compatible: {not ((V @ F.T) % 2).any()}, protected: {2 * n * n - rv - rf}")

print("J. the line, X + 1/X = 3")
print("   p: N_p  " + "  ".join(f"{p}: {sum((x * x - 3 * x + 1) % p == 0 for x in range(1, p))}" for p in (2, 3, 7, 11, 13, 17, 19, 23, 29, 31)))
chi = lambda k: (0, 1, -1, -1, 1)[k % 5]
L1 = sum(chi(k) / k for k in range(1, 2000001))
print(f"   sqrt 5 L(1) = {math.sqrt(5) * L1:.6f};  2 log((1 + sqrt 5)/2) = {2 * math.log((1 + math.sqrt(5)) / 2):.6f}")
dets = []
for n in range(1, 7):
    Kr = np.zeros((n, n))
    for i in range(n):
        Kr[i, i] += 3; Kr[i, (i + 1) % n] -= 1; Kr[i, (i - 1) % n] -= 1
    dets.append(round(np.linalg.det(Kr)))
print("   determinant on rings of 1..6 vertices:", dets)

print("K. counts as coefficients of q prod (1 - q^(a n)) ...")
q = sp.symbols("q")
def product(ms, N=40):
    P = sp.Integer(1)
    for mm in ms:
        for k in range(1, N // mm + 2):
            P = sp.series(sp.expand(P * (1 - q ** (mm * k))), q, 0, N).removeO()
    return sp.Poly(sp.expand(q * P), q)
def ap(Mc, p):
    inv = {x: pow(x, -1, p) for x in range(1, p)}
    return p - 3 - sum((x + inv[x] + y + inv[y] - Mc) % p == 0 for x in range(1, p) for y in range(1, p))
for ms, Mc in (((1, 3, 5, 15), 5), ((2, 4, 6, 12), 8)):
    Pq = product(ms)
    ok = all(Pq.coeff_monomial(q ** p) == ap(Mc, p) for p in (7, 11, 13, 17, 19, 23, 29, 31, 37))
    print(f"   {ms}, u + v = {Mc}: first coefficients {[Pq.coeff_monomial(q ** k) for k in range(1, 14)]}, equal a_p for p = 7..37: {ok}")

print("L. pseudoscalar and the dual mesh, on a wave (cells 1, e1, e2, e1e2)")
E1 = sp.zeros(4); E1[1, 0] = 1; E1[3, 2] = 1
E2 = sp.zeros(4); E2[2, 0] = 1; E2[3, 1] = -1
cob = lambda x, y: E1 * (x - 1) + E2 * (y - 1)
bnd = E1.T * (1 - 1 / X) + E2.T * (1 - 1 / Y)
J = sp.Matrix([[0, 0, 0, -1], [0, 0, 1, 0], [0, -1, 0, 0], [1, 0, 0, 0]])   # left multiplication by e1e2
print("   boundary(X, Y) = I^-1 coboundary(1/X, 1/Y) I:", sp.simplify(J.inv() * cob(1 / X, 1 / Y) * J - bnd) == sp.zeros(4))
