"""The two-dimensional Ising model on the chain: mesh, dual, one equation, primes, L-function.

Spins +-1 on the vertices of the square mesh, weight exp(K * sum over edges of s s').
Write s = sinh 2K, t = tanh K.

A. Loops with a half-angle turn at every corner (Kac and Ward). On a wave the loop operator is a
   4 x 4 array over the four directions; det(1 - t * Lambda) = (1+t^2)^2 - t(1-t^2)(X+1/X+Y+1/Y).
   So the equation of the Ising model is the free one, X + 1/X + Y + 1/Y = k, with
       k = (1+t^2)^2 / (t(1-t^2)) = 2 (s + 1/s),
   and log Z per site = log 2 + (1/2) log(s/2) + (1/2) f(k), f = free energy of the free field.
B. Check against the model itself: largest eigenvalue of the transfer matrix on cylinders.
C. Mesh <-> dual is s <-> 1/s (Kramers and Wannier): k is unchanged.
D. Temperatures where k is a whole number: the curve, its conductor, f(k) / L'(E, 0).
"""
import math

import numpy as np
import sympy as sp

print("A. loops with half-angle turns")
X, Y, t = sp.symbols("X Y t")
steps = [X, Y, 1 / X, 1 / Y]                      # directions east, north, west, south
w = sp.exp(sp.I * sp.pi / 4)                      # half of a quarter turn
Lam = sp.zeros(4)
for d in range(4):                                # arriving direction d, leaving direction e
    for e in range(4):
        turn = (e - d) % 4
        if turn == 2:
            continue                              # no reversal
        phase = {0: 1, 1: w, 3: sp.conjugate(w)}[turn]
        Lam[e, d] = steps[e] * phase
det = sp.simplify(sp.expand((sp.eye(4) - t * Lam).det()))
target = (1 + t ** 2) ** 2 - t * (1 - t ** 2) * (X + 1 / X + Y + 1 / Y)
print("   det(1 - t Lambda) = (1+t^2)^2 - t(1-t^2)(X + 1/X + Y + 1/Y):", sp.simplify(det - target) == 0)
s_ = sp.symbols("s", positive=True)
tt = (sp.sqrt(1 + s_ ** 2) - 1) / s_              # tanh K when sinh 2K = s
print("   (1+t^2)^2 / (t(1-t^2)) = 2(s + 1/s):", sp.simplify((1 + tt ** 2) ** 2 / (tt * (1 - tt ** 2)) - 2 * (s_ + 1 / s_)) == 0)


def f_free(k, n=1500):
    """average of log(k - 2cos a - 2cos b); midpoint rule, k > 4"""
    a = (np.arange(n) + 0.5) * 2 * math.pi / n
    return float(np.mean(np.log(k - 2 * np.cos(a)[:, None] - 2 * np.cos(a)[None, :])))


def ising_formula(s):
    return math.log(2) + 0.5 * math.log(s / 2) + 0.5 * f_free(2 * (s + 1 / s))


def cylinder(K, L):
    """log of the largest transfer-matrix eigenvalue per site, circumference L"""
    states = np.arange(2 ** L)
    spins = 1 - 2 * ((states[:, None] >> np.arange(L)) & 1)
    row = np.exp(0.5 * K * np.sum(spins * np.roll(spins, 1, axis=1), axis=1))
    v = np.ones(2 ** L)
    b = np.array([[math.exp(K), math.exp(-K)], [math.exp(-K), math.exp(K)]])
    lam = 1.0
    for _ in range(400):
        u = (row * v).reshape([2] * L)
        for ax in range(L):
            u = np.moveaxis(np.tensordot(b, u, axes=([1], [ax])), 0, ax)
        u = row * u.reshape(-1)
        new = np.linalg.norm(u)
        v = u / new
        if abs(new - lam) < 1e-14 * new:
            lam = new
            break
        lam = new
    return math.log(lam) / L


print("B. log Z per site: transfer matrix on cylinders against log 2 + (1/2) log(s/2) + (1/2) f(k)")
for s in (2.0, 0.5):
    K = 0.5 * math.asinh(s)
    vals = "  ".join(f"L={L}: {cylinder(K, L):.6f}" for L in (6, 8, 10, 12, 14))
    print(f"   s = {s}: k = {2 * (s + 1 / s):.0f}, tanh K = {math.tanh(K):.6f}   {vals}   formula {ising_formula(s):.6f}")
G = sum((-1) ** j / (2 * j + 1) ** 2 for j in range(2000000))
print(f"   s = 1 (critical): (1/2) log 2 + 2G/pi = {0.5 * math.log(2) + 2 * G / math.pi:.6f}  (k = 4)")

print("C. mesh <-> dual: s <-> 1/s")
for s in (2.0, 3.0):
    lhs = ising_formula(s) - 0.5 * math.log(s)
    rhs = ising_formula(1 / s) - 0.5 * math.log(1 / s)
    print(f"   s = {s}: log Z/N - (1/2) log s = {lhs:.9f};  at 1/s: {rhs:.9f}")

print("D. whole-number k: curve y^2 = x^3 + (k^2 - 8) x^2 + 16 x")
try:
    import cypari
    pari = cypari.pari

    def count_ap(k, p):
        inv = {x: pow(x, -1, p) for x in range(1, p)}
        return p - 3 - sum((x + inv[x] + y + inv[y] - k) % p == 0 for x in range(1, p) for y in range(1, p))

    print("    k   s = sinh 2K      tanh K     conductor  a_p match   f(k)          f(k)/L'(E,0)   log Z per site at s")
    for k in (5, 6, 7, 8, 9, 10, 12, 16):
        E = pari(f"ellinit([0,{k * k - 8},0,16,0])")
        N = int(pari.ellglobalred(E)[0])
        primes = [p for p in (7, 11, 13, 17, 19, 23, 29, 31, 37, 41) if (N * 2) % p]
        ok = all(int(pari.ellap(E, p)) == count_ap(k, p) for p in primes)
        Lp0 = N * float(pari.lfun(E, 2)) / (4 * math.pi ** 2)
        f = f_free(k, 3000)
        s = (k + math.sqrt(k * k - 16)) / 4
        tk = (math.sqrt(1 + s * s) - 1) / s
        print(f"   {k:2d}   {s:.9f}   {tk:.9f}   {N:6d}     {ok}      {f:.10f}   {f / Lp0:.8f}     {ising_formula(s):.9f}")
except ImportError:
    print("   (cypari not installed)")
