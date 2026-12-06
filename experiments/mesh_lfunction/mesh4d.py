"""The massless field on the four-dimensional mesh.

Cells per site: 1 vertex, 4 edges, 6 faces, 4 volumes, 1 four-cell (ga.py checks that the mesh
derivative squares to sum(X + 1/X - 2) on all sixteen). Combined equation, massless:
    u1 + u2 + u3 + u4 = 8,      u = X + 1/X.

A. Counts modulo p. With chi the quadratic character, the number of solutions is
       N_p = p^3 - 4p^2 + 6p - 4 + T_p,   T_p = sum over u1+u2+u3+u4 = 8 of prod chi(u_i^2 - 4).
   Found:  T_p = -3 - a_p(f) - 3p (1 + a_p(E)),
   f = q prod (1-q^n)^2 (1-q^2n)^2 (1-q^3n)^2 (1-q^6n)^2   (weight 4, level 6),
   E = the curve of u + v = 8 in two dimensions (conductor 24; the 3 = ways to pair 4 directions).
B. Closed walks in four dimensions, shorter than p, weighted 1/8^k, against a_p(f) modulo p.
C. The free energy: average of log(8 - u1 - u2 - u3 - u4) (the growth rate of spanning trees of
   the 4D mesh). Found:  it equals 162 L(f,4)/pi^4 + (14/3) zeta(3)/pi^2.
D. The one-loop diagram with one vertex (tadpole): average of 1/(8 - u1 - u2 - u3 - u4).
   Found:  it equals (3/pi^2) L(f, 2).
"""
from math import comb

import numpy as np


def primes(a, b):
    return [p for p in range(a, b) if all(p % q for q in range(2, int(p ** 0.5) + 1))]


def chi_table(p):
    t = np.full(p, -1, dtype=np.int64)
    for a in range(1, p):
        t[a * a % p] = 1
    t[0] = 0
    return t


def T(p, M, n):
    """sum over u_1 + ... + u_n = M (mod p) of prod chi(u_i^2 - 4), by exact convolution"""
    ch = chi_table(p)
    g = [int(ch[(u * u - 4) % p]) for u in range(p)]
    acc = g[:]
    for _ in range(n - 1):
        acc = [sum(acc[(s - u) % p] * g[u] for u in range(p)) for s in range(p)]
    return acc[M % p]


def eta_product(exps, N):
    """coefficients of q * prod_m prod_n (1 - q^(m n))^e, up to q^N"""
    c = np.zeros(N + 1, dtype=object)
    c[0] = 1
    for m, e in exps:
        for n in range(1, N // m + 1):
            for _ in range(e):
                c[m * n:] = c[m * n:] - c[:N + 1 - m * n]
    return [0] + list(c[:N])


if __name__ == "__main__":
    P = primes(5, 100)
    f = eta_product([(1, 2), (2, 2), (3, 2), (6, 2)], 100)
    E = eta_product([(2, 1), (4, 1), (6, 1), (12, 1)], 100)
    print("A. counts, u1 + u2 + u3 + u4 = 8")
    print("   f: ", f[1:14])
    rows = [(p, T(p, 8, 4), f[p], E[p]) for p in P]
    print("   p, T_p, a_p(f), a_p(E): ", rows[:8])
    print("   T_p = -3 - a_p(f) - 3p(1 + a_p(E)) for p = 5..97:", all(t == -3 - a - 3 * p * (1 + e) for p, t, a, e in rows))
    print("   E is the 2D curve u + v = 8: a_p(E) = -1 - T_p(2D):", all(e == -1 - T(p, 8, 2) for p, _, _, e in rows))

    print("B. closed walks in four dimensions")
    domb = lambda n: sum(comb(n, k) ** 2 * comb(2 * k, k) * comb(2 * n - 2 * k, n - k) for k in range(n + 1))
    w = lambda k: 0 if k % 2 else comb(k, k // 2) * domb(k // 2)
    print("   w_0, w_2, w_4, w_6:", [w(k) for k in (0, 2, 4, 6)])
    print("   sum_{k<p} w_k / 8^k = a_p(f) modulo p, p = 5..97:", all((sum(w(k) * pow(8, -k, p) for k in range(p)) - f[p]) % p == 0 for p in P))

    print("C. free energy of the massless field in four dimensions")
    import mpmath as mp
    mp.mp.dps = 40
    # f = int_0^inf (e^-t - e^-8t I0(2t)^4) dt / t ; body by quadrature, tail by the asymptotic series
    Tcut = mp.mpf(60)
    body = mp.quad(lambda t: (mp.exp(-t) - (mp.besseli(0, 2 * t) * mp.exp(-2 * t)) ** 4) / t, mp.linspace(0, Tcut, 121))
    K = 40
    c = [mp.mpf(1)]
    for k in range(1, K):
        c.append(c[-1] * (2 * k - 1) ** 2 / (8 * k))          # e^-x I0(x) sqrt(2 pi x) = sum c_k / x^k
    s = [ck / mp.mpf(2) ** k for k, ck in enumerate(c)]       # in powers of 1/t, x = 2t
    s4 = [mp.mpf(1)]
    for _ in range(4):
        s4 = [sum(s4[i] * s[j - i] for i in range(max(0, j - K + 1), min(j, len(s4) - 1) + 1)) for j in range(K)]
    tail = sum(s4[j] * Tcut ** (-2 - j) / (2 + j) for j in range(K)) / (4 * mp.pi) ** 2
    f4 = body + mp.expint(1, Tcut) - tail
    print("   f =", mp.nstr(f4, 32))
    grid = (np.arange(60) + 0.5) * 2 * np.pi / 60
    cs = 2 * np.cos(grid)
    two = cs[:, None] + cs[None, :]
    direct = np.mean(np.log(8 - two.reshape(-1)[:, None] - two.reshape(-1)[None, :]))
    print(f"   direct average on a 60^4 grid of waves: {direct:.6f}")
    try:
        import cypari
        pari = cypari.pari
        pari.allocatemem(10 ** 9)
        pari.default("realprecision", 45)
        pari("Lf=lfuncreate(lfunetaquo([1,2;2,2;3,2;6,2]))")      # evaluate inside PARI: full precision
        pari("Ec=ellinit([0,56,0,16,0])")
        Lf4, LE3 = mp.mpf(str(pari("lfun(Lf,4)"))), mp.mpf(str(pari("lfun(Ec,3)")))
        print("   L(f,4) =", mp.nstr(Lf4, 25), " L(E,3) =", mp.nstr(LE3, 25), " conductor of E:", pari("ellglobalred(Ec)[1]"))
        pi = mp.pi
        names = ["f", "L(f,4)/pi^4", "L(E,3)/pi^4", "zeta(3)/pi^2", "log 2", "log 3"]
        vals = [f4, Lf4 / pi ** 4, LE3 / pi ** 4, mp.zeta(3) / pi ** 2, mp.log(2), mp.log(3)]
        for keep in ([0, 1, 2], [0, 1, 2, 3], [0, 1, 2, 3, 4, 5]):
            rel = mp.pslq([vals[i] for i in keep], maxcoeff=10 ** 6, maxsteps=10 ** 6)
            print("   relation among", [names[i] for i in keep], ":", rel)
        print("D. the massless tadpole in four dimensions")
        bodyG = mp.quad(lambda t: (mp.besseli(0, 2 * t) * mp.exp(-2 * t)) ** 4, mp.linspace(0, Tcut, 121))
        G = bodyG + sum(s4[j] * Tcut ** (-1 - j) / (1 + j) for j in range(K)) / (4 * mp.pi) ** 2
        Lf2 = mp.mpf(str(pari("lfun(Lf,2)")))
        print("   average of 1/(8 - u1 - u2 - u3 - u4) =", mp.nstr(G, 32))
        print("   (3/pi^2) L(f,2)                      =", mp.nstr(3 * Lf2 / pi ** 2, 32))
        print("   whole-number relation between the tadpole and L(f,2)/pi^2:", mp.pslq([G, Lf2 / pi ** 2], maxcoeff=1000))
    except ImportError:
        print("   (cypari not installed)")
