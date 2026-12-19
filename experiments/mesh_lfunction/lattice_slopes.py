# Averages of a logarithm on the mesh at its top special value, against slopes of the cards at s = 0 and s = -1.
# <ln k^2> and <k^2 ln k^2> with k^2 = sum of (2 - u_i); 12 Z1 = 1 - 2 <ln k^2> + <k^2 ln k^2>/4 on the 4D mesh.
# Control: the square net at t = 8, where the average of the logarithm is 4 L'(24.a, 0).
import mpmath as mp
from cypari import pari
mp.mp.dps = 60
pari.allocatemem(2 * 10**9); pari('default(realprecision, 70)')
pi = mp.pi

def scaled(nu, x):                      # exp(-x) I_nu(x)
    if x < 150:
        return mp.besseli(nu, x) * mp.exp(-x)
    s = term = mp.mpf(1); k = 0
    while abs(term) > mp.mpf(10) ** (-mp.mp.dps - 5):
        k += 1
        term *= -(4 * nu * nu - (2 * k - 1) ** 2) / (k * 8 * x)
        s += term
    return s / mp.sqrt(2 * mp.pi * x)

s0 = lambda t: scaled(0, 2 * t)
s1 = lambda t: scaled(1, 2 * t)
def whole(g):                           # integral over 0 < t < infinity, the tail through t = 1/x
    return mp.quad(g, [0, 0.25, 1]) + mp.quad(lambda x: g(1 / x) / x ** 2, [0, 0.01, 0.1, 1])

def averages(n):
    A = whole(lambda t: (mp.exp(-t) - s0(t) ** n) / t)                                        # <ln k^2>
    B = whole(lambda t: 2 * n * (mp.exp(-t) - s0(t) ** (n - 1) * (s0(t) - s1(t))) / t)        # <k^2 ln k^2>
    return A, B

val = lambda e: mp.mpf(str(pari(f'real({e})')))
def relation(name, target, basis, bound=2000):
    names, vals = zip(*basis)
    r = mp.pslq([target] + list(vals), maxcoeff=bound, maxsteps=2 * 10 ** 5, tol=mp.mpf(10) ** -50)
    if r is None or r[0] == 0:
        print(f"  {name}: no relation among {len(names)} numbers: {', '.join(names)}"); return None
    rhs = sum(-mp.mpf(a) / r[0] * v for a, v in zip(r[1:], vals))
    print(f"  {name} = " + " + ".join(f"({-a}/{r[0]}) {n}" for a, n in zip(r[1:], names) if a), "| difference", mp.nstr(target - rhs, 3))
    return r

# ---- control: the square net at t = 8
pari('E = ellinit([0, -1, 0, -4, 4]); LE = lfuncreate(E)')
ctrl = mp.quad(lambda t: (mp.exp(-t) - mp.exp(-4 * t) * s0(t) ** 2) / t, [0, 0.25, 1, 4, 20, mp.inf])
dE0, dE1 = val('lfun(LE, 0, 1)'), val('lfun(LE, -1, 1)')
print("control, square net at t = 8: <ln(8 - u1 - u2)> =", mp.nstr(ctrl, 20), "| 4 L'(24.a, 0) =", mp.nstr(4 * dE0, 20), "| difference", mp.nstr(ctrl - 4 * dE0, 3))

# ---- the 4D mesh
A4, B4 = averages(4)
Z0 = whole(lambda t: s0(t) ** 4)
Z1 = whole(lambda t: (s0(t) - s1(t)) ** 2 * s0(t) ** 2)
c = 16 * pi ** 2
F0 = c * (mp.quad(lambda t: t * s0(t) ** 4, [0, 0.25, 1]) + mp.quad(lambda x: (s0(1 / x) ** 4 / x - x / c) / x ** 2, [0, 0.01, 0.1, 1]))
print("4D: <ln k^2> =", mp.nstr(A4, 40), "\n    <k^2 ln k^2> =", mp.nstr(B4, 40))
print("    12 Z1 - (1 - 2A + B/4) =", mp.nstr(12 * Z1 - (1 - 2 * A4 + B4 / 4), 3))
pari('mf = mfinit([6, 4], 0); f = mfeigenbasis(mf)[1]; L = lfunmf(mf, f)')
L1, L2 = val('lfun(L, 1)'), val('lfun(L, 2)')
d0, d1, d2 = val('lfun(L, 0, 1)'), val('lfun(L, -1, 1)'), val('lfun(L, -2, 1)')
print("    slopes of 6.4.a.a: L'(0) =", mp.nstr(d0, 15), " L'(-1) =", mp.nstr(d1, 15), " L'(-2) =", mp.nstr(d2, 15))
one, l2, l3, z3 = ("1", mp.mpf(1)), ("log 2", mp.log(2)), ("log 3", mp.log(3)), ("zeta(3)/pi^2", mp.zeta(3) / pi ** 2)
f0, f1, f2 = ("L'(f,0)", d0), ("L'(f,-1)", d1), ("L'(f,-2)", d2)
e0, e1 = ("L'(24.a,0)", dE0), ("L'(24.a,-1)", dE1)
zz, ip = ("Z0", Z0), ("1/pi^2", 1 / pi ** 2)
for name, x in (("<ln k^2>", A4), ("<k^2 ln k^2>", B4), ("Z1", Z1), ("F0", F0)):
    print(name)
    relation(name, x, [one, f0, f1])
    relation(name, x, [one, l2, l3, f0, f1, f2])
    relation(name, x, [one, l2, l3, f0, f1, e0, e1, z3])
    relation(name, x, [one, l2, l3, f0, f1, f2, e0, e1, z3, zz, ip])

# ---- the 3D mesh: the edge card is 24.3.h.a
A3, B3 = averages(3)
print("3D: <ln k^2> =", mp.nstr(A3, 40), "\n    <k^2 ln k^2> =", mp.nstr(B3, 40))
pari('mg = mfinit([24, 3, -24], 0); g = mfeigenbasis(mg)[2]; Lg = lfunmf(mg, g)')
g0, g1 = ("L'(g,0)", val('lfun(Lg, 0, 1)')), ("L'(g,-1)", val('lfun(Lg, -1, 1)'))
chars = [(f"L'(chi_{D},-1)", val(f'lfun({D}, -1, 1)')) for D in (-3, -4, -8, -24)]
for name, x in (("<ln k^2> in 3D", A3), ("<k^2 ln k^2> in 3D", B3)):
    print(name)
    relation(name, x, [one, g0, g1])
    relation(name, x, [one, l2, l3, g0, g1] + chars)
