# The constants of one-loop lattice perturbation theory on the 4D mesh, against values of the card 6.4.a.a.
# Z0 = int 1/k^2, Z1 = (1/4) int k1^2 k2^2/k^2, F0 = finite part of 16 pi^2 int 1/(k^2 + m^2)^2, with k_i^2 = 2 - 2 cos.
import mpmath as mp
from cypari import pari
mp.mp.dps = 50
pari.allocatemem(10**9); pari('default(realprecision, 60)')

def scaled(nu, x):                      # exp(-x) I_nu(x)
    if x < 120:
        return mp.besseli(nu, x) * mp.exp(-x)
    s = term = mp.mpf(1); k = 0
    while abs(term) > mp.mpf(10) ** (-mp.mp.dps - 5):
        k += 1
        term *= -(4 * nu * nu - (2 * k - 1) ** 2) / (k * 8 * x)
        s += term
    return s / mp.sqrt(2 * mp.pi * x)

def whole(g):                           # integral over 0 < t < infinity, the tail through t = 1/x
    return mp.quad(g, [0, 0.25, 1]) + mp.quad(lambda x: g(1 / x) / x ** 2, [0, 0.01, 0.1, 1])

s0 = lambda t: scaled(0, 2 * t)
s1 = lambda t: scaled(1, 2 * t)
Z0 = whole(lambda t: s0(t) ** 4)
Z1 = whole(lambda t: (s0(t) - s1(t)) ** 2 * s0(t) ** 2)       # one power of k^2 below
c = 16 * mp.pi ** 2
F0 = c * (mp.quad(lambda t: t * s0(t) ** 4, [0, 0.25, 1])
          + mp.quad(lambda x: (s0(1 / x) ** 4 / x - x / c) / x ** 2, [0, 0.01, 0.1, 1]))
print("Z0 =", mp.nstr(Z0, 30), "\nZ1 =", mp.nstr(Z1, 30), "\nF0 =", mp.nstr(F0, 30))
print("published: Z0 = 0.154933390231060214084837208, Z1 = 0.107781313539874001343391550, F0 = 4.369225233874758")

pari('mf = mfinit([6, 4], 0); f = mfeigenbasis(mf)[1]; L = lfunmf(mf, f)')
val = lambda e: mp.mpf(str(pari(f'real({e})')))
L1, L2, L3, L4 = (val(f'lfun(L, {s})') for s in (1, 2, 3, 4))
pi = mp.pi
print("3 L(2)/pi^2 - Z0 =", mp.nstr(3 * L2 / pi ** 2 - Z0, 3), "| L(3) - pi^2 L(1)/3 =", mp.nstr(L3 - pi ** 2 * L1 / 3, 3))


def relation(name, target, basis, bound=10 ** 4):
    names, vals = zip(*basis)
    r = mp.pslq([target] + list(vals), maxcoeff=bound, maxsteps=10 ** 5, tol=mp.mpf(10) ** -42)
    if r is None or r[0] == 0:
        print(name, ": no relation in", names); return
    rhs = sum(-mp.mpf(a) / r[0] * v for a, v in zip(r[1:], vals))
    print(name, "=", " + ".join(f"({-a}/{r[0]}) {n}" for a, n in zip(r[1:], names) if a), "| difference", mp.nstr(target - rhs, 3))

A = [("1", 1), ("L(2)/pi^2", L2 / pi ** 2), ("1/pi^2", 1 / pi ** 2)]
relation("Z1", Z1, A)
relation("Z1", Z1, A + [("L(1)", L1)])
relation("Z1", Z1, A + [("L(1)/pi^2", L1 / pi ** 2)])
relation("Z1", Z1, A + [("1/L(2)", 1 / L2), ("1/(pi^2 L(2))", 1 / (pi ** 2 * L2)), ("pi^2/L(2)", pi ** 2 / L2)])
relation("Z1", Z1, A + [("1/L(1)", 1 / L1), ("1/(pi^2 L(1))", 1 / (pi ** 2 * L1)), ("1/(pi^4 L(1))", 1 / (pi ** 4 * L1))])
relation("Z1", Z1, A + [("L(1)", L1), ("L(1)/pi^2", L1 / pi ** 2), ("L(2)", L2), ("L(2)/pi^4", L2 / pi ** 4)])
B = [("1", 1), ("log 2", mp.log(2)), ("log 3", mp.log(3)), ("L(2)", L2), ("pi^2 L(1)", pi ** 2 * L1)]
relation("F0", F0, B)
relation("F0", F0, B + [("pi^2/L(2)", pi ** 2 / L2), ("1/L(1)", 1 / L1), ("1/(pi^2 L(1))", 1 / (pi ** 2 * L1))])
relation("F0", F0, B + [("L(4)/pi^2", L4 / pi ** 2), ("zeta(3)", mp.zeta(3)), ("pi^2", pi ** 2)])
