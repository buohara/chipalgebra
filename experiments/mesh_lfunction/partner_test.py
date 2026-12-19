# Partner numbers on the mesh: phi at the source and at the diagonal neighbour, with their twins
# (one direction taken along a decaying solution, K in place of I), and a search for product relations.
# Stage 0: F0 against Z0 and Z1.  Stage 1: square net at t = 5.  Stage 2: 3D mesh at M = 6.  Stage 3: 4D mesh at M = 8.
# Stage 4: F0 with Euler's constant in every list, against logarithms, values, the partner and slopes.
# Usage: python3 partner_test.py [digits] [file to keep the computed numbers in]
import json, os, sys
import mpmath as mp
mp.mp.dps = int(sys.argv[1]) if len(sys.argv) > 1 else 50
KEEP = sys.argv[2] if len(sys.argv) > 2 else None
pi = mp.pi

def sI(nu, x):                          # exp(-x) I_nu(x)
    if x < 40 + 3 * mp.mp.dps:
        return mp.besseli(nu, x) * mp.exp(-x)
    s = term = mp.mpf(1); k = 0
    while abs(term) > mp.mpf(10) ** (-mp.mp.dps - 5):
        k += 1
        term *= -(4 * nu * nu - (2 * k - 1) ** 2) / (k * 8 * x)
        s += term
    return s / mp.sqrt(2 * pi * x)

sK = lambda nu, x: mp.besselk(nu, x) * mp.exp(x)                    # exp(x) K_nu(x)
def tail(g):                            # integral over 0 < t < infinity for a tail in whole powers, through t = 1/x
    return mp.quad(g, [0, 0.25, 1]) + mp.quad(lambda x: g(1 / x) / x ** 2, [0, 0.01, 0.1, 1])
def tail2(g):                           # the same for a tail in half-whole powers, through t = 1/x^2
    return mp.quad(g, [0, 0.25, 1]) + mp.quad(lambda x: 2 * g(1 / x ** 2) / x ** 3, [0, 0.01, 0.1, 1])
fast = lambda g: mp.quad(g, [0, 0.05, 0.5, 2, 8, 30, mp.inf])      # for an exponential tail

def relation(name, nums, bound=10 ** 4):
    names, vals = zip(*nums)
    r = mp.pslq(list(vals), maxcoeff=bound, maxsteps=4 * 10 ** 5, tol=mp.mpf(10) ** (-mp.mp.dps + 8))
    if r is None:
        print(f"  {name}: no relation among {len(names)} numbers", flush=True); return None
    res = sum(a * v for a, v in zip(r, vals))
    print(f"  {name}: " + " ".join(f"{a:+d}·[{n}]" for a, n in zip(r, names) if a) + f" = 0   (residue {mp.nstr(res, 3)})", flush=True)
    return dict(zip(names, r))

def numbers():
    if KEEP and os.path.exists(KEEP):
        d = json.load(open(KEEP))
        if d["dps"] >= mp.mp.dps:
            return {k: mp.mpf(v) for k, v in d["values"].items()}
    c = 16 * pi ** 2
    v = dict(
        a=fast(lambda t: mp.exp(-t) * sI(0, 2 * t) ** 2), b=fast(lambda t: mp.exp(-t) * sI(1, 2 * t) ** 2),
        a2=fast(lambda t: mp.exp(-5 * t) * sI(0, 2 * t) * sK(0, 2 * t)), b2=fast(lambda t: mp.exp(-5 * t) * sI(1, 2 * t) * sK(1, 2 * t)),
        P0_3=tail2(lambda t: sI(0, 2 * t) ** 3), d3=tail2(lambda t: sI(1, 2 * t) ** 2 * sI(0, 2 * t)),
        P1_3=fast(lambda t: mp.exp(-4 * t) * sI(0, 2 * t) ** 2 * sK(0, 2 * t)),
        Z0=tail(lambda t: sI(0, 2 * t) ** 4), Z1=tail(lambda t: (sI(0, 2 * t) - sI(1, 2 * t)) ** 2 * sI(0, 2 * t) ** 2),
        F0=c * (mp.quad(lambda t: t * sI(0, 2 * t) ** 4, [0, 0.25, 1]) + mp.quad(lambda x: (sI(0, 2 / x) ** 4 / x - x / c) / x ** 2, [0, 0.01, 0.1, 1])),
        T110=fast(lambda t: mp.exp(-4 * t) * sI(1, 2 * t) ** 2 * sI(0, 2 * t) * sK(0, 2 * t)),
        T100=fast(lambda t: mp.exp(-4 * t) * sI(1, 2 * t) * sI(0, 2 * t) ** 2 * sK(0, 2 * t)),
        U=fast(lambda t: mp.exp(-4 * t) * sI(1, 2 * t) * sK(1, 2 * t) * sI(0, 2 * t) ** 2))
    for k in range(4):                  # the twin P1 = int exp(-M t) I0^3 K0 and its derivatives in M, at M = 8
        v[f"J{k}"] = (-1) ** k * fast(lambda t: t ** k * mp.exp(-4 * t) * sI(0, 2 * t) ** 3 * sK(0, 2 * t))
    if KEEP:
        json.dump(dict(dps=mp.mp.dps, values={k: mp.nstr(x, mp.mp.dps) for k, x in v.items()}), open(KEEP, "w"))
    return v

v = numbers()
one, ip, ip2, ip4 = ("1", mp.mpf(1)), ("1/pi", 1 / pi), ("1/pi^2", 1 / pi ** 2), ("1/pi^4", 1 / pi ** 4)

print("stage 1, square net at t = 5")
m = mp.mpf(16) / 25
K, E, Kc, Ec = mp.ellipk(m), mp.ellipe(m), mp.ellipk(1 - m), mp.ellipe(1 - m)
a, b, a2, b2 = v["a"], v["b"], v["a2"], v["b2"]
relation("source", [("pi a", pi * a), ("K", K)])
relation("diagonal", [("pi b", pi * b), ("K", K), ("E", E)])
relation("twin of the source", [("a'", a2), ("K'", Kc)])
relation("twin of the diagonal", [("b'", b2), ("K'", Kc), ("E'", Ec), one])
relation("product relation", [("a b'", a * b2), ("a' b", a2 * b), ("a a'", a * a2), ("a", a), ("a'", a2), one, ip])

print("stage 2, 3D mesh at M = 6")
P0, d3, P1 = v["P0_3"], v["d3"], v["P1_3"]
relation("diagonal", [("phi(1,1,0)", d3), ("P0", P0), ("1/(pi^2 P0)", 1 / (pi ** 2 * P0)), one])
relation("source times twin", [("P0 P1", P0 * P1), ip, ("sqrt2/pi", mp.sqrt(2) / pi), ("sqrt3/pi", mp.sqrt(3) / pi), ("sqrt6/pi", mp.sqrt(6) / pi), one])

print("stage 0")
Z0, Z1, F0 = v["Z0"], v["Z1"], v["F0"]
relation("F0 against Z0 and Z1", [("F0", F0), one, ("Z0", Z0), ("Z1", Z1), ip2, ("pi^2", pi ** 2), ("pi^2 Z0", pi ** 2 * Z0), ("pi^2 Z1", pi ** 2 * Z1),
                                  ("log 2", mp.log(2)), ("log 3", mp.log(3))])

print("stage 3, 4D mesh at M = 8")
P, Pd, Pdd, Pddd = v["J0"], v["J1"], v["J2"], v["J3"]
relation("twin and its first derivative", [("P1", P), ("P1'", Pd), one])
relation("twin, second and third derivative", [("P1", P), ("P1''", Pdd), ("P1'''", Pddd), one, ip2])
for name in ("T110", "T100", "U"):
    relation(f"{name} against the twin", [(name, v[name]), ("P1", P), ("P1''", Pdd), one, ip2])
ten = [("Z0 P1''", Z0 * Pdd), ("Z0 P1", Z0 * P), ("Z0", Z0), ("Z1 P1", Z1 * P), ("F0 P1/pi^2", F0 * P / pi ** 2), ("P1/pi^2", P / pi ** 2),
       ("P1", P), one, ip2, ip4]
relation("product relation, 10 numbers", ten)
G = [("1", mp.mpf(1)), ("Z0", Z0), ("Z1", Z1), ("F0/pi^2", F0 / pi ** 2), ("1/pi^2", 1 / pi ** 2)]
T = [("1", mp.mpf(1)), ("P1", P), ("P1''", Pdd)]
relation("product relation, 16 numbers", [(f"{g} · {q}", gv * qv) for g, gv in G for q, qv in T] + [ip4], bound=10 ** 3)
print("values: P1 =", mp.nstr(P, 30), " P1'' =", mp.nstr(Pdd, 30), " T110 =", mp.nstr(v["T110"], 30), " U =", mp.nstr(v["U"], 30))

# ---------------- stage 4: F0 with Euler's constant.  The definition <1/(k^2 + e)^2> = (-ln e - gamma + F0)/(16 pi^2)
# puts gamma beside F0 by convention, so every list holds gamma as a separate number.
from cypari import pari
pari.allocatemem(10 ** 9); pari(f'default(realprecision, {mp.mp.dps + 10})')
val = lambda e: mp.mpf(str(pari(f'real({e})')))
pari('mf = mfinit([6, 4], 0); f = mfeigenbasis(mf)[1]; L = lfunmf(mf, f)')
d0, d1, d2 = val('lfun(L, 0, 1)'), val('lfun(L, -1, 1)'), val('lfun(L, -2, 1)')
print("stage 3, the twin as a value of the card: P1 - (5/4) L(6.4.a.a, 1) =", mp.nstr(P - 5 * val('lfun(L, 1)') / 4, 3),
      "| Z0 - 3 L(6.4.a.a, 2)/pi^2 =", mp.nstr(Z0 - 3 * val('lfun(L, 2)') / pi ** 2, 3))
print("stage 4, F0 with Euler's constant: F0 - gamma =", mp.nstr(F0 - mp.euler, 30))
p2 = pi ** 2
head = [("F0", F0), ("gamma", mp.euler), one, ("log 2", mp.log(2)), ("log 3", mp.log(3))]
per = [("pi^2", p2), ("pi^2 Z0", p2 * Z0), ("pi^2 Z1", p2 * Z1)]
slo = [("zeta(3)", mp.zeta(3)), ("pi^2 L'(f,0)", p2 * d0), ("pi^2 L'(f,-1)", p2 * d1), ("pi^2 L'(f,-2)", p2 * d2)]
bare = [("zeta(3)/pi^2", mp.zeta(3) / p2), ("L'(f,0)", d0), ("L'(f,-1)", d1), ("L'(f,-2)", d2)]
relation("logarithms", head)
relation("logarithms, values and the partner", head + per)
relation("logarithms and slopes", head + bare)
relation("logarithms and slopes times pi^2", head + [per[0]] + slo)
relation("all with pi^2", head + per + slo, bound=2000)
relation("all", head + per + bare, bound=2000)
