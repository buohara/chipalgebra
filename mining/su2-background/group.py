"""The spread of the numbers: over the primes at one M, and over all M at one prime (Galois, Langlands).

Reads counts.json (collect.py). A piece of the count is divided by its size, and the mean of its 2nd, 4th and 6th
powers is compared with the values for a group:
    two numbers, full group SU(2)                      1, 2, 5
    two numbers with complex multiplication            1, 3, 10
    four numbers, USp(4)                               1, 3, 14
    six or more numbers, full symplectic group         1, 3, 15
The second moment of a sum of independent pieces is the sum of the squares of their multiplicities.
From the split by symmetry (symmetry.py, plus.py):
    T[2][1] = T+ + T-                   two pieces of six or more numbers each:        2, 12, 120
    T[3][1] = T_triv + T_sgn + 2 T_std  one curve (SU(2)) and two large pieces:        6, 107, 3155

Parts:
  1. over the primes 5 <= p < 3000 at M = 8: the identified pieces, then T[2][1], T[3][1] and T[3][1] - T_triv;
  2. over all M modulo p, averaged over the primes 1500 < p < 3000 (weighted form) and 500 < p < 1500 (isotropic);
  3. the second moment over the primes p > 100 at each whole M = 0 .. 12;
  4. the isotropic form of block A at M = 0, where T[3][1] has a term chi(-1) p^2;
  5. the isotropic form of block A, the pieces without M: the weighted formulas of pieces.py with the twist by
     chi(2) on the pieces with an odd number of marked directions (the field of the turns, Q(sqrt 2)):
         T[1][0] = -q^2 - q - q chi(2) a(E1)
         T[2][0] = -chi(-1)(q+1) - 2 q chi(2) a(Ea) - chi(-1) q a(Eb)
         T[3][0] = q^2 - 4q - 1 - 4 chi(2) q - 3 chi(-1)(q+1) - 2 chi(2) q a(E32) - chi(2) a(f).

Run:  python3 mining/su2-background/group.py        (about 30 seconds; needs counts.json)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pieces as P  # noqa: E402

DB = P.DB
pari = P.pari


def moments(x):
    x = np.asarray(x, dtype=float)
    return f"{np.mean(x ** 2):6.3f} {np.mean(x ** 4):8.3f} {np.mean(x ** 6):9.2f}   ({len(x)} values, largest {np.abs(x).max():.2f})"


def triv(p, M, c):
    """T_triv(M) = p * sum over x of chi(-(x^2 - 2(c-8)) ((x-M)^2 - 4))    (symmetry.py)"""
    x = np.arange(p)
    v = (-(x * x - 2 * (c - 8)) * ((x - M) ** 2 - 4)) % p
    ch = np.where(v == 0, 0, np.where(np.array([pow(int(t), (p - 1) // 2, p) for t in v]) == 1, 1, -1))
    return p * int(ch.sum())


if __name__ == "__main__":
    primes = sorted(int(p) for p in DB["12"])
    at8 = P.WINDOW.index(8)
    print("1. over the primes at M = 8:  2nd, 4th, 6th moment")
    big = [p for p in primes if p > 3]
    print("   96.4.a.b (block A, the background)   ", moments([P.F96[p] / p ** 1.5 for p in big]))
    for name, E in (("32.a", P.E32), ("96.a", P.E1[12]), ("1872.d = E_8, block A", P.curve_M(8, 12)),
                    ("40.a", P.E1[20]), ("4400.c = E_8, block B", P.curve_M(8, 20))):
        print(f"   {name:37s}", moments([int(pari.ellap(E.E, p)) / p ** 0.5 for p in big if E.good(p)]))
    E0 = {c: P.Curve(f"y^2+(x^2-{2 * (c - 8)})*((x-8)^2-4)") for c in (12, 20)}
    print("   5152.e = E0_8, block A                ", moments([int(pari.ellap(E0[12].E, p)) / p ** 0.5 for p in big if E0[12].good(p)]))
    W = [-P.W20(p, 1, DB["20"][str(p)]["T0"][3]) / p ** 1.5 for p in big if p > 5]
    print("   the four numbers W (block B)         ", moments(W))
    for c in (12, 20):
        d = DB[str(c)]
        good = [p for p in big if p > 100]
        t21 = [d[str(p)]["T1"][2][at8] / p ** 1.5 for p in good]
        t31 = [d[str(p)]["T1"][3][at8] / p ** 1.5 for p in good]
        rest = [(d[str(p)]["T1"][3][at8] - triv(p, 8, c)) / p ** 1.5 for p in good]
        print(f"   block c = {c}: T[2][1](8)              ", moments(t21))
        print(f"   block c = {c}: T[3][1](8)              ", moments(t31))
        print(f"   block c = {c}: T[3][1](8) - T_triv(8)  ", moments(rest), " expected second moment 5")

    print("2. over all M modulo p, averaged over the primes:  2nd, 4th, 6th moment and the largest size")
    for key, lo in (("12", 1500), ("20", 1500), ("iso24", 500), ("iso40", 500)):
        d = DB[key]
        ps = [p for p in sorted(int(p) for p in d) if p > lo]
        for j, name in ((1, "T[1][1]"), (2, "T[2][1]"), (3, "T[3][1]")):
            v = np.array([d[str(p)]["vert"][j] for p in ps])
            print(f"   {key:6s} {name}: {v[:, 1].mean():6.3f} {v[:, 2].mean():8.3f} {v[:, 3].mean():9.2f}"
                  f"   largest {v[:, 4].max():.2f}   ({len(ps)} primes)")
        cross = np.mean([d[str(p)]["cross"] for p in ps])
        print(f"   {key:6s} mean of T[2][1] T[3][1] / p^3: {cross:+.4f}")
    print("   expected: T[1][1] 1, 3, 15;  T[2][1] 2, 12, 120;  T[3][1] 6, 107, 3155")

    print("3. second moment over the primes p > 100 at each whole M = 0 .. 12")
    for key in ("12", "20", "iso24", "iso40"):
        d = DB[key]
        ps = [p for p in sorted(int(p) for p in d) if p > 100]
        for j, name in ((2, "T[2][1]"), (3, "T[3][1]")):
            row = []
            for M in range(13):
                i = P.WINDOW.index(M)
                row.append(np.mean([(d[str(p)]["T1"][j][i] / p ** 1.5) ** 2 for p in ps]))
            print(f"   {key:6s} {name}: " + " ".join(f"{v:6.1f}" for v in row))
    print("4. isotropic form, block A, M = 0")
    d = DB["iso24"]
    ps = [p for p in sorted(int(p) for p in d) if p > 100]
    i0 = P.WINDOW.index(0)
    x = [(d[str(p)]["T1"][3][i0] - P.chi(-1, p) * p * p) / p ** 1.5 for p in ps]
    print("   (T[3][1](0) - chi(-1) p^2) / p^1.5:   ", moments(x))
    print("5. isotropic form, block A: the pieces without M, with the twist by chi(2)")
    ps = [p for p in sorted(int(p) for p in d) if p > 3]
    ok = [0, 0, 0]
    plain = 0
    for p in ps:
        T0 = d[str(p)]["T0"]
        x1, x2 = P.chi(-1, p), P.chi(2, p)
        a = lambda E: int(pari.ellap(E.E, p))
        ok[0] += int(T0[1] == -p * p - p - p * x2 * a(P.E1[12]))
        ok[1] += int(T0[2] == -x1 * (p + 1) - 2 * p * x2 * a(P.EA[12]) - x1 * p * a(P.EB[12]))
        plain += int(T0[2] == -x1 * (p + 1) - 2 * p * a(P.EA[12]) - x1 * p * a(P.EB[12]))
        ok[2] += int(T0[3] == p * p - 4 * p - 1 - 4 * x2 * p - 3 * x1 * (p + 1) - 2 * x2 * p * a(P.E32) - x2 * P.F96[p])
    print(f"   T[1][0]: {ok[0]} of {len(ps)} primes;  T[2][0]: {ok[1]} of {len(ps)} (without the twist: {plain});"
          f"  T[3][0]: {ok[2]} of {len(ps)}")
