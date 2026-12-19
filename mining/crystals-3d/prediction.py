"""Task 6: predictions for the hopping band of the diamond net (the net of silicon), read from its row first and
then computed directly.

The row. Diamond is the fcu family at t = E^2 - 4. The curve at t has j = j6(h), h^2 + (12 + t) h + 36 + 9 t = 0,
and W = |period| x |discriminant|^(1/12).

A. Transitions. The special values of fcu are -4 (line), 0 and 12. The row therefore says: the two bands touch at
   E = 0, the saddle energies are E = +-2, the band edges are E = +-4. Direct: the critical points of the band
   E(k) = |1 + e^(ia) + e^(ib) + e^(ic)| on real waves.
B. Density of states at energies that were not used to find the readings (E = 5/2, 7/2; readings.py used whole
   t only). For 0 < t < 12 the roots h are complex and
       rho_fcu(t) = |a . b| |D|^(1/6) / (4 pi^3 (t + 4)^(1/3)),      rho_dia(E) = E rho_fcu(E^2 - 4)   (per vertex),
   where (a, b) is the shortest basis of the period lattice with |a|^2 = 3 |b|^2 and a . b is the dot product in
   the plane.
   This rule for the basis is fixed before the direct value is computed; it is first checked at t = 1 .. 11.
C. Green function at the origin outside the band, at E = 9/2 and 7 (t = 65/4 and 45, not used before):
       G_dia(E) = E G_fcu(E^2 - 4),      4 pi^2 G_fcu |t + 4|^(1/3) = W_1 W_2,
   where at the two real roots the periods are chosen so that the ratios (other period / chosen period) are in
   proportion 1 : 3, the smaller ratio at the root h between -12 and -8. Direct: the average of E / (E^2 - |f|^2) over a grid of real waves.

Run:  python3 mining/crystals-3d/prediction.py        (about 15 seconds; needs nothing but the folder)
"""
import itertools
import json
import math
import os
import sys
from fractions import Fraction

import numpy as np
from scipy import optimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
import readings as R  # noqa: E402

pari = R.pari
pari("""nfperiods_scaled(pol, d) = { my(nf = nfinit(pol), E = ellinit(ellfromj(j6(Mod(y, pol) / d)), nf));
   [E.omega, nf.roots, nfeltembed(nf, E.disc)] }""")


def curves(t):
    """the curves at the roots h of h^2 + (12 + t) h + 36 + 9 t for a fraction t: [(h, w1, w2, D)]"""
    t = Fraction(t)
    d = t.denominator
    b, c = (12 + t) * d, (36 + 9 * t) * d * d                    # y = d h:  y^2 + b y + c = 0
    disc = b * b - 4 * c
    root = math.isqrt(abs(disc.numerator)) if disc.denominator == 1 else 0
    if disc.denominator == 1 and disc > 0 and root * root == disc.numerator:
        out = []
        for s in (1, -1):
            h = Fraction(-b + s * root, 2) / d
            E = pari(f"ellinit(ellfromj(j6({h})))")
            om = E.omega()
            out.append((complex(float(h)), complex(om[0]), complex(om[1]), complex(float(E.disc()))))
        return out
    res = pari(f"nfperiods_scaled(y^2 + ({b})*y + ({c}), {d})")
    return [(complex(res[1][k]) / d, complex(res[0][k][0]), complex(res[0][k][1]), complex(res[2][k])) for k in range(len(res[0]))]


def dos_from_row(t):
    """the density of states of fcu at 0 < t < 12 from the curve; None unless the rule gives one value"""
    (h, w1, w2, D), = curves(t)
    area = abs((w1 * w2.conjugate()).imag)
    vecs = [m * w1 + n * w2 for m, n in itertools.product(range(-4, 5), repeat=2) if (m, n) != (0, 0)]
    pairs = [(a, b) for a, b in itertools.product(vecs, repeat=2)
             if abs(abs(a) ** 2 / abs(b) ** 2 - 3) < 1e-9 and abs(abs((a * b.conjugate()).imag) / area - 1) < 1e-9]
    if not pairs:
        return None, 0
    shortest = min(abs(b) for _, b in pairs)                       # the shortest basis of this kind
    dots = [abs((a * b.conjugate()).real) for a, b in pairs if abs(abs(b) / shortest - 1) < 1e-9]
    if len({round(d / area, 8) for d in dots}) != 1:               # rounding only to compare; the value is kept exact
        return None, len({round(d / area, 8) for d in dots})
    dot = dots[0]
    return dot * abs(D) ** (1 / 6) / (4 * math.pi ** 3 * abs(float(t) + 4) ** (1 / 3)), 1


def green_from_row(t):
    """the Green function of fcu outside the band from the curve; None unless the rule gives one value"""
    cur = curves(t)
    sizes = [[c * abs(D) ** (1 / 12) for c in R.real_choices(w1, w2)] for _, w1, w2, D in cur]
    inner = [-12 <= h.real <= -8 for h, _, _, _ in cur]            # the root between the special points -12 and -8
    if sorted(inner) != [False, True]:
        return None, 0
    k = inner.index(True)
    vals = []
    for i, j in itertools.product(range(2), repeat=2):
        r = [sizes[0][1 - i] / sizes[0][i], sizes[1][1 - j] / sizes[1][j]]
        if abs(r[1 - k] / r[k] - 3) < 1e-9:                        # the other root has three times the ratio
            vals.append(sizes[0][i] * sizes[1][j])
    if len(vals) != 1:
        return None, len(vals)
    return vals[0] / (4 * math.pi ** 2 * abs(float(t) + 4) ** (1 / 3)), 1


# ---------------------------------------------------------------------------------------- direct, on the diamond net
def f_abs2(a, b, c):
    return np.abs(1 + np.exp(1j * a) + np.exp(1j * b) + np.exp(1j * c)) ** 2


def diamond_shell(E, n=360, width=0.01):
    """density of states per vertex of the two bands +-|f| by counting grid waves with | |f| - E | < width"""
    a = (np.arange(n) + 0.5) * 2 * np.pi / n
    A, B = np.meshgrid(a, a, indexing="ij")
    cnt = sum(int(np.count_nonzero(np.abs(np.sqrt(f_abs2(A, B, c)) - E) < width)) for c in a)
    return 0.5 * cnt / n ** 3 / (2 * width)


def diamond_green(E, n=200):
    a = (np.arange(n) + 0.5) * 2 * np.pi / n
    A, B = np.meshgrid(a, a, indexing="ij")
    return sum(float(np.sum(E / (E * E - f_abs2(A, B, c)))) for c in a) / n ** 3


def diamond_critical():
    """energies of the critical points of the band |f| on real waves, with the signs of the curvatures"""
    g = lambda v: 3 + 2 * (np.cos(v[0]) + np.cos(v[1]) + np.cos(v[2]) + np.cos(v[0] - v[1]) + np.cos(v[1] - v[2]) + np.cos(v[0] - v[2])) + 1
    grad = lambda v: -2 * np.array([np.sin(v[0]) + np.sin(v[0] - v[1]) + np.sin(v[0] - v[2]),
                                    np.sin(v[1]) - np.sin(v[0] - v[1]) + np.sin(v[1] - v[2]),
                                    np.sin(v[2]) - np.sin(v[1] - v[2]) - np.sin(v[0] - v[2])])

    def hess(v):
        e = 1e-5
        return np.array([(grad(v + e * np.eye(3)[k]) - grad(v - e * np.eye(3)[k])) / (2 * e) for k in range(3)])
    found = {}
    for start in itertools.product(np.linspace(-3, 3, 7), repeat=3):
        sol, _, ok, _ = optimize.fsolve(grad, np.array(start) + 0.07, full_output=True, xtol=1e-13)
        if ok != 1 or np.linalg.norm(grad(sol)) > 1e-9:
            continue
        val = g(sol)
        ev = np.linalg.eigvalsh(hess(sol))
        sig = (int(np.sum(ev < -1e-4)), int(np.sum(np.abs(ev) <= 1e-4)), int(np.sum(ev > 1e-4)))
        found.setdefault(round(math.sqrt(max(val, 0.0)), 5), set()).add(sig)
    return found


def main():
    out = {}
    # ---- A
    print("A. predicted from the row: bands touch at E = 0, saddle energies E = 2, band edges E = 4 (and the mirror energies)")
    crit = diamond_critical()
    kinds = {}
    for E, sigs in sorted(crit.items()):
        saddle = any(neg and pos for neg, _, pos in sigs)
        kinds[E] = "saddle" if saddle else ("maximum" if all(pos == 0 for _, _, pos in sigs) else "minimum")
        if any(zero for _, zero, _ in sigs):
            kinds[E] += ", along lines"
    print("   direct, critical points of |f| on real waves:", kinds)
    out["A"] = {"predicted": {"0": "bands touch", "2": "saddle energy", "4": "band edge"}, "direct": {str(k): v for k, v in kinds.items()},
                "holds": sorted(kinds) == [0.0, 2.0, 4.0] and kinds[2.0].startswith("saddle") and kinds[4.0].startswith("maximum")}
    # ---- the rules checked where the readings were found
    okB = sum(1 for t in range(1, 12) if dos_from_row(t)[0] is not None and abs(dos_from_row(t)[0] / R.dos_fcu(t) - 1) < 1e-9)
    okC = 0
    for t in list(range(13, 38)) + list(range(-13, -4)):
        g0 = green_from_row(t)[0]
        okC += g0 is not None and abs(g0 / abs(R.green("fcu", t, 120)) - 1) < 1e-9
    print(f"   the basis rule gives the measured density at {okB} of 11 whole t; the 1:3 rule gives the measured Green function at {okC} of 34 whole t")
    out["rules at whole t"] = {"density, basis rule": [okB, 11], "Green function, 1:3 rule": [okC, 34]}
    # ---- B
    out["B"] = []
    for E in (Fraction(5, 2), Fraction(7, 2)):
        t = E * E - 4
        pred, nvals = dos_from_row(t)
        if pred is None:
            print(f"B. E = {E}: the rule gives {nvals} values; no prediction")
            out["B"].append({"E": str(E), "prediction": None})
            continue
        pred_dia = float(E) * pred
        print(f"B. E = {E} (t = {t}): predicted density of states per vertex {pred_dia:.12f}")
        direct = float(E) * R.dos_fcu(float(t))
        count = diamond_shell(float(E))
        print(f"   direct: integral over the waves {direct:.12f}; count of grid waves in a shell {count:.5f}; "
              f"predicted / direct = {pred_dia / direct:.12f}")
        out["B"].append({"E": str(E), "t": str(t), "predicted": pred_dia, "direct integral": direct, "count of grid waves": count,
                         "ratio": pred_dia / direct, "holds": abs(pred_dia / direct - 1) < 1e-9})
    # ---- C
    out["C"] = []
    for E in (Fraction(9, 2), Fraction(7)):
        t = E * E - 4
        pred, nvals = green_from_row(t)
        if pred is None:
            print(f"C. E = {E}: the rule gives {nvals} values; no prediction")
            out["C"].append({"E": str(E), "prediction": None})
            continue
        pred_dia = float(E) * pred
        print(f"C. E = {E} (t = {t}): predicted Green function at the origin {pred_dia:.14f}")
        direct = diamond_green(float(E))
        print(f"   direct: sum over 200^3 waves {direct:.14f}; predicted / direct = {pred_dia / direct:.14f}")
        out["C"].append({"E": str(E), "t": str(t), "predicted": pred_dia, "direct": direct, "ratio": pred_dia / direct,
                         "holds": abs(pred_dia / direct - 1) < 1e-9})
    json.dump(out, open(os.path.join(HERE, "prediction.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
