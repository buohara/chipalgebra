"""Task 4: the Green function at the origin (outside the band) and the density of states (inside), against the
periods of the curves found in per_prime.py.

Direct sums.
    Green function   G(t) = average over real waves of 1 / (t - tau): a sum over a grid of 200^3 waves. Outside the
                     band the summand is smooth and periodic, so the sum is exact to about 14 digits.
    density of states, bcu   tau = 8 cos a cos b cos c. The plane part v = cos a cos b has density
                     (2/pi^2) K(1 - v^2); the third wave gives 1 / (pi sqrt(64 v^2 - t^2)). One integral over v.
    density of states, fcu   tau = n - 3 + 2 sqrt(n) cos(c - c0), n = |1 + e^(ia) + e^(ib)|^2. The plane part
                     r = sqrt(n) has the density g(r) of the honeycomb band; the third wave gives
                     1 / (pi sqrt(((r+1)^2 - E^2)(E^2 - (r-1)^2))) with E^2 = t + 4. One integral over r.
    Both densities are checked against a count of grid waves in a thin shell of energy (two digits).

Numbers of the curve. For each root h of the polynomial of the family the curve with j = j6(h) has a lattice of
periods and a discriminant D. The product  W = (period) x |D|^(1/12)  does not depend on the model of the
curve (a change of model by u multiplies the period by u and D by u^-12). The tests:

    outside   bcu   4 pi^2 |G| |t|^(1/3)     = W^2                      one curve, j = (t^2-16)^3 / t^2
              fcu   4 pi^2 |G| |t + 4|^(1/3) = W_1 W_2                  the two roots h
              pcu   (4 pi^2 G)^2             = W_1 W_2 W_3 W_4          the four roots h
    inside    bcu   4 pi^3 rho |t|^(1/3)     = |Re or Im of w^2| |D|^(1/6)        w a period
              fcu   4 pi^3 rho |t + 4|^(1/3) = |Re(a conj(b))| |D|^(1/6)     for 0 < t < 12, a and b periods
                                             = W_1 W_2 / 2                  for -4 < t < 0
    Re(a conj(b)) is the dot product of the two periods as vectors in the plane. The periods a, b are sought among
    m w1 + n w2 with |m|, |n| <= 3 (PARI's basis w1, w2 changes with t), and only the ratio 1 is accepted.
At each real root the period is the real one or the imaginary one; every choice is tried and a test passes when
one choice gives the ratio 1 to nine digits. For bcu the Green function is also compared with the periods of the
LMFDB curve: G pi^2 / (sqrt(D) w^2) is kept when it is a simple fraction to nine digits.

Run:  python3 mining/crystals-3d/readings.py        (about 90 seconds)
"""
import itertools
import json
import math
import os
import sys
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
from route.read import rational  # noqa: E402
import cypari  # noqa: E402

pari = cypari.pari
pari.allocatemem(10 ** 9)
mp.mp.dps = 18
TOL = 1e-9

TAU = {"pcu": lambda a, b, c: 2 * (np.cos(a) + np.cos(b) + np.cos(c)),
       "bcu": lambda a, b, c: 8 * np.cos(a) * np.cos(b) * np.cos(c),
       "fcu": lambda a, b, c: 4 * (np.cos(a) * np.cos(b) + np.cos(b) * np.cos(c) + np.cos(a) * np.cos(c))}


# ------------------------------------------------------------------------------------------ direct sums
def green(fam, t, n=200):
    a = (np.arange(n) + 0.5) * 2 * np.pi / n
    A, B = np.meshgrid(a, a, indexing="ij")
    return sum(float(np.sum(1.0 / (t - TAU[fam](A, B, c)))) for c in a) / n ** 3


def shell(fam, t, n=360, width=0.03):
    """density of states by counting grid waves with |tau - t| < width"""
    a = (np.arange(n) + 0.5) * 2 * np.pi / n
    A, B = np.meshgrid(a, a, indexing="ij")
    cnt = sum(int(np.count_nonzero(np.abs(TAU[fam](A, B, c) - t) < width)) for c in a)
    return cnt / n ** 3 / (2 * width)


def dos_bcu(t):
    t = mp.mpf(abs(t))
    f = lambda v: 2 * (2 / mp.pi ** 2) * mp.ellipk(1 - v * v) / (mp.pi * mp.sqrt(abs(64 * v * v - t * t)))
    return float(mp.quad(f, [t / 8, (t / 8 + 1) / 2, 1]))


def honeycomb(r):
    """density of r = |1 + e^(ia) + e^(ib)| over the waves of the plane, 0 < r < 3; its integral is 1"""
    z0 = (1 + r) ** 2 - (r * r - 1) ** 2 / 4 if r <= 1 else 4 * r
    comp = abs(r - 1) ** 3 * (r + 3) / (4 * z0)                      # 1 - m in factored form
    K = mp.ellipk(1 - comp) if comp > mp.mpf(10) ** -12 else (mp.log(4 / mp.sqrt(comp)) if comp > 0 else mp.mpf(0))
    return (2 * r / mp.pi ** 2) / mp.sqrt(z0) * K


def dos_fcu(t):
    E = mp.sqrt(mp.mpf(t) + 4)
    lo, hi = abs(E - 1), min(mp.mpf(3), E + 1)
    f = lambda r: honeycomb(r) / (mp.pi * mp.sqrt(abs((r + 1 - E) * (r + 1 + E) * (E - r + 1) * (E + r - 1))))
    pts = sorted({lo, hi} | ({mp.mpf(1)} if lo < 1 < hi else set()))
    full = [pts[0]]
    for u, v in zip(pts, pts[1:]):
        full += [(u + v) / 2, v]
    return float(mp.re(mp.quad(f, full)))


# ------------------------------------------------------------------------------------------ periods
pari("j6(h) = (h+6)^3*(h^3+18*h^2+84*h+24)^3/(h*(h+8)^3*(h+9)^2);")
pari("""nfperiods(pol) = { my(nf = nfinit(pol), E = ellinit(ellfromj(j6(Mod(y, pol))), nf));
   [E.omega, nf.roots, nfeltembed(nf, E.disc), nf.sign] }""")


def curves_at_roots(pol):
    """for every root h of the polynomial (one of each complex pair): (h, w1, w2, D) of the curve with j = j6(h)"""
    y = sp.Symbol("y")
    out = []
    for fac, mult in sp.factor_list(sp.Poly(pol, y).as_expr())[1]:
        for _ in range(mult):
            if sp.degree(fac, y) == 1:
                h = sp.solve(fac, y)[0]
                E = pari(f"ellinit(ellfromj(j6({h})))")
                om = E.omega()
                out.append((complex(float(h)), complex(om[0]), complex(om[1]), complex(float(E.disc()))))
            else:
                res = pari(f"nfperiods({str(fac).replace('**', '^')})")
                for k in range(len(res[0])):
                    out.append((complex(res[1][k]), complex(res[0][k][0]), complex(res[0][k][1]), complex(res[2][k])))
    return out


def polynomial(fam, t):
    y = sp.Symbol("y")
    if fam == "fcu":
        return y ** 2 + (12 + t) * y + 36 + 9 * t
    return (y + 6) ** 2 * (y + 12) ** 2 - t * t * y * (y + 8) * (y + 9)


def real_choices(w1, w2):
    """the real period and the imaginary period of a real curve, as sizes"""
    imag = w2 if abs(w2.real) < 1e-12 * abs(w2) else 2 * w2 - w1
    return [abs(w1), abs(imag)]


def best(target, candidates):
    """the candidate (name, value) whose ratio to the target is nearest 1"""
    name, val = min(candidates, key=lambda nv: abs(target / nv[1] - 1))
    return name, target / val


def bcu_curve(t, least=False):
    E = pari(f"ellinit(ellfromj({Fraction((t * t - 16) ** 3, t * t)}))")
    if least:
        E = pari("ellminimalmodel")(pari.ellinit(pari.elltwist(E, pari.ellminimaltwist(E, 1))))
    om = E.omega()
    return complex(om[0]), complex(om[1]), float(E.disc()), E


# ------------------------------------------------------------------------------------------ the tests
def outside():
    rows = []
    cases = [("bcu", t) for t in range(9, 25)] + [("fcu", t) for t in list(range(-13, -4)) + list(range(13, 38))] \
        + [("pcu", t) for t in range(7, 25)]
    for fam, t in cases:
        G = green(fam, t)
        row = {"family": fam, "t": t, "Green function at the origin": G}
        if fam == "bcu":
            w1, w2, D, _ = bcu_curve(t)
            cands = [(nm, v * v * abs(D) ** (1 / 6)) for nm, v in zip(("real period", "imaginary period"), real_choices(w1, w2))]
            name, ratio = best(4 * math.pi ** 2 * abs(G) * abs(t) ** (1 / 3), cands)
            row.update({"test": "4 pi^2 |G| |t|^(1/3) / W^2", "period": name, "ratio": ratio})
            # the LMFDB curve: G pi^2 / (sqrt(D) w^2) as a fraction
            v1, v2, _, _ = bcu_curve(t, least=True)
            Dk = int(pari.coredisc(t * t - 64))
            for nm, v in zip(("real period", "imaginary period"), real_choices(v1, v2)):
                r = rational(G * math.pi ** 2 / (math.sqrt(abs(Dk)) * v * v))
                if r is not None and r.numerator * r.denominator <= 1000:
                    row["LMFDB curve"] = {"G pi^2 / (sqrt(D) w^2)": str(r), "w": nm, "D": Dk}
                    break
        else:
            cur = curves_at_roots(polynomial(fam, t))
            sizes = [[c * abs(D) ** (1 / 12) for c in real_choices(w1, w2)] for _, w1, w2, D in cur]
            cands = [(ch, math.prod(sizes[i][ch[i]] for i in range(len(cur)))) for ch in itertools.product(range(2), repeat=len(cur))]
            if fam == "fcu":
                target, test = 4 * math.pi ** 2 * abs(G) * abs(t + 4) ** (1 / 3), "4 pi^2 |G| |t+4|^(1/3) / (W_1 W_2)"
            else:
                target, test = (4 * math.pi ** 2 * G) ** 2, "(4 pi^2 G)^2 / (W_1 W_2 W_3 W_4)"
            name, ratio = best(target, cands)
            row.update({"test": test, "roots h": [round(h.real, 6) for h, _, _, _ in cur],
                        "periods (0 real, 1 imaginary)": list(name), "ratio": ratio})
        row["passes"] = abs(row["ratio"] - 1) < TOL
        rows.append(row)
        print(f"{fam} t = {t:3d}  G = {G:.14f}  {row['test']} = {row['ratio']:.13f}  {'pass' if row['passes'] else 'FAIL'}"
              + (f"   LMFDB curve: {row['LMFDB curve']}" if "LMFDB curve" in row else ""), flush=True)
    return rows


def inside():
    rows = []
    for t in range(1, 8):
        rho = dos_bcu(t)
        w1, w2, D, _ = bcu_curve(t)
        target = 4 * math.pi ** 3 * rho * abs(t) ** (1 / 3) / abs(D) ** (1 / 6)
        cands = []
        for m, n in itertools.product(range(-2, 3), repeat=2):
            w = m * w1 + n * w2
            if (m, n) > (0, 0):
                for nm, v in (("Re", abs((w * w).real)), ("Im", abs((w * w).imag))):
                    if v > 1e-12:
                        cands.append(((nm, m, n), v))
        name, ratio = best(target, cands)
        row = {"family": "bcu", "t": t, "density of states": rho, "count of grid waves": shell("bcu", t),
               "test": "4 pi^3 rho |t|^(1/3) / (|part of w^2| |D|^(1/6))", "w = m w1 + n w2 and the part": list(name),
               "ratio": ratio, "passes": abs(ratio - 1) < TOL}
        rows.append(row)
        print(f"bcu t = {t:3d}  rho = {rho:.14f} (grid {row['count of grid waves']:.4f})  ratio = {ratio:.13f} with {name}  "
              f"{'pass' if row['passes'] else 'FAIL'}", flush=True)
    for t in [-3, -2, -1] + list(range(1, 12)):
        rho = dos_fcu(t)
        cur = curves_at_roots(polynomial("fcu", t))
        target = 4 * math.pi ** 3 * rho * abs(t + 4) ** (1 / 3)
        if len(cur) == 1:                                    # one pair of complex roots
            _, w1, w2, D = cur[0]
            vecs = [(m, n) for m, n in itertools.product(range(-3, 4), repeat=2) if (m, n) > (0, 0)]
            cands = []
            for (m1, n1), (m2, n2) in itertools.combinations_with_replacement(vecs, 2):
                v = abs(((m1 * w1 + n1 * w2) * (m2 * w1 + n2 * w2).conjugate()).real)
                if v > 1e-12:
                    cands.append((((m1, n1), (m2, n2)), v * abs(D) ** (1 / 6)))
            test = "4 pi^3 rho |t+4|^(1/3) / (|Re(a conj(b))| |D|^(1/6)), a and b periods"
        else:
            sizes = [[c * abs(D) ** (1 / 12) for c in real_choices(w1, w2)] for _, w1, w2, D in cur]
            cands = [(ch, sizes[0][ch[0]] * sizes[1][ch[1]] / 2) for ch in itertools.product(range(2), repeat=2)]
            test = "4 pi^3 rho |t+4|^(1/3) / (W_1 W_2 / 2)"
        name, ratio = best(target, cands)
        row = {"family": "fcu", "t": t, "density of states": rho, "count of grid waves": shell("fcu", t), "test": test,
               "choice": list(name), "ratio": ratio, "passes": abs(ratio - 1) < TOL}
        rows.append(row)
        print(f"fcu t = {t:3d}  rho = {rho:.14f} (grid {row['count of grid waves']:.4f})  {test} = {ratio:.13f} with {name}  "
              f"{'pass' if row['passes'] else 'FAIL'}", flush=True)
    return rows


def main():
    out = {"outside the band": outside(), "inside the band": inside()}
    summary = {}
    for where in out:
        for fam in ("bcu", "fcu", "pcu"):
            rows = [r for r in out[where] if r["family"] == fam]
            if rows:
                summary[f"{fam}, {where}"] = {"test": sorted({r["test"] for r in rows}), "pass": sum(r["passes"] for r in rows), "tried": len(rows),
                                              "largest distance of a passing ratio from 1": max([abs(r["ratio"] - 1) for r in rows if r["passes"]] or [None])}
    lm = [r for r in out["outside the band"] if r["family"] == "bcu"]
    summary["bcu, outside the band, LMFDB curve"] = {"test": "G pi^2 / (sqrt(D) w^2) is a fraction with numerator x denominator <= 1000",
                                                     "pass": sum("LMFDB curve" in r for r in lm), "tried": len(lm)}
    out["summary"] = summary
    for k, v in summary.items():
        print(k, v)
    json.dump(out, open(os.path.join(HERE, "readings.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
