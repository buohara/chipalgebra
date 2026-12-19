"""Four further checks for the space nets. Writes extras.json.

1. relation    The relation between the pcu and fcu families, t_pcu^2 = t_fcu (12 - t_fcu) / (t_fcu + 4), is the curve
               y^2 = x (12 - x)(x + 4) with x = t_fcu, y = t_pcu (t_fcu + 4). Its points in fractions are listed.
2. degree3     The degree-3 L-function where it is the plain symmetric square of a curve over the rationals (bcu at
               t = 10 and 17, fcu at t = 16): conductor, check of the functional equation, and its values at s = 1 and
               s = 2 against the Green function.
3. lvalues     bcu outside the band: the Green function against the values at s = 1 of the curve and of its twist
               by D (D the discriminant of the field of sqrt(t^2 - 64)). The pair of twists (E_d, E_dD) of least
               conductor whose real periods give G is found first; the sign of each functional equation says
               whether the value at s = 1 can be other than zero.
4. moments     The group. x_p = (sum of the three numbers at p) / p, from the counts themselves for p < 2000, and
               its moments. The orthogonal group in three dimensions gives 0, 1, 0, 3 (0, 1, 1, 3 for the rotations
               alone), and a curve with complex multiplication gives second moment 2.

Run:  python3 mining/crystals-3d/extras.py        (about 40 seconds; needs readings.json)
"""
import itertools
import json
import math
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
import per_prime as PP  # noqa: E402
import readings as R  # noqa: E402
from route.read import rational  # noqa: E402

pari = R.pari
mini = pari("(E)->ellinit(ellminimalmodel(E))")
SPECIAL = {"pcu": (-6, -2, 2, 6), "bcu": (-8, 0, 8), "fcu": (-4, 0, 12)}


# ------------------------------------------------------------------------------------------------------ 1. relation
def relation():
    E = pari("ellinit([0, 8, 0, -48, 0])")                         # y^2 = X^3 + 8 X^2 - 48 X with X = -x
    rank = [int(v) for v in pari.ellrank(E)[:2]]
    tors = pari.elltors(E)
    gens = list(tors[2])
    orders = [int(v) for v in tors[1]]
    pts = set()
    for ks in itertools.product(*[range(o) for o in orders]):
        P = pari("[0]")
        for k, g in zip(ks, gens):
            P = pari.elladd(E, P, pari.ellmul(E, g, k))
        if len(P) == 2:
            pts.add((-int(P[0]), int(P[1])))
    pairs = sorted((x, (str(Fraction(y, x + 4)) if x != -4 else "none")) for x, y in pts)
    out = {"curve": "y^2 = x (12 - x)(x + 4), x = t_fcu, y = t_pcu (t_fcu + 4)",
           "conductor": int(pari.ellglobalred(E)[0]), "rank, lower and upper bound": rank,
           "points of finite order": int(tors[0]), "points (t_fcu, t_pcu)": pairs}
    print("1. relation curve: conductor", out["conductor"], "rank bounds", rank, "torsion", int(tors[0]))
    print("   points in fractions (t_fcu, t_pcu):", pairs)
    return out


# ------------------------------------------------------------------------------------------------------- 2. degree 3
def green_value(fam, t):
    rd = json.load(open(os.path.join(HERE, "readings.json")))
    return next(r["Green function at the origin"] for r in rd["outside the band"] if r["family"] == fam and r["t"] == t)


def degree3():
    out = []
    for fam, t, ainvs, lab in (("bcu", 10, [0, 0, 0, -7, -6], "40.a"), ("bcu", 17, None, "17.a"), ("fcu", 16, None, "20.a")):
        if ainvs is None:
            E = PP.minimal_twist(pari(f"({t}^2-16)^3/{t}^2") if fam == "bcu" else pari("j6(-10)"))[2]
        else:
            E = pari.ellinit(ainvs)
        E = mini(E)
        L = pari.lfunsympow(E, 2)
        N = int(pari.lfunparams(L)[0])
        bits = int(pari.lfuncheckfeq(L))
        G = green_value(fam, t)
        om = E.omega()
        area = abs(float(om[0]) * complex(om[1]).imag)
        vals = {s: float(pari.lfun(L, s)) for s in (1, 2)}
        fits = []
        for s in (1, 2):
            for k in range(-3, 4):
                r = rational(G * math.pi ** k / vals[s], height=1000)
                if r is not None:
                    fits.append(f"G pi^{k} / L({s}) = {r}")
        r_area = rational(vals[2] * N / (math.pi * area), height=100000)
        row = {"family": fam, "t": t, "curve": lab, "conductor of the degree-3 L-function": N,
               "functional equation, bits": bits, "L(1)": vals[1], "L(2)": vals[2], "Green function": G,
               "G against L(1), L(2) with powers of pi": fits or "no simple fraction",
               "L(2) x conductor / (pi x area of the period lattice)": str(r_area) if r_area is not None else vals[2] * N / (math.pi * area)}
        out.append(row)
        print(f"2. {fam} t = {t}: symmetric square of {lab}, conductor {N}, functional equation to {bits} bits; "
              f"G against L(1), L(2): {row['G against L(1), L(2) with powers of pi']}; "
              f"L(2) N / (pi area) = {row['L(2) x conductor / (pi x area of the period lattice)']}")
    return out


# -------------------------------------------------------------------------------------------------------- 3. lvalues
def squarefree_divisors(n):
    ps = [int(p) for p in pari.factor(abs(n))[0]]
    out = set()
    for k in range(len(ps) + 1):
        for c in itertools.combinations(ps, k):
            m = int(np.prod(c)) if c else 1
            out.update((m, -m))
    return sorted(out, key=abs)


def lvalues():
    rows = []
    for t in range(9, 25):
        G = green_value("bcu", t)
        D = int(pari.coredisc(t * t - 64))
        base = mini(PP.minimal_twist(pari(f"({t}^2-16)^3/{t}^2"))[2])
        cands = []
        for dd in squarefree_divisors(6 * t * (t * t - 64) * (t * t - 16)):
            d = int(pari.coredisc(dd))
            E1 = mini(pari.ellinit(pari.elltwist(base, d))) if d != 1 else base
            E2 = mini(pari.ellinit(pari.elltwist(E1, D))) if D != 1 else E1
            r = rational(G * math.pi ** 2 / (float(E1.omega()[0]) * float(E2.omega()[0])), height=5000)
            if r is not None:
                cands.append((int(pari.ellglobalred(E1)[0]) + int(pari.ellglobalred(E2)[0]), abs(d), d, E1, E2, r))
        if not cands:
            rows.append({"t": t, "D": D, "period relation": None})
            continue
        least = min(c[0] for c in cands)
        best = [c for c in cands if c[0] == least]
        # among the pairs of least conductor, one with both signs +1 if there is one
        signs = [(int(pari.ellrootno(c[3])), int(pari.ellrootno(c[4]))) for c in best]
        k = signs.index((1, 1)) if (1, 1) in signs else 0
        _, _, d, E1, E2, r = best[k]
        row = {"t": t, "D": D, "twist d": d, "conductors": [int(pari.ellglobalred(E1)[0]), int(pari.ellglobalred(E2)[0])],
               "G pi^2 / (real period of E_d x real period of E_dD)": str(r), "signs": list(signs[k])}
        if signs[k] == (1, 1):
            L1, L2 = float(pari.lfun(pari.lfuncreate(E1), 1)), float(pari.lfun(pari.lfuncreate(E2), 1))
            row["L(E_d, 1), L(E_dD, 1)"] = [L1, L2]
            if abs(L1 * L2) > 1e-8:
                rl = rational(G * math.pi ** 2 / (L1 * L2), height=10 ** 6)
                row["G pi^2 / (L(E_d,1) L(E_dD,1))"] = str(rl) if rl is not None else G * math.pi ** 2 / (L1 * L2)
                row["L-value relation"] = rl is not None
            else:
                row["L-value relation"] = False
                row["note"] = "a value at s = 1 is zero although the sign is +1"
        else:
            row["L-value relation"] = False
            row["note"] = "a value at s = 1 is zero by the sign of the functional equation"
            # the pair of next conductor with both signs +1, if one lies below 3 million
            for c in sorted(cands, key=lambda c: c[:2]):
                if max(int(pari.ellglobalred(c[3])[0]), int(pari.ellglobalred(c[4])[0])) > 3 * 10 ** 6:
                    break
                if (int(pari.ellrootno(c[3])), int(pari.ellrootno(c[4]))) != (1, 1):
                    continue
                L1, L2 = float(pari.lfun(pari.lfuncreate(c[3]), 1)), float(pari.lfun(pari.lfuncreate(c[4]), 1))
                if abs(L1 * L2) < 1e-8:
                    continue
                rl = rational(G * math.pi ** 2 / (L1 * L2), height=10 ** 7)
                row["next pair with both signs +1"] = {"twist d": c[2], "conductors": [int(pari.ellglobalred(c[3])[0]), int(pari.ellglobalred(c[4])[0])],
                                                       "G pi^2 / (L(E_d,1) L(E_dD,1))": str(rl) if rl is not None else G * math.pi ** 2 / (L1 * L2),
                                                       "L-value relation": rl is not None}
                break
        rows.append(row)
        print(f"3. bcu t = {t:2d}  D = {D:3d}  d = {d:5d}  conductors {row['conductors']}  G pi^2 / (w w') = {str(r):7s} "
              f"signs {signs[k]}  " + (f"G pi^2 / (L L') = {row.get('G pi^2 / (L(E_d,1) L(E_dD,1))')}" if signs[k] == (1, 1) else row["note"]))
    summary = {"period relation": [sum(1 for r in rows if r.get("G pi^2 / (real period of E_d x real period of E_dD)")), len(rows)],
               "L-value relation": [sum(1 for r in rows if r.get("L-value relation")), len(rows)],
               "one value zero by sign": sum(1 for r in rows if "by the sign" in r.get("note", "")),
               "of these, relation with the next pair of twists": [sum(1 for r in rows if r.get("next pair with both signs +1", {}).get("L-value relation")),
                                                                    sum(1 for r in rows if "next pair with both signs +1" in r)]}
    for r in rows:
        if "next pair with both signs +1" in r:
            print("   t =", r["t"], r["next pair with both signs +1"])
    print("   ", summary)
    return {"rows": rows, "summary": summary}


# -------------------------------------------------------------------------------------------------------- 4. moments
def moments(bound=2000):
    primes = [int(p) for p in pari.primes(400) if 5 <= int(p) < bound]
    cases = {"pcu": [t for t in range(0, 25) if t not in (2, 6)], "bcu": [t for t in range(1, 25) if t != 8],
             "fcu": [t for t in range(-13, 38) if t not in (-4, 0, 12)]}
    psi_arg = {"pcu": lambda t: (t * t - 4) * (t * t - 36), "bcu": lambda t: t * t - 64, "fcu": lambda t: t * (t - 12)}
    xs = {(fam, t): [] for fam in cases for t in cases[fam]}
    zero = {key: 0 for key in xs}
    for p in primes:
        for fam in cases:
            c = PP.pair_sums(fam, p)
            for t in cases[fam]:
                if any((t - s) % p == 0 for s in SPECIAL[fam]) or (fam == "bcu" and t % p == 0):
                    continue
                psi = PP.leg(psi_arg[fam](t), p)
                xs[(fam, t)].append((c[t % p] + psi * p) / p)
                zero[(fam, t)] += (2 * p + psi * c[t % p] == 0)   # the curve has a = 0 at p
    rows = []
    for (fam, t), v in xs.items():
        v = np.array(v)
        m = [float(np.mean(v ** k)) for k in (1, 2, 3, 4)]
        rows.append({"family": fam, "t": t, "primes": len(v), "moments 1 to 4": [round(x, 3) for x in m],
                     "primes with a = 0": int(zero[(fam, t)]),
                     "least and greatest x": [round(float(v.min()), 3), round(float(v.max()), 3)]})
    summary = {}
    for fam in cases:
        fr = [r for r in rows if r["family"] == fam]
        high = [r for r in fr if r["moments 1 to 4"][1] > 1.5]
        low = [r for r in fr if r["moments 1 to 4"][1] <= 1.5]
        summary[fam] = {"energies": len(fr),
                        "second moment above 1.5": {str(r["t"]): r["moments 1 to 4"] for r in high},
                        "second moment above 1.5: primes with a = 0, of": {str(r["t"]): [r["primes with a = 0"], r["primes"]] for r in high},
                        "the others: most primes with a = 0": max(r["primes with a = 0"] for r in low),
                        "the others: range of the second moment": [min(r["moments 1 to 4"][1] for r in low), max(r["moments 1 to 4"][1] for r in low)],
                        "the others: mean of moments 1 to 4": [round(float(np.mean([r["moments 1 to 4"][k] for r in low])), 3) for k in range(4)],
                        "the others: range of the fourth moment": [min(r["moments 1 to 4"][3] for r in low), max(r["moments 1 to 4"][3] for r in low)]}
        print(f"4. {fam}: primes 5 <= p < {bound}:", json.dumps(summary[fam]))
    return {"primes": [5, bound], "rows": rows, "summary": summary}


def main():
    out = {"relation": relation(), "degree 3": degree3(), "L-values, bcu outside the band": lvalues(), "moments": moments()}
    json.dump(out, open(os.path.join(HERE, "extras.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
