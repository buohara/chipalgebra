"""The row of the table for the electron in a fixed potential: the remaining measurements, and row.json.

Run from the repository root, after flux_count.py --big and free_row.py (it reads sums.json and free.json):
    python3 mining/qed-electron/row.py        (about 5 seconds; writes row.json)

1. The count taken apart (magnetic plane). With q = p^k, a(t) the number of the plane curve at t, n0 the number of
   w with w^2 = 8, S = sum over w of a(w^2 - 8) (the flux plane's own piece), and P the sum of the twelve numbers:
       N = q^3 - 5 q^2 + 6 q - 4 + n0 q (q - 3) - (q - 3) S - q a(c^2 - 8) - q sum_{w^2 = 8} a(c - w)
           + q^2 [c^2 = 8] - P
   checked against plain enumeration for every c at p = 5, 7, 11, 13.
2. The flux plane's own piece: three numbers of size p (magnetic; the weight-2 form 768.2.c.a), two (electric;
   the weight-3 form 16.3.c.a).
3. Bad primes for m = 0, 1, 2, 3 from the special values.
4. The spread of the first number over the primes below 6000, and its drift (an estimate of the zero at the
   centre).
5. Pieces looked up in the LMFDB.
"""
import json
import os
import sys
from fractions import Fraction

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import flux_count as fc                                            # noqa: E402
from ff import Lean                                                # noqa: E402
from route import identify                                         # noqa: E402


def primes(a, b):
    return [p for p in range(max(a, 2), b) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


def main():
    import cypari
    pari = cypari.pari
    sums = json.load(open(os.path.join(HERE, "sums.json")))
    free = json.load(open(os.path.join(HERE, "free.json")))
    out = {}

    print("1. the count taken apart, magnetic plane, against plain enumeration (every c)")
    ok = total = 0
    for p in (5, 7, 11, 13):
        G = Lean(p, 1)
        a = fc.a_table(G).astype(np.int64)
        w = np.arange(p)
        S = int(a[(w * w - 8) % p].sum())
        roots8 = [int(v) for v in w if (v * v - 8) % p == 0]
        for c in range(p):
            P = sums["magnetic"][str(p)][str(c)][0]
            N = (p ** 3 - 5 * p ** 2 + 6 * p - 4 + len(roots8) * p * (p - 3) - (p - 3) * S - p * int(a[(c * c - 8) % p])
                 - p * sum(int(a[(c - r) % p]) for r in roots8) + p * p * ((c * c - 8) % p == 0) - P)
            total += 1
            ok += N == fc.plain_full_count("magnetic", p, c)
            if p == 5 and c == 0:
                print(f"   worked case p = 5, m = 1 (c = 0 modulo 5): n0 = {len(roots8)}, S = {S}, a(c^2 - 8) = {int(a[(c * c - 8) % p])},"
                      f" P = {P}:  N = 125 - 125 + 30 - 4 - 2 * ({S}) - 5 * ({int(a[(c * c - 8) % p])}) - {P} = {N}")
    print(f"   {ok} of {total} cases agree (p = 5, 7, 11, 13)")
    out["count_taken_apart"] = {"pass": ok, "of": total}

    print("\n2. the flux plane's own piece")
    x = sp.Symbol("x")
    rows, okm = [], 0
    for p in primes(5, 32):
        Y = []
        for k in range(1, 5):
            G = Lean(p, k)
            a = fc.a_table(G).astype(np.int64)
            t = np.arange(G.q, dtype=np.int64)
            Y.append(-int((G.chi[G.addc(t, 8)] * a).sum()))
            del G
        e = [Fraction(1)]
        for k in range(1, 4):
            e.append(sum((-1) ** (i - 1) * e[k - i] * Y[i - 1] for i in range(1, k + 1)) / k)
        fourth = e[1] * Y[2] - e[2] * Y[1] + e[3] * Y[0] == Y[3]
        six = int(sp.jacobi_symbol(6, p))
        b = int(e[1]) - six * p                                     # (x - (6/p) p)(x^2 - b x + p^2)
        shape = sp.expand((x - six * p) * (x * x - b * x + p * p) - (x ** 3 - e[1] * x ** 2 + e[2] * x - e[3])) == 0
        okm += bool(fourth and shape and abs(b) <= 2 * p)
        rows.append((p, six, b))
    print(f"   magnetic plane, sum over t of chi(t + 8) a(t): three numbers (6/p) p, alpha, beta with alpha beta = p^2,"
          f" fourth count reproduced: {okm} of {len(rows)} primes 5 to 31")
    print("   (p, (6/p), alpha + beta):", rows)
    out["magnetic_plane_piece"] = {"pass": okm, "of": len(rows), "rows": rows}
    # the pair alpha, beta against the weight-2 form 768.2.c.a (coefficients in Q(sqrt -2), character (3/p)):
    # the three numbers are (6/p) p times (alpha_f / beta_f, 1, beta_f / alpha_f), so (6/p) (alpha + beta) + 2 p = |a_p(f)|^2.
    tr = identify._query("SELECT traces[1:300] FROM mf_newforms WHERE label = '768.2.c.a'", [])
    if tr:
        tr = [int(v) for v in tr[0][0]]
        okf = totf = 0
        for p in primes(5, 100):
            G = Lean(p, 1)
            a = fc.a_table(G).astype(np.int64)
            t = np.arange(p, dtype=np.int64)
            six = int(sp.jacobi_symbol(6, p))
            b = -int((G.chi[G.addc(t, 8)] * a).sum()) - six * p
            if sp.jacobi_symbol(3, p) == 1:                         # a_p is a whole number
                norm = Fraction(tr[p - 1], 2) ** 2
            else:                                                   # a_p = c sqrt(-2); a_3 = -1 + sqrt(-2), so trace a_{3p} = -4 c
                norm = 2 * Fraction(-tr[3 * p - 1], 4) ** 2
            totf += 1
            okf += six * b + 2 * p == norm
        print(f"   the pair is that of the weight-2 form 768.2.c.a: (6/p)(alpha + beta) + 2p = |a_p|^2 at {okf} of {totf} primes 5 to 97"
              " (the first count alone; the form's a_p from the LMFDB traces of a_p and a_3p)")
        out["magnetic_plane_piece"]["form"] = {"label": "768.2.c.a or one of its twists 768.2.c.b, e, f", "pass": okf, "of": totf}
    pari("e16 = lfunan(lfunetaquo([4, 6]), 100)")
    a16 = [int(v) for v in pari("e16")]
    oke, tot = 0, 0
    for p in primes(5, 100):
        G = Lean(p, 1)
        a = fc.a_table(G).astype(np.int64)
        t = np.arange(p, dtype=np.int64)
        tot += 1
        oke += -int((G.chi[t] * a).sum()) == a16[p - 1]
    print(f"   electric plane, sum over t of chi(t) a(t) = -a_p of the weight-3 form eta(4z)^6 of level 16: {oke} of {tot} primes 5 to 97")
    out["electric_plane_piece"] = {"form": "eta(4z)^6, weight 3, level 16", "pass": oke, "of": tot}

    print("\n3. bad primes from the special values, c = m^2 + 4")
    out["bad_primes"] = {}
    for model in ("free", "magnetic", "electric", "both"):
        out["bad_primes"][model] = {}
        for m in (0, 1, 2, 3):
            n = fc.bad_number(model, m * m + 4)
            ps = "a special value itself" if n == 0 else sorted(set([2, 3] if model != "free" else [2]) | set(sp.factorint(abs(n))))
            out["bad_primes"][model][f"m={m}"] = ps
            print(f"   {model:9s} m = {m}: {ps}")
    ok = total = 0
    for model in ("magnetic", "electric", "free"):
        for p in (5, 7, 11, 13):
            for c in range(p):
                total += 1
                ok += (fc.bad_number(model, c) % p == 0 or (p == 3 and model != "free")) == fc.bad_expected(model, p, c)
    print(f"   the whole number bad_number(c) and the list of special values agree on which (p, c) are bad: {ok} of {total}")

    print("\n4. the spread of x = (sum of the numbers at p) / p^(3/2) over good primes below 6000, and its drift", flush=True)
    import math
    X = 6000
    xs = {(model, m * m + 4, f"m = {m}"): [] for model in ("magnetic", "electric") for m in (0, 1, 2, 3, 4, 5)}
    xs.update({("free", M, f"M = {M}, {note}"): [] for M, note in ((5, "the electron at m = 1: no zero at the centre"),
               (32, "no zero at the centre (NOTES)"), (18, "sign -1 (NOTES)"), (21, "sign -1 (NOTES)"), (128, "sign -1 (NOTES)"))})
    for p in primes(5, X):
        G = Lean(p, 1)
        a = fc.a_table(G)
        for (model, c, _), lst in xs.items():
            n = fc.bad_number(model, c)
            if n == 0 or n % p == 0 or (p == 3 and model == "free"):
                continue
            P = -(fc.T_values(G, a, model, [c])[c] + 1 + p)
            if model == "free":
                P -= p * int(a[c % p])                               # take away p times the plane curve's number
            lst.append((p, P / p ** 1.5))
    out["spread"] = {}
    print("   model, case: primes; mean x, mean x^2, mean x^4; drift D = 1/2 - (sum of x log p / sqrt p) / log X at X = 1500, 3000, 6000")
    for (model, c, label), lst in xs.items():
        if not lst:
            print(f"   {model:9s} {label}: a special value, no spread taken")
            continue
        v = np.array([x for _, x in lst])
        drift = [round(0.5 - sum(x * math.log(p) / math.sqrt(p) for p, x in lst if p < Xc) / math.log(Xc), 2) for Xc in (1500, 3000, 6000)]
        mom = {"primes": len(v), "x1": round(float(v.mean()), 3), "x2": round(float((v ** 2).mean()), 3),
               "x4": round(float((v ** 4).mean()), 3), "drift": drift}
        out["spread"][f"{model}, {label}"] = mom
        print(f"   {model:9s} {label}: {mom['primes']} primes; {mom['x1']:+.3f}, {mom['x2']:.3f}, {mom['x4']:.3f}; D = {drift}")
    print("   one piece with the full symplectic group gives means 0, 1, 3; r pieces give mean x^2 = r.")
    print("   D estimates the order of the zero at the centre s = 2 (the sum of Mestre and Nagao). It is an estimate.")

    print("\n5. the LMFDB")
    look = {}
    for label, t in (("magnetic, m = 1: plane curve at c^2 - 8 = 17", 17), ("free, m = 1: plane curve at 5", 5)):
        E = pari(f"ellminimalmodel(ellinit([0, {t * t - 8}, 0, 16, 0]))")
        ainvs = [int(E[i]) for i in range(5)]
        N = int(pari(f"ellglobalred(ellinit([0, {t * t - 8}, 0, 16, 0]))[1]"))
        look[label] = {"conductor": N, **identify.curve(ainvs, N)}
        print(f"   {label}: conductor {N}, {look[label]}")
    forms = identify._query("SELECT label, weight, level, traces[1:13] FROM mf_newforms WHERE dim = 1 AND "
                            "((weight = 4 AND level IN (6, 8, 12) AND char_order = 1) OR (weight = 3 AND level = 16)) ORDER BY weight, level", [])
    look["forms"] = None if forms is None else [{"label": r[0], "weight": int(r[1]), "level": int(r[2]), "a_1..a_13": [int(v) for v in r[3]]} for r in forms]
    print("   newforms with one-dimensional coefficient field, weight 4 at levels 6, 8, 12 and weight 3 at level 16:")
    for r in look["forms"] or []:
        print("     ", r)
    r5, r7 = rows[0], rows[1]
    eul = {5: [1, -(r5[2] + r5[1] * 5), 25 + r5[1] * 5 * r5[2], -r5[1] * 125],
           7: [1, -(r7[2] + r7[1] * 7), 49 + r7[1] * 7 * r7[2], -r7[1] * 343]}
    hits = identify.lfunctions(3, 2, eul)
    look["magnetic plane piece, degree 3"] = {"factors": {str(k): v for k, v in eul.items()}, "hits": hits}
    print(f"   magnetic plane piece, degree 3, weight 2, factors {eul}: {hits}")
    out["lmfdb"] = look

    row = {
        "model": "QED: the electron in Hestenes form (psi even) on the 4D mesh in a fixed potential of half-unit fluxes",
        "folder": "mining/qed-electron",
        "parameter": "mass m; c = m^2 + 4",
        "rows": [
            {"potential": "none", "equation": "u0 - u1 - u2 - u3 + m^2 + 4 = 0",
             "degree": 4, "weight": 3, "size": "p^(3/2)",
             "cases": f"{free['good']['four_accepted']} of {len(free['good']['primes'])} good primes 7 to 97 (m = 1); two numbers: {free['good']['two_accepted']}",
             "special_values_of_m^2": [0, 4, "(-4, -8, -12 for m^2 < 0)"],
             "m=1": {"bad_primes": [3, 5, 13], "factors_at_bad_primes": free["bad"], "conductor": free["L"]["conductor"],
                     "sign": free["L"]["sign"], "functional_equation_bits": free["L"]["bits"],
                     "L(2)": free["L"]["values"]["2"], "zero_at_centre": False, "lmfdb": "not in the LMFDB (degree 4, weight 3, conductor 585)"},
             "group": {"name": "USp(4)", "moments": free["spread"]},
             "strip": [{"m": 0, "what": "transition: two numbers, weight-4 form of level 12", "cases": free["transitions"]["m=0"]},
                       {"m": "0 < m < 2", "what": "four numbers; at m = 1 conductor 585"},
                       {"m": 2, "what": "transition: two numbers, weight-4 form of level 6", "cases": free["transitions"]["m=2"]},
                       {"m": "m > 2", "what": "four numbers; no wave with real frequency"}]},
            {"potential": "half a unit of flux through every face of plane 1-2 (magnetic)",
             "equation": "(u0 - u3 + m^2 + 4)^2 = 8 + U1 + U2",
             "degree": 12, "weight": 3, "size": "p^(3/2)", "cases": sums["summary"]["magnetic"],
             "special_values_of_c": "c = +-2, +-6, c^2 = 8, (c -+ 4)^2 = 8, c^2 = 12, (c -+ 4)^2 = 12",
             "special_values_of_m^2": ["2", "2 sqrt 2", "2 sqrt 3"],
             "m=1": {"bad_primes": out["bad_primes"]["magnetic"]["m=1"], "good_prime_5": sums["magnetic"]["5"]["0"],
                     "conductor": "not found", "lmfdb": "no degree-12 L-functions to compare with"},
             "group": {"name": "not determined; one piece (mean x^2 near 1)", "moments": out["spread"].get("magnetic, m = 1")},
             "lower_pieces": {"flux plane": "three numbers of size p: (6/p) p (alpha/beta, 1, beta/alpha) with alpha, beta the numbers of the weight-2 form 768.2.c.a",
                              "flux plane, cases": out["magnetic_plane_piece"].get("form"),
                              "plane curves": look.get("magnetic, m = 1: plane curve at c^2 - 8 = 17")},
             "strip": [{"m^2": "0 <= m^2 < 2", "what": "twelve numbers (m = 0 is not special)"},
                       {"m^2": "2", "what": "transition: ten numbers of size p^(3/2) and one number p"},
                       {"m^2": "2 sqrt 2, 2 sqrt 3", "what": "transitions (not rational; seen modulo p only)"},
                       {"m^2": "> 2 sqrt 3", "what": "twelve numbers; no wave with real frequency"}]},
            {"potential": "half a unit of flux through every face of plane 0-3 (electric)",
             "equation": "(u1 + u2 - m^2 - 4)^2 = U0 + U3",
             "degree": 10, "weight": 3, "size": "p^(3/2)", "cases": sums["summary"]["electric"],
             "special_values_of_c": "c = 0, +-2, +-4, +-6, c^2 = -4, (c -+ 4)^2 = -4",
             "m=1": {"bad_primes": out["bad_primes"]["electric"]["m=1"]},
             "group": {"name": "not determined; one piece (mean x^2 near 1)", "moments": out["spread"].get("electric, m = 1")},
             "lower_pieces": {"flux plane": "two numbers of size p: weight-3 form eta(4z)^6 of level 16"}},
            {"potential": "half a unit of flux in planes 1-2 and 0-3",
             "equation": "(a - b)^2 - 2 c^2 (a + b) + c^4 = 0, a = 8 + U1 + U2, b = U0 + U3, c = m^2 + 4",
             "degree": "16 expected from 12 special values; no good case counted (5 and 7 are bad for every c, and the "
                       "first good case needs 11^9 elements); at the 5 bad cases counted, (numbers left) + 2 (special values lost) = 16",
             "cases": sums["summary"]["both"],
             "m=1": {"bad_primes": out["bad_primes"]["both"]["m=1"]}},
        ],
        "measurements": out,
    }
    json.dump(row, open(os.path.join(HERE, "row.json"), "w"), indent=1, default=str)
    print("\nwritten: row.json")


if __name__ == "__main__":
    main()
