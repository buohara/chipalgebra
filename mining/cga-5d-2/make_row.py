"""Writes row.json from centre.json, special.json, values.json, shared.json, ladder.json, two.json, lmfdb.json.
Run time: 1 second."""
import json
from fractions import Fraction

from sympy import factorint

centre = [r for r in json.load(open("centre.json")) if r.get("established")]
special = json.load(open("special.json"))
values = json.load(open("values.json"))
shared = json.load(open("shared.json"))
ladder = json.load(open("ladder.json"))
two = json.load(open("two.json"))
lmfdb = json.load(open("lmfdb.json"))

strip, cards = [], []
for r in centre:
    M = Fraction(r["M"])
    bad = sorted(int(p) for p in factorint(r["N"]))
    entry = {"M": r["M"], "conductor": r["N"], "bad_primes": bad, "sign": r["sign"],
             "gamma": "Gamma_C(s) Gamma_C(s-1) Gamma_R(s-2)" if r["gamma"] == "A" else "Gamma_C(s) Gamma_C(s-1) Gamma_R(s-1)",
             "order_at_centre": r["order"], "L(5/2)": r["centre"][0], "L(3)": r["L3"], "L(2)": r["L2"],
             "bits": r.get("bits_at_38_digits") or r["bits"],
             "factor_at_2": r["factor_2"] if r["open_prime"] == 2 or r["factor_2"] else None,
             "open_prime": None if (r["open_prime"] == 2 and not r["exp_open"]) else
             {"prime": r["open_prime"], "power": r["exp_open"], "factor": r["factor_open"]},
             "factor_at_3": r["factor_3"], "factor_at_5": r["factor_5"],
             "even_power_primes": r["even_power"], "controls": r.get("controls", {})}
    strip.append(entry)
    cards.append({"id": f"free 5D field at M = {r['M']}", "count": 5, "size": "p²", "bad_primes": bad, "conductor": r["N"],
                  "group": "orthogonal, 5 numbers", "centre": "no zero, sign +", "label": "pseudoscalar: sign change under every mirror and swap",
                  "lmfdb": None, "counterpart": "none on another rung", "rung": "5D mesh"})
massless = []
for r in special:
    bad = sorted(int(p) for p in factorint(r["N"]))
    massless.append({"M": r["M"], "field_of_the_class": f"Q(sqrt {r['D']})", "conductor": r["N"], "bad_primes": bad, "sign": r["sign"],
                     "gamma": "Gamma_C(s) Gamma_C(s-1)", "order_at_centre": r["order"], "L(5/2)": r["centre"][0], "L(3)": r["L3"],
                     "L(2)": r["L2"], "bits": r["bits"], "factor_at_2": r["factor_2"], "power_of_2": r["exp_2"],
                     "factor_at_3": r["factor_3"], "factor_at_5": r["factor_5"], "euler": r["euler"], "controls": r["controls"]})
    cards.append({"id": f"free 5D field at M = {r['M']} (massless point)", "count": 4, "size": "p²", "bad_primes": bad,
                  "conductor": r["N"], "group": "orthogonal, 4 numbers", "centre": "no zero, sign +", "lmfdb": None,
                  "label": "pseudoscalar piece at a double point", "counterpart": "none on another rung", "rung": "5D mesh",
                  "guess": f"Asai lift of a Hilbert modular form of weight (4,2) over Q(sqrt {r['D']})"})
cards.append({"id": "8.3.d.a", "lmfdb": "8.3.d.a", "count": 2, "size": "p", "bad_primes": [2], "conductor": 8, "group": "CM",
              "centre": None, "seen": "free 3D mesh u1 + u2 + u3 = 2 (23 of 23 primes); also theory C of cga-5d, branch (i), at M = 2",
              "counterpart": "not on the deck; found independently by nuclear (board 36)", "rung": "3D mesh"})

row = {
    "agent": "cga-5d-2", "date": "2026-12-18", "started": "Fri Dec 18 21:18:34 EST 2026",
    "mesh": "5D mesh of the conformal algebra: directions e1..e5, 32 kinds of cell",
    "system": {"name": "free field on the 5D mesh", "equation": "u1 + u2 + u3 + u4 + u5 = M, u_i = X_i + 1/X_i",
               "parameter": "M = 2 (number of + directions - number of - directions) + m^2; M = 6 + m^2 in the signature (4,1)",
               "symmetry_group": "permutations of the five directions and the mirrors X_i -> 1/X_i (3840 elements); X -> -X sends M to -M",
               "attachment": "by equation (counts), completed by the mirror symmetry in s"},
    "rows": [{
        "system": "free field on the 5D mesh", "degree": 5, "size": "p^2", "weight": 4,
        "label_under_the_symmetry_group": "sign change under every mirror and every swap of two directions (72 of 72 twisted counts): the pseudoscalar",
        "functional_equation": "Lambda(s) = + Lambda(5 - s)",
        "sign": "+ at 29 of 29", "zero_at_centre": "none at 29 of 29 (s = 5/2)",
        "gamma_rule": "Gamma_R(s-2) when (M^2-4)(M^2-36)(M^2-100) > 0, Gamma_R(s-1) when < 0: 29 of 29; L(2) = 0 in the first case",
        "conductor_rule": "product over odd p of p^(number of special values met to an odd power); p^4 for a prime of the denominator; 2 is good for odd M; table in FINDINGS.md for even M",
        "factor_at_2_odd_M": two["odd"],
        "even_power_rule": "a special value met to an even power drops out of the conductor and gives back (c eps / p) p^2: 26 of 26 cases in 19 masses; plain rule fails at 13 of 13 masses tested",
        "not_determined": ["3/2", "24", "28", "32", "36"],
        "strip": strip,
        "massless_points": massless,
        "lmfdb": f"L-functions of degree 5 and weight 4 in the LMFDB: {lmfdb['count_degree5_weight4']}",
    }],
    "values": {
        "periods": "P_j(M) = integral_0^inf exp(-M t) I_0(2t)^(5-j) K_0(2t)^j dt (j evanescent directions); W_jk = P_j P_k' - P_j' P_k",
        "L(2) = k W_24 / pi^2": {"6": "10", "19/3": "1280/9 (15 digits)", "13/2": "120", "7": "20", "8": "80", "9": "80", "10": "20"},
        "at_the_band_edge_M_10": "L(2) = 4 pi^2 W_02 = 2 W_04 = 20 W_24 / pi^2; L(3) = (8/3) pi^2 W_13 (33 to 34 digits)",
        "prediction_failed": json.load(open("values_predict.json")),
        "relations": {M: v["hits"] for M, v in values.items()},
        "tried": {M: v["tried"] for M, v in values.items()},
        "single_period": "the Green function alone at M = 10: 0 of 390 (value10.json)",
        "parity": "at M = 10 the 4 pairs (j, k) of equal parity give a relation, the 6 mixed pairs give none",
        "below_2": "M = 2, 1, 0: only the mixed pair W_34 converges; 0 of 1530 (values_low.json)",
    },
    "massless_points_across_odd_meshes": [
        {"mesh": "3D", "M": 6, "piece": "24.3.h.a", "conductor": 24, "field": "Q(sqrt -6)", "discriminant": 24},
        {"mesh": "3D", "M": 2, "piece": "8.3.d.a", "conductor": 8, "field": "Q(sqrt -2)", "discriminant": 8},
        {"mesh": "5D", "M": 10, "piece": None, "conductor": 120, "field": "Q(sqrt 30)", "discriminant": 120},
        {"mesh": "5D", "M": 6, "piece": None, "conductor": 96, "field": "Q(sqrt 6)", "discriminant": 24},
        {"mesh": "5D", "M": 2, "piece": None, "conductor": 192, "field": "Q(sqrt 3)", "discriminant": 12}],
    "shared_card_test": {"piece": "theory C of cga-5d, branch (ii), M = 6: four numbers of size p^(3/2)",
                         "against": "the free 4D field at every mass modulo p, either sign",
                         "primes_with_a_matching_mass": shared["primes_with_match"], "primes": shared["primes"],
                         "result": "not a 4D card; agreement at p = 17 and 19 only, not explained"},
    "cards": cards,
    "conjecture": {
        "degree": {"verdict": "supports", "counts": "29 whole L-functions of five numbers; 2 is good for odd M (10 further counts)"},
        "transitions": {"verdict": "supports", "counts": "each massless point flips the Gamma factor and the vanishing of L(2): 29 of 29"},
        "conductor": {"verdict": "supports with the even-power exception; the plain rule fails", "counts": "26 of 26; plain rule fails at 13 of 13"},
        "fingerprint": {"verdict": "does not bear on it", "counts": "no piece shared with another rung; odd part of the conductor = odd part of a field discriminant at 5 of 5 massless points (3D and 5D)"},
        "values": {"verdict": "supports in cross-product form; contradicts the single-period form",
                   "counts": "L(2) = k W_24 / pi^2 at 7 of 7 masses from 6 to 10 (33 digits, 15 at 19/3); k whole at 6 of 7; single period 0 of 390; M = 2 not testable"},
        "rank": {"verdict": "does not bear on it", "counts": "sign + and no zero at 32 of 32; the centre 5/2 is not a whole number"},
        "group": {"verdict": "supports the parity rule: orthogonal on odd meshes, sign +", "counts": "32 of 32"},
        "prediction": {"verdict": "supports", "counts": "even-power primes of cga-5d: 3 of 3 tested of 6 named; Gamma factor and conductor predicted before each test at 29 of 29; k whole at M = 19/3: 0 of 1 (k = 1280/9)"},
    },
}
json.dump(row, open("row.json", "w"), indent=1, ensure_ascii=False)
print("row.json:", len(strip), "masses,", len(massless), "massless points,", len(cards), "cards")
