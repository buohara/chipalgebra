"""Assembles row.json, the row of the table for this model, from the outputs of the other scripts.

Usage: python3 make_row.py        (needs strip.json, local.json, feq.json, central.json, group.json, values.json,
                                   predict.json, lookup.json, split_scan.json, rational_waves.json)
Run time: under a second.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
J = lambda name: json.load(open(os.path.join(HERE, name + ".json")))

if __name__ == "__main__":
    strip, local, feq, central, group = J("strip"), J("local"), J("feq"), J("central"), J("group")
    values, predict, lookup, scan, waves = J("values"), J("predict"), J("lookup"), J("split_scan"), J("rational_waves")
    L2 = {c["M"]: c for c in central}
    k = {int(M): v for M, v in values["k"].items()}
    rows = []
    for r in feq:
        M = r["M"]
        rows.append({"M": M, "conductor": r["conductor"], "conductor_factored": r["conductor_factored"], "bad_primes": r["bad_primes"],
                     "factor_at_2": r["factor_at_2"], "sign": r["sign"], "functional_equation_bits": r["bits"],
                     "order_of_zero_at_2": r["rank"], "first_nonzero_derivative_at_2": r["central"][r["rank"]],
                     "L2_direct_sum": L2[M]["L2"] if M in L2 and not L2[M]["zero"] else (0 if M in L2 else None),
                     "k": k.get(M), "lmfdb": lookup["lmfdb"].get(str(M)) or None,
                     "moments_x2_x4_x6": [round(group["moments"][str(M)][m], 3) for m in ("x2", "x4", "x6")]})
    for r in predict["rows"]:
        if r["new"]:
            rows.append({"M": r["M"], "conductor": r["conductor"], "bad_primes": r["bad_primes"], "factor_at_2": r["factor_at_2"],
                         "sign": r["sign"], "functional_equation_bits": r["bits"], "order_of_zero_at_2": r.get("rank"),
                         "first_nonzero_derivative_at_2": r["central"][r["rank"]] if r.get("rank") is not None else None,
                         "k": k.get(r["M"]), "predicted_before_check": True})
    est = [r for r in feq if r.get("established")]
    ctl = [v for r in est for v in r["controls"].values() if v != -99]
    row = {
        "system": "electroweak/vacuum-free-sector",
        "area": "electroweak",
        "mesh": "4D mesh (hypercubic), every kind of cell",
        "equation": "u1 + u2 + u3 + u4 = M, u_i = X_i + 1/X_i",
        "parameter": "M = 8 + m^2 (m^2 = mass squared in mesh units)",
        "sectors": {"photon": 8, "W": 18, "Z": 21, "Higgs": 32},
        "degree": 4,
        "size": "p^(3/2)",
        "functional_equation": "s <-> 4 - s, factor Gamma_R(s-1) Gamma_R(s)^2 Gamma_R(s+1); the only critical value is s = 2",
        "group": "USp(4) at every M that is not special; SU(2) for the pair at M = 4 and M = 8",
        "lower_piece": "3 q a_q of the plane curve u + v = M: photon 24.a, W 1848.g, Z 1785.e, Higgs 42.a",
        "transitions": [
            {"M": 0, "what": "saddle of the band (two step factors +1, two -1)", "piece": "8.4.a.a and the number p"},
            {"M": 4, "what": "saddle of the band (three +1, one -1); the same at M = -4", "piece": "12.4.a.a and the number (-1/p) p"},
            {"M": 8, "what": "band edge: the massless point, the photon; the same at M = -8", "piece": "6.4.a.a and the number p"}],
        "conductor_rule": {
            "p >= 5": "p^1 when p divides M (M^2 - 16)(M^2 - 64); the factor is the piece of the special value met modulo p",
            "p = 3": "3^1 with (1 - 3T)(1 + 4T + 27T^2) when 3 divides M; 3^2 with 1 - 9T^2 otherwise",
            "p = 2": {"M odd": "good, 1 + T - 2T^2 + 8T^3 + 64T^4", "M = 2 mod 4": "2^5, factor 1", "M = 4 mod 8": "2^6, factor 1",
                      "M = 8 mod 16": "2^2, factor 1 - 4T^2", "M = 0 mod 16": "2^4, factor 1 - 2T"}},
        "strip": rows,
        "counts": {
            "good (M, p) pairs with four numbers of size p^(3/2), p < 300": strip["accepted"],
            "third count predicted by the equation": strip["third_count"],
            "whole M in 1..40 whose piece splits": [len(strip["split"]), 38],
            "fractions a/b whose piece splits": [len(scan["split"]), scan["tried"]],
            "special-value factors equal to the modular forms (15 primes each)": {M: f["passes"] for M, f in local["forms"].items()},
            "functional equation established with conductor = product over the primes of M (M^2-16)(M^2-64)": [len(est), len(feq)],
            "controls that fail": [sum(v < 20 for v in ctl), len(ctl)],
            "predictions (M = 41 .. 80) that pass": predict["passes"],
            "found in the LMFDB": lookup["lmfdb_found"],
            "pairs of M with an equal L-function": [lookup["pairs"]["same_up_to_sign"], lookup["pairs"]["tried"]],
            "USp(4) moments within 3 standard errors": group["passes"],
            "k = -M^3 L(2) / (pi^2 W02) whole, sign +, M > 8": values["a"],
            "G(M) a simple fraction of the central value times a power of pi": values["b"],
            "order of zero at s = 2": {str(o): sorted(r["M"] for r in est if r["rank"] == o) for o in (0, 1, 2)},
            "M with an exact wave of fraction step factors": [sum(w["own"] > 0 for w in waves.values()), len(waves)],
            "primes met to an even power that stay in the conductor": J("even_powers")["bad"] if os.path.exists(os.path.join(HERE, "even_powers.json")) else None},
        "conjecture": {
            "degree": {"verdict": "supports", "passes": strip["accepted"][0], "tries": strip["accepted"][1]},
            "transitions": {"verdict": "supports; nothing new", "passes": 5, "tries": 5,
                            "note": "the special values 0, +-4, +-8 are the five critical energies of the band"},
            "conductor": {"verdict": "supports", "passes": len(est) + predict["passes"][0], "tries": len(feq) + predict["passes"][1],
                          "note": "a prime met to an even power stays in the conductor (14 of 14), unlike the 3D strip of crystals-3d"},
            "fingerprint": {"verdict": "supports, 1 case", "passes": 1, "tries": 1,
                            "note": "the free electron of qed-electron at m = 1 has the conductor and L(2) of M = 5 (M = m^2 + 4); inside "
                                    "the strip no two M share an L-function (0 of %d pairs); 3 of the 4 lower pieces are in the "
                                    "knowledge base under other areas" % lookup["pairs"]["tried"]},
            "values": {"verdict": "supports in a changed form; contradicts the literal form", "passes": values["a"][0], "tries": values["a"][1],
                       "note": "L(2) is a whole number times pi^2 W02 / M^3, a cross-product of the Green function with a second "
                               "solution; the Green function alone fails at %d of %d" % (values["b"][1] - values["b"][0], values["b"][1])},
            "rank": {"verdict": "contradicts the literal carry-over from the plane", "passes": 0, "tries": 21,
                     "note": "fraction waves exist at 21 of 21 M with no zero at s = 2; a double zero at M = 39"},
            "group": {"verdict": "contradicts the first half (the group is the full USp(4) for every sector); does not bear on the gauge group",
                      "passes": 0, "tries": group["passes"][0]},
            "prediction": {"verdict": "supports, for a property (conductor and bad factors), not for a transition",
                           "passes": predict["passes"][0], "tries": predict["passes"][1]}},
    }
    json.dump(row, open(os.path.join(HERE, "row.json"), "w"), indent=1)
    print("row.json written:", len(rows), "values of M in the strip")
