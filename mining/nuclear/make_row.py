"""Writes row.json from the result files of this folder.  Run time: under 1 second."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    path = os.path.join(HERE, name)
    return json.load(open(path)) if os.path.exists(path) else None


green, values, pair, edge, bad = load("green.json"), load("values.json"), load("pair_free.json"), load("edge.json"), load("bad8.json")
dims, lf, lf8 = load("pair_dims.json"), load("lfun6.json"), load("lfun8.json")
w6, w8, par = load("wprod6.json"), load("wprod8.json"), load("parity.json")

good = {n: sum(1 for k, v in bad["cases"].items() if k.startswith(f"{n},") and v["good"]) for n in (6, 8)}
row = {
    "model": "nuclear: a pair with a contact attraction on the 4D mesh (the two-nucleon system), and the shells of the nucleus",
    "folder": "mining/nuclear",
    "area": "nuclear",
    "rung": "nuclear",
    "symmetry_group": "exchange of the two particles x the 384 permutations and mirrors of the four directions; "
                      "the free equation has S_8 on its eight step factors; nucleons add spin SU(2) x isospin SU(2)",
    "attached": {"free pair": "by equation", "threshold": "by value", "shells": "by states"},
    "parameter": "E (pair energy), U (attraction; V = U/2 and M = E/2 for the relative motion at total step factor 1)",
    "equations": {
        "pair": "sum_x' psi(x',y) + sum_y' psi(x,y') + U [x=y] psi = E psi",
        "free_pair": "u1+u2+u3+u4+w1+w2+w3+w4 = E  (the free field in 8 dimensions)",
        "bound_pair": "1/V = G_4(M), G_n(M) = int_0^oo exp(-M s) I0(2s)^n ds; not a whole-number equation for n >= 2",
        "bound_pair_1D": "E^2 = U^2 + 8 + 4 (P + 1/P)",
        "checks": "band |E| <= 16; one particle removed gives the 4D free field; 1D limit M^2 = 4 + V^2 (green.py)",
    },
    "threshold": {
        "4D": {"G": green["4"], "equals": "3 L(6.4.a.a, 2) / pi^2", "V": "6.4543866142001285013", "U": "12.9087732284002570026",
               "piece": "6.4.a.a", "digits": 45},
        "3D": {"G": green["3"], "equals": "3 L(24.3.h.a, 2) / pi^2", "V": "3.956776022694005143", "piece": "24.3.h.a",
               "digits": 45, "predicted_before_check": True},
        "1D_2D": "G diverges at the band edge, no piece there, any attraction binds",
        "5D": {"G": green["5"], "note": "no simple multiple of L(2), L(3) of the four-number piece (cga-5d-2/value10.py, 0 of 390)"},
        "6D": {"G": green["6"], "piece": "4 numbers of size p^(5/2) and (-1/p) p^2",
               "note": "G = P_0 enters no relation; L(2) is a cross-product of the solutions with 2 and 4 evanescent directions"},
        "8D": {"G": green["8"], "piece": "6 numbers of size p^(7/2) and p^3",
               "note": "G = P_0 enters no relation; L(3), L(5) are triple products of the solutions with 1, 3, 5, 7 evanescent directions"},
        "pair_step_-1_in_one_direction": "the 3D threshold, U = 7.9135520454",
        "estimate_3D_spacing_1.97fm": {"deuteron_V_over_Vc": 1.1763, "neutron_pair_V_over_Vc": 0.97449},
    },
    "values_at_special_points": values,
    "values_at_band_edges_by_solutions": {
        "solutions": "P_j = int_0^oo exp(-2n t) I0(2t)^(n-j) K0(2t)^j dt (j evanescent directions); W = cross-products of (P, P', P'')",
        "3D_24.3.h.a": {"P_0": "3 L(2)/pi^2", "P_1": "1/2 L(1)", "P_2": "L(2)", "P_3": "no relation"},
        "4D_6.4.a.a": {"P_0": "3 L(2)/pi^2", "P_1": "5/4 L(1) = 15/4 L(3)/pi^2", "P_2": "3/2 L(2)", "P_3": "5/4 pi^2 L(1) = 15/4 L(3)",
                       "P_4": "no relation"},
        "6D_conductor_1440": w6, "8D_conductor_10080": w8, "two_number_pieces_and_ratios": par,
        "parity_rule": "solutions with j even go with even s, j odd with odd s: 13 of 14 with j < n at the special values of the "
                       "3D and 4D mesh, 1 of 1 pair in 6D, 4 of 4 triples in 8D; j = n: no relation at the band edges (0 of 4)",
        "saddles_and_centre": load("saddle_parity.json"),
        "density_at_4D_saddle": {"relation": "pi^2 rho = 4 P_1 - 2 L(12.4.a.a, 1)", "digits": 22, "search": load("saddle_three.json")},
    },
    "values_unmatched": [{"mesh": "4D", "at": "saddle M = 4", "quantity": "density of states", "value": "0.05687507621430339415148",
                          "searches": "2912 two-term, 588 three-term",
                          "later": "pi^2 rho = 4 P_1 - 2 L(12.4.a.a, 1); P_1 = 0.4476231386 is itself unmatched"}],
    "values_other_nets": [
        {"net": "3D body-centred, band edge 8", "equals": "2 L(16.3.c.a, 2) / pi^2", "digits": 34, "piece_counted": False},
        {"net": "3D face-centred, band edge 12", "equals": "3/2 L(12.3.c.a, 2) / pi^2", "digits": 34, "piece_counted": False},
        {"net": "4D product net u1 u2 u3 u4 = 16", "equals": "L(8.4.a.a, 2) / pi^2", "digits": 35, "piece_counted": False},
    ],
    "free_pair": {
        "count": "N_8(E) = S_8(E) + sum_{k<8} C(8,k) (-1)^k q^(7-k);  S_8 = 1/q + sum_j f(8,j) q^j T_(8-2j)(E), f = 1, 7, 20, 28, 14",
        "plain_enumeration": [pair["plain_passed"], pair["plain_tried"]],
        "exchange_twisted": {"4D": [pair["twisted_passed"], pair["twisted_tried"]],
                             "1D_2D_3D": dims},
        "exchange_characters": [1, -1, 4, -4, 6],
        "special_values": [0, 4, -4, 8, -8, 12, -12, 16, -16],
        "bad_pairs_predicted_equals_found": bad["agree"],
        "moments": edge["moments"],
        "numbers": pair["numbers"],
        "band_edge_fits": edge["edge"],
    },
    "pieces": [
        {"L": "free pair on the 4D mesh at E (free 8D field)", "lmfdb": None, "count": 8, "size": "p^(7/2)", "label": "(8) of S_8",
         "times": 1, "exchange_even": 1, "exchange_odd": 0, "bad_primes": "2, 3, 5, 7 and the primes of E(E^2-16)(E^2-64)(E^2-144)(E^2-256)",
         "group": "one piece; moments of the full symplectic group", "centre": None, "cases": f"{good[8] + 2} of {good[8] + 2} good pairs (p, E)",
         "counterpart": None, "way": "equation"},
        {"L": "free 6D field at E", "lmfdb": None, "count": 6, "size": "p^(5/2)", "label": "(7,1) of S_8", "times": 7, "with": "p",
         "exchange_even": 3, "exchange_odd": 4, "bad_primes": "2, 3, 5, 7 and the primes of E(E^2-16)(E^2-64)(E^2-144)",
         "group": "one piece; moments of the full symplectic group", "centre": None, "cases": f"{good[6] + 2} of {good[6] + 2} good pairs (p, E)",
         "counterpart": None, "way": "equation"},
        {"L": "free 4D field at M = E", "count": 4, "size": "p^(3/2)", "label": "(6,2) of S_8", "times": 20, "with": "p^2",
         "exchange_even": 12, "exchange_odd": 8, "counterpart": "electroweak vacuum", "way": "equation"},
        {"L": "plane curve at t = E", "count": 2, "size": "√p", "label": "(5,3) of S_8", "times": 28, "with": "p^3",
         "exchange_even": 12, "exchange_odd": 16, "counterpart": "square net (24.a at E = 2)", "way": "equation"},
        {"L": "6.4.a.a", "lmfdb": "6.4.a.a", "count": 2, "size": "p^(3/2)", "at": "4D threshold", "centre": "no zero, sign +",
         "counterpart": "electroweak vacuum (photon), QED free electron", "way": "value",
         "also": "times p at the 6D band centre E = 0, 44 of 44 primes (centre_check.py)"},
        {"L": "24.3.h.a", "lmfdb": "24.3.h.a", "count": 2, "size": "p", "at": "3D threshold", "cases": "44 of 44 primes below 200",
         "counterpart": "5D cells with the null direction", "way": "value and equation"},
        {"L": "12.4.a.a", "lmfdb": "12.4.a.a", "count": 2, "size": "p^(3/2)", "at": "4D saddle M = 4", "counterpart": "electroweak vacuum", "way": "value"},
        {"L": "8.4.a.a", "lmfdb": "8.4.a.a", "count": 2, "size": "p^(3/2)", "at": "4D band centre M = 0; threshold of the 4D product net",
         "counterpart": "electroweak vacuum", "way": "value"},
        {"L": "8.3.d.a", "lmfdb": "8.3.d.a", "count": 2, "size": "p", "at": "3D saddle M = 2", "cases": "44 of 44 primes below 200",
         "counterpart": None, "way": "value and equation"},
        {"L": "24.6.a.a", "lmfdb": "24.6.a.a", "count": 2, "size": "p^(5/2)", "at": "6D band centre E = 0, beside p^2 and p x 6.4.a.a",
         "cases": "44 of 44 primes below 200", "counterpart": None, "way": "equation"},
        {"L": "6.6.a.a, times p", "lmfdb": "6.6.a.a", "count": 2, "size": "p^(7/2)", "at": "8D band centre E = 0, beside p^3",
         "cases": "equation at p = 5 and 7", "counterpart": None, "way": "equation"},
        {"L": "8D band centre, the further piece", "lmfdb": None, "count": 4, "size": "p^(7/2)", "at": "8D band centre E = 0",
         "cases": "equation at p = 5 and 7", "counterpart": None, "way": "equation"},
        {"L": "16.3.c.a", "lmfdb": "16.3.c.a", "count": 2, "size": "p", "at": "threshold of the body-centred net", "counterpart": "QED electron, electric flux",
         "way": "value only"},
        {"L": "12.3.c.a", "lmfdb": "12.3.c.a", "count": 2, "size": "p", "at": "threshold of the face-centred net", "counterpart": None, "way": "value only"},
        {"L": "6D band edge (threshold of the free pair on the 3D mesh)", "lmfdb": None, "count": 4, "size": "p^(5/2)", "with": "(-1/p) p^2",
         "cases": "4 of 4 primes", "counterpart": None, "way": "equation and value", "conductor": 1440, "sign": -1,
         "centre": "zero of order 1 at s = 3", "values": "L(2) = -480 W_24 / pi^2, L(4) = (4/9) pi^2 W_24 (25 digits)", "whole_L_function": lf},
        {"L": "8D band edge (threshold of the free pair on the 4D mesh)", "lmfdb": None, "count": 6, "size": "p^(7/2)", "with": "p^3",
         "cases": "3 of 3 primes; does not split", "counterpart": None, "way": "equation and value", "conductor": 10080, "sign": -1,
         "centre": "zero of order 1 at s = 4", "values": "L(5) = (1024/405) pi^6 W_135, L(3) = -8192 W_137 / pi^2 (22 digits)",
         "whole_L_function": lf8},
    ],
    "spin_isospin": {
        "nucleon": "a general multivector of the 3D algebra; spin rotor on the left, isospin rotor on the right",
        "deuteron_channel": "grade 1 and 2 part of Psi1 conj(Psi2): spin 1, isospin 0",
        "neutron_pair_channel": "grade 1 and 2 part of conj(Psi1) Psi2: spin 0, isospin 1",
        "checks": "200 of 200 for each statement (channels.py)",
        "free_two_nucleon_formula": {"8 numbers": 6, "6 numbers": 58, "free 4D field": 152, "plane curve": 232},
        "open": "the two strengths are free; which channel binds is not derived",
    },
    "shells": {
        "atom": {"states": "2k^2", "series": "2 zeta(s-2)"},
        "oscillator": {"states": "k^2 + k", "series": "zeta(s-2) + zeta(s-1)", "filled": [2, 8, 20, 40, 70, 112], "measured_matched": "3 of 7"},
        "spin_orbit": {"states": "k^2 - k + 2", "series": "zeta(s-2) - zeta(s-1) + 2 zeta(s)", "filled": [2, 6, 14, 28, 50, 82, 126, 184],
                       "measured_matched": "5 of 7"},
        "either": "7 of 7",
        "values_at_0": {"atom": "0", "oscillator": "-1/12", "spin_orbit": "-11/12"},
        "pieces": "plain powers 1, p, p^2 only; no card",
    },
    "conjecture": {
        "degree": "supports: 22 of 22 (6 numbers), 16 of 16 (8 numbers)",
        "transitions": "supports, new kind: the binding threshold sits at the band edge and is placed by a value",
        "conductor": "supports: 38 of 38 and 38 of 38 bad pairs",
        "fingerprint": "supports: 6.4.a.a and 24.3.h.a are cards of other rungs",
        "values": "supports: two-number pieces 6 of 7 and 3 of 3 on other nets; the four- and six-number band-edge pieces have values equal to cross-products of 2 and 3 solutions (6D, 8D)",
        "rank": "does not bear on it yet: both threshold cards of the free pair have sign - and a zero of order 1; no count of solutions was set against it",
        "group": "contradicts the first half; the symmetry group labels the pieces and fixes the multiplicities",
        "prediction": "supports: 3D threshold 1 of 1; bad pairs 76 of 76; exchange-twisted counts 1240 of 1240; bad primes of the two threshold cards 2 of 2; parity rule on the two-number pieces 5 of 5 with j < n",
    },
    "lmfdb": "none of the 4 new pieces found (search by the factors at 11 and 13)",
    "band_centre": {"4D": "p + 8.4.a.a, 44 of 44", "6D": "p^2 + p x 6.4.a.a + 24.6.a.a, 44 of 44",
                    "8D": "p^3 + p x 6.6.a.a + four numbers of size p^(7/2), at p = 5 and 7", "check": load("centre_check.json") and load("centre_check.json")["6D"]},
    "literature": "Kloosterman moments and determinants of Bessel moments are known at E = 0 (Broadhurst-Roberts; Fresan-Sabbah-Yu); "
                  "the band-edge cards of conductor 1440 and 10080 were not found in one search; not settled",
}
json.dump(row, open(os.path.join(HERE, "row.json"), "w"), indent=1, ensure_ascii=False)
print("row.json written;", len(row["pieces"]), "pieces")
