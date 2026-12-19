"""Writes row.json: the row of the table for the colour triplet in the clock-and-shift background (B), with the
measured numbers taken from euler_B.json and hodge_B.json (written by euler_B.py and hodge_B.py). The statements that are not numbers are the
ones of FINDINGS.md.

Run from the repository root:  python3 mining/strong-su3/make_row.py        (under a second)
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "euler_B.json")))
H = json.load(open(os.path.join(HERE, "hodge_B.json")))

NAMES = {"0+": "a0 plus", "0-": "a0 minus", "2+": "a2 plus", "2-": "a2 minus"}
DEG = {"0+": 6, "0-": 10, "2+": 6, "2-": 10}


def euler_rows(key):
    return {p: {"equation": [1] + [(-1) ** (i + 1) * c for i, c in enumerate(v["e"])], "further_counts_reproduced": v["extra"],
                "factor_degrees": v["factor_degrees"]} for p, v in R["euler"][key].items()}


row = {
    "system": "strong/colour-triplet-clock-shift",
    "area": "strong",
    "mesh": "4D mesh (hypercubic), every kind of cell; three colours on every cell (48 parts per site)",
    "background": {
        "name": "B, clock and shift",
        "turns": "shift S on direction 1, clock C = diag(1, w, w^2) on direction 2 (w a cube root of unity), 1 on directions 3 and 4",
        "flux": "face 12: w^2 times 1 (one third of a unit, in the centre of SU(3)); no flux on the other five faces",
        "reduces_to": "the same operator as a U(1) field with one third of a unit of flux in the plane 12",
    },
    "parameter": "M = 8 + m^2; s = M - u3 - u4; tau = X1^3 + 1/X1^3 + X2^3 + 1/X2^3; u_i = X_i + 1/X_i",
    "equation": {
        "all cells (the field)": "(2 tau - 2 s^3 + 21 s)^2 = 27 (16 - s^2)",
        "vertex block (named check)": "s^3 - 6 s = tau",
        "checked": "both against singular 48 x 48 and 3 x 3 arrays and plain enumeration, p = 7 and 13 (count_B.py)",
    },
    "pieces": {
        "how": "the centre Z_3 x Z_3 acts on (X1, X2); its nine characters give three kinds of piece of the plane 12",
        "a0": "once: X + 1/X + Y + 1/Y = t (the free square net at t), genus 1",
        "a1": "four times, with its twist by -3: z^2 = (y^3 - 3 y - t)^2 - 4, genus 2",
        "a2": "four times, with its twist by -3: y^2 = x^3 - 48 x + 16 t^2 - 128, genus 1",
        "t": "s^3 - 6 s for the vertex block; a root tau of the all-cells equation for the field",
        "fibre_checks": "190 of 190 for each of a0, a1, a2 (p = 1 mod 3, 7..61); 48 of 48 over p^2 for p = 5, 11, 17",
    },
    "multiplicities": {
        "48 x 48 operator": {"all-cells equation of B": 8, "all-cells equation of A": 4, "free equation": 48},
        "3 x 3 vertex array": {"vertex equation of A, B, C": 1, "free equation": 3},
        "plane 12, count over p = 1 mod 3": {"a0": 1, "a1": 4, "a2": 4},
        "plane 12, L-function": {"L(a0)": 1, "L(a1)": 2, "L(a1 twisted by -3)": 2, "L(a2)": 2, "L(a2 twisted by -3)": 2},
        "4D vertex block": "(a0, a1, a2 at s^3 - 6 s) x (free plane 34 at M - s): 1, 4, 4; each splits into plus and minus at M = 0",
    },
    "degree": {
        "all cells, general M": {"measured": None, "computed_from_special_fibres": 40, "piece": "a0"},
        "all cells, M = 0": {"measured": "minus piece: more than 12 numbers at p = 7, more than 10 at p = 13",
                             "computed_from_special_fibres": "16 + 20", "piece": "a0"},
        "vertex block, general M": {"measured": "more than 8 numbers (M = 1, p = 17)", "computed_from_special_fibres": 18,
                                    "piece": "a0"},
        "vertex block, M = 0": {"a0": "6 + 10 (measured)", "a2": "6 + 10 (measured)", "a1": "not counted"},
        "vertex block, M = 2, -2": {"measured": "more than 12 numbers at M = 2, p = 7", "computed_from_special_fibres": 14, "piece": "a0"},
        "vertex block, M = 4, -4, 6, -6": {"measured": None, "computed_from_special_fibres": 16, "piece": "a0"},
        "plane 12 alone (plane check)": 26,
    },
    "size": "p^(3/2) for every number found on the 4D mesh; p^(1/2) in the plane check",
    "kinds_of_number": {
        "what": "numbers of p-adic size p^0, p^1, p^2, p^3 in each piece (vertex block, M = 0), computed from the two families "
                "and compared with the powers of p in the measured equations",
        "computed": H["hodge"],
        "primes_where_the_measured_slopes_equal_them": H["ordinary"],
        "a2 plus": "p times six numbers of size p^(1/2) at 8 of 8 primes: the pattern of an abelian variety of dimension 3",
        "a2 plus divided by p, equation at p": H["a2_plus_weight_1"],
    },
    "numbers_at_M_0_vertex_block": {NAMES[k]: {"degree": DEG[k], "primes": euler_rows(k)} for k in NAMES},
    "bad_primes_at_M_0": {
        "predicted": [2, 3, 5, 11],
        "rule": "p is bad when M meets a second special value x + y modulo p; x in {0, +-2, +-sqrt 6, +-1 +- sqrt 3}, y in {0, +-4}",
        "measured": {NAMES[k]: R["bad"][k] for k in NAMES},
        "good_primes_measured": {NAMES[k]: sorted(int(p) for p in R["euler"][k]) for k in NAMES},
    },
    "group": {
        "statement": "consistent with the whole symplectic group USp(6) (plus pieces) and USp(10) (minus pieces); SU(3) does not appear",
        "spread_of_first_sums_at_M_0": {NAMES[k]: R["spread"][k] for k in NAMES},
        "reference": "USp(d), d >= 6: mean x^2 = 1, mean x^4 = 3, mean x^6 = 15; mean of second sum / p^3 = -1",
        "where_the_gauge_group_shows": "only its centre: the pieces come 1 + 4 + 4 with twists by -3",
    },
    "rank": {"4D": "not determined",
             "plane check": {"E = 1": {"a0": "15.a, order 0", "a2": "135.a, order 1", "a2 twisted by -3": "135.b, order 0"},
                             "E = 3": {"a0": "195.a, order 0", "a2": "585.a, order 1", "a2 twisted by -3": "195.d, order 0"},
                             "E = 4": {"a0": "1320.f, order 1", "a2": "11880.c, order 1", "a2 twisted by -3": "11880.o, order 1"}}},
    "lmfdb": {
        "4D pieces at M = 0": {"a0 plus (degree 6, weight 3)": R["lmfdb"].get("0+"), "a0 minus (degree 10, weight 3)": R["lmfdb"].get("0-"),
                               "a2 plus divided by p (degree 6, weight 1)": H["lmfdb"],
                               "meaning": "an empty list: no L-function of the LMFDB has these factors at 7 and 13"},
        "plane check, label and times": {
            "E = 1": {"15.a": 1, "135.a": 2, "135.b": 2, "18225.c.54675.1 (genus 2, group SU(2)xSU(2))": 2,
                      "twist by -3 of the genus-2 curve, not looked up": 2},
            "E = 3": {"195.a": 1, "585.a": 2, "195.d": 2, "genus 2, conductor 47385, not in the LMFDB": 2, "its twist by -3": 2},
            "E = 4": {"1320.f": 1, "11880.c": 2, "11880.o": 2, "genus 2, conductor 200475, not in the LMFDB": 2, "its twist by -3": 2}},
    },
    "transitions": {
        "vertex block": {
            "plane 12, s": {"band edges": ["+-(1 + sqrt 3)", "+-2", "+-(sqrt 3 - 1)"], "saddles": ["0", "+-sqrt 6"]},
            "plane 34, M - s": {"band edges": ["+-4"], "saddle": ["0"]},
            "special M": "the 25 real sums x + y; whole numbers 0, +-2, +-4, +-6",
            "band": "-(5 + sqrt 3) <= M <= 5 + sqrt 3; the field without mass at M = 5 + sqrt 3 = 6.732, not a whole number",
        },
        "all cells": {
            "plane 12, s": "bands [-3.590, -3.322], [-3.112, -0.619], [0.620, 3.112], [3.322, 3.590]; edges and saddles are the roots "
                           "of the equation at tau = +-4 and 0 (strip_B.py)",
            "special M": "46 real sums; whole numbers +-2, +-6, and 0, +-4, +-8 from the ends of the conic",
            "band": "|M| <= 7.590; the field without mass at M = 7.590",
        },
    },
    "strip": [
        {"M": 0, "what": "centre of the band; the saddles of both planes coincide; mirror s -> -s",
         "vertex block": "a0: 6 + 10 numbers, a2: 6 + 10 numbers, all of size p^(3/2), not in the LMFDB",
         "all cells": "a0 minus piece: more than 12 numbers; computed 16 + 20"},
        {"M": 1, "what": "general value inside the band", "vertex block": "more than 8 numbers at p = 17; computed 18",
         "all cells": "computed 40"},
    ],
    "other_M": R["other_M"],
    "conjecture": {
        "degree": "contradicts: not 4. Vertex block at M = 0: 16 numbers for a0 (6 + 10) and 16 for a2, at 20 of 20 (piece, prime) cases; "
                  "all cells: more than 12. One piece of six (a2 plus) is p times the numbers of an abelian variety of dimension 3",
        "transitions": "supports: the special M are the sums of band edges and saddles of the two planes; the degree read from them "
                       "was right in 12 of 12 cases. All known physics",
        "conductor": "supports: at M = 0 the predicted odd bad primes 5 and 11 are bad in 8 of 8 (piece, prime) cases; "
                     "20 of 20 cases at 7, 13, 17, 19, 23, 29, 31, 37 are good",
        "fingerprint": "supports: B is U(1) with one third of a unit of flux (same arrays); its piece a0 at energy E is the free square "
                       "net at E^3 - 6 E (190 of 190 traces; 15.a at E = 1)",
        "values": "does not bear on it: no value was computed",
        "rank": "plane check only: a2 has a zero at s = 1 at 3 of 3 energies, from the point (8, 4t), which comes from the points at "
                "infinity of the plane curve and not from a wave; the plane curve has genus 13 and finitely many fraction waves",
        "group": "contradicts for this background: symplectic groups, no SU(3); only the centre Z_3 shows. The test is weak: "
                 "the flux lies in the centre",
        "prediction": "does not bear on it as stated; in the other direction 12 of 12 held: the degrees 6 and 10 and the bad primes "
                      "5 and 11 were read from the transitions before the count",
    },
    "other_backgrounds": {
        "A, octahedral": {
            "turns": "quarter turns of the cube about x, y, z on directions 1, 2, 3; 1 on direction 4",
            "flux": "faces 12, 13, 23: a turn of order 3, not in the centre",
            "vertex block": "(s - u1)(s - u2)(s - u3) + sum_i (s - u_i)(u_i^2 - 4) = 0, s = M - u4",
            "all cells": "degree 12 in s, does not split (all_cells_A.txt)",
            "checked": "against singular 3 x 3 and 48 x 48 arrays at p = 5, 7, every M (count_A.py)",
            "reduces_to": "the SU(2) quarter-turn background on spin 1; counts differ from the SU(2) quadric at 7 of 7 primes",
            "numbers_per_prime": "not attempted",
        },
        "C, mixed": {"turns": "S, C, diag(1, -1, -1), 1", "vertex block": "whole-number cubic (equations.py)", "all cells": "not derived"},
    },
    "scripts": ["equations.py", "su3lib.py", "count_B.py", "euler_B.py", "strip_B.py", "hodge_B.py", "split_B.py", "mass2_B.py", "cells_B_attempt.py", "count_A.py", "third_turn.py", "make_row.py"],
}
json.dump(row, open(os.path.join(HERE, "row.json"), "w"), indent=1)
print("row.json written:", len(json.dumps(row)), "characters")
