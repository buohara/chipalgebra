"""Write row.json, the row of the table for this model. The strip (conductor and order of vanishing of the two
curves along M) is computed here with PARI; the other entries are the measured results of the scripts named in
each entry, as reported in FINDINGS.md.

Run:  python3 mining/su2-background/row.py        (about 5 seconds)
"""
import json
import os

import cypari

pari = cypari.pari
HERE = os.path.dirname(os.path.abspath(__file__))


def strip(eq, c):
    out = {}
    for M in range(13):
        E = pari(f"ellminimalmodel(ellinit(ellfromeqn({eq(M, c)})))")
        N = int(pari.ellglobalred(E)[0])
        out[str(M)] = {"conductor": N, "order_of_vanishing": int(pari.ellanalyticrank(E)[0]),
                       "bad_primes_above_3": [int(q) for q in pari.factor(N)[0] if int(q) > 3]}
    return out


E_M = lambda M, c: f"y^2-((x-({M}))^2-4)*(x^2-{4 * c})"
E0_M = lambda M, c: f"y^2+(x^2-{2 * (c - 8)})*((x-({M}))^2-4)"

row = {
    "model": "electroweak: a doublet multivector field on all cells of the 4D mesh in a fixed SU(2) background of quarter turns",
    "folder": "mining/su2-background",
    "area": "electroweak",
    "parameter": "M (whole-number mass); block A: M = sqrt2 (mu + 5) + 2, block B: M = sqrt2 (mu + 7) + 2, D^2 psi = mu psi",
    "notation": "u_i = X_i + 1/X_i, s = u1+u2+u3, r = u1^2+u2^2+u3^2, chi = square test, q = field size",
    "equations": {
        "block_A": "(M - s - u4)^2 + r = 12   (32 of the 64 parts of the real field)",
        "block_B": "(M - s - u4)^2 + r = 20   (the other 32 parts)",
        "vertex_field_alone": "(M - s - u4)^2 + r = 12 with M = sqrt2 (mu + 6) + 2; the diagonal part of D^2, a check only",
        "general_angle": "(lam + 6 -+ 2 sin^2 t - s cos t)^2 + sin^2 t |d|^2 = 0 (A), 16 sin^4 t (B)",
        "isotropic": "(2(M - u4) - v1 - v2 - v3)^2 + v1^2 + v2^2 + v3^2 = 24 (A), 40 (B); v = 2Y + 1/Y",
        "checks": "limit t -> 0: two copies of u1+u2+u3+u4 = M; modulo 10007: 32 + 32 parts (equation.py)",
    },
    "weight": 3,
    "size": "p^(3/2)",
    "degree": {
        "euler_number": {"block_A": -240, "block_B": -256, "how": "by hand; each identified piece agrees (9 of 9 kinds)"},
        "background_alone_full_weight": {"block_A": 2, "block_B": 4},
        "new_numbers_at_most": {"block_A": 126, "block_B": 134},
        "free_field_for_comparison": "Euler number 15 in size, 4 numbers",
    },
    "count": "N(M) = sum_j binom(3,j) (T[j][0] + T[j][1](M)); T = mirror sums over the quadric (su2count.py)",
    "pieces": {
        "block_A": [
            {"L": "96.a", "times": 3, "numbers": 2, "in": "T[1][0]", "form": "p x (size sqrt p)", "curve": "y^2=(x^2-4)(x^2-12)", "cases": "428 of 428 primes < 3000"},
            {"L": "32.a", "times": 8, "numbers": 2, "in": "T[2][0] (6), T[3][0] (2)", "cm": -4, "curve": "y^2=x(x-4)(x-8); y^2=x^3-6x^2+x", "cases": "428 of 428"},
            {"L": "48.a", "times": 3, "numbers": 2, "in": "T[2][0]", "note": "24.a twisted by -1", "curve": "y^2=x(x-4)(x-8)(x-12)", "cases": "428 of 428"},
            {"L": "96.4.a.b", "times": 1, "numbers": 2, "in": "T[3][0]", "form": "weight 4, not divisible by p; the background alone", "order_of_vanishing_at_centre": 1, "cases": "428 of 428"},
            {"L": "E_M", "times": 1, "numbers": 2, "in": "T[0][1]", "curve": "y^2=((x-M)^2-4)(x^2-48)", "at_M=8": "1872.d", "cases": "427 of 427 (M=8), 426 of 426 (M=3), 427 of 427 (M=5)"},
            {"L": "genus-3 curve C_M twisted by -3", "times": 3, "numbers": 6, "in": "T[1][1]", "lmfdb": "not found", "cases": "74 of 74 (M=8), 73 of 73 (M=3), 73 of 73 (M=5), p < 400"},
            {"L": "six numbers of T+", "times": 3, "numbers": 6, "in": "T[2][1], even under the swap", "identified": False, "cases": "4 of 4 good pairs (p, M) (plus.py)"},
            {"L": "E0_M", "times": 1, "numbers": 2, "in": "T[3][1], symmetric part", "curve": "y^2=-(x^2-8)((x-M)^2-4)", "at_M=8": "5152.e", "cases": "3665 of 3665 pairs (p, M)"},
            {"L": "new: T-", "times": 3, "numbers_at_most": 19, "in": "T[2][1], odd under the swap", "identified": False},
            {"L": "new: T_sgn", "times": 1, "numbers_at_most": 25, "in": "T[3][1]", "identified": False},
            {"L": "new: T_std", "times": 2, "numbers_at_most": 22, "in": "T[3][1]", "identified": False},
        ],
        "block_B": [
            {"L": "40.a", "times": 3, "numbers": 2, "in": "T[1][0]", "curve": "y^2=(x^2-4)(x^2-20)", "cases": "427 of 427"},
            {"L": "48.a", "times": 6, "numbers": 2, "in": "T[2][0]", "curve": "y^2=x(x-4)(x-16)", "cases": "427 of 427"},
            {"L": "240.d", "times": 3, "numbers": 2, "in": "T[2][0]", "note": "15.a twisted by -1", "curve": "y^2=x(x-4)(x-16)(x-20)", "cases": "427 of 427"},
            {"L": "96.a", "times": 3, "numbers": 2, "in": "T[3][0]", "curve": "y^2=x(x-4)(x-12)"},
            {"L": "24.a", "times": 5, "numbers": 2, "in": "T[3][0]", "note": "48.a twisted by -1", "curve": "y^2=x(x-4)(x-12)(x-16); y^2=x^3-14x^2+x"},
            {"L": "new: W", "times": 1, "numbers": 4, "in": "T[3][0]", "form": "weight 3, not divisible by p; the background alone", "lmfdb": "not found",
             "euler_factors": {"7": [0, 350, 0, 117649], "11": [-32, 1430, -42592, 1771561], "13": [12, 910, 26364, 4826809],
                               "17": [-4, -4522, -19652, 24137569], "19": [24, 9766, 164616, 47045881], "23": [4, 5198, 48668, 148035889]},
             "euler_factor_convention": "x^4 - e1 x^3 + e2 x^2 - e3 x + e4", "cases": "fixed by two sums; 9 of 9 further sums"},
            {"L": "E_M", "times": 1, "numbers": 2, "in": "T[0][1]", "curve": "y^2=((x-M)^2-4)(x^2-80)", "at_M=8": "4400.c", "cases": "426 of 426, 425 of 425, 425 of 425"},
            {"L": "T[1][1]", "times": 3, "numbers": 6, "identified": False, "note": "six numbers and two classes by Euler number; moments 1.002, 3.010, 15.07"},
            {"L": "six numbers of T+", "times": 3, "numbers": 6, "identified": False, "cases": "6 of 6 good pairs (p, M)"},
            {"L": "E0_M", "times": 1, "numbers": 2, "in": "T[3][1], symmetric part", "curve": "y^2=-(x^2-24)((x-M)^2-4)", "at_M=8": "5472.g", "cases": "3665 of 3665"},
            {"L": "new: T-", "times": 3, "numbers_at_most": 19, "identified": False},
            {"L": "new: T_sgn", "times": 1, "numbers_at_most": 29, "identified": False},
            {"L": "new: T_std", "times": 2, "numbers_at_most": 24, "identified": False},
        ],
    },
    "special_values": {
        "rule": "X4 = +-1, k space step factors at +-1, the others at u = rho, rho^2 = (c-4k)/(4-k); M = (4-k) rho + signs",
        "block_A": ["0", "+-4", "+-8", "+-2sqrt2+-2", "+-2sqrt2+-6", "+-2sqrt6", "+-2sqrt6+-4", "+-4sqrt3+-2"],
        "block_A_standing": "16 double points at every M (X_a = +-1, rho = 0)",
        "block_B": ["+-2sqrt2", "+-2sqrt2+-4", "+-2sqrt2+-8", "+-2sqrt6+-2", "+-2sqrt6+-6", "+-4sqrt3", "+-4sqrt3+-4", "+-4sqrt5+-2"],
        "transitions": {"block_A": "all of the list", "block_B": ["+-2sqrt2", "+-2sqrt2+-4", "+-2sqrt2+-8"],
                        "condition": "the singular point has unit step factors"},
        "band_edge": {"block_A": {"M": "2+4sqrt3", "mu": -0.101021}, "block_B": {"M": "8+2sqrt2", "mu": -0.757359}},
        "search_modulo_primes": "7 of 7 primes for each block (equation.py)",
    },
    "strip": {
        "E_M": {"block_A": strip(E_M, 12), "block_B": strip(E_M, 20)},
        "E0_M": {"block_A": strip(E0_M, 12), "block_B": strip(E0_M, 20)},
        "bad_prime_rule": "bad primes above 3 = primes of the piece's special values and fixed branch points: 52 of 52 curves",
        "second_moments_M=1..12": {"T[2][1]": "1.7 to 2.2", "T[3][1]": "4.9 to 6.7"},
        "second_moments_M=0": {"block_A": [3.6, 11.0], "block_B": [3.8, 10.3]},
    },
    "group": {
        "gauge_group_SU2_appears": False,
        "what_appears": "the group of 96 elements (four mirrors, permutations of three directions; the cube group of the turns "
                        "times the mirror of direction 4) indexes the pieces and fixes the multiplicities",
        "moments_2_4_6": {
            "96.4.a.b": [0.966, 1.902, 4.79], "32.a": [0.953, 2.800, 9.21], "W": [0.933, 2.629, 11.16],
            "T[1][1] over M": {"A": [0.992, 2.944, 14.49], "B": [1.002, 3.010, 15.07]},
            "T[2][1] over M": {"A": [1.987, 11.890, 119.55], "B": [1.992, 11.937, 119.38], "expected": [2, 12, 120]},
            "T[3][1] over M": {"A": [5.949, 106.003, 3147.45], "B": [5.980, 105.781, 3088.01], "expected": [6, 107, 3155]},
        },
        "verdict": {"curves": "SU(2), 32.a with complex multiplication", "W": "nearest USp(4), not converged",
                    "new pieces": "each one piece with the full symplectic moments 1, 3, 15"},
        "isotropic": "twist by chi(2) (the field Q(sqrt 2) of the turns) on T[1][0], T[2][0], T[3][0]: 237 of 237 primes each",
    },
    "rank": {
        "96.4.a.b": {"order_at_centre": 1, "sign": -1, "L'(2)": "1.758092105886944818694812"},
        "1872.d": 1, "4400.c": 2,
        "fraction_waves": {"block_A": "whole M = 0, 4, 8 only (X_a = +-1)", "block_B": "none with numerators and denominators up to 6"},
    },
    "conjecture": {
        "degree": {"verdict": "contradicts 'degree = dimension'; supports 'turns raise it'", "cases": "Euler number -240, -256 against 15"},
        "transitions": {"verdict": "supports, with the unit-step condition", "cases": "block A 1 of 1; block B 0 of 1 without the condition, 1 of 1 with it"},
        "conductor": {"verdict": "supports, piece by piece", "cases": "52 of 52 curves; 3 of 3 genus-3; 4 of 4 failed fits at predicted pairs"},
        "fingerprint": {"verdict": "supports weakly", "cases": "5 of 11 identified classes occur elsewhere: 15.a, 24.a, 48.a, 96.a (kb), 40.a (crystals-3d)"},
        "values": {"verdict": "does not bear", "cases": "one test, 0 relations of 1014"},
        "rank": {"verdict": "contradicts the plain form in 4D", "cases": "zero of E_M and fraction wave agree at 3 of 13 M (A), 0 of 13 (B)"},
        "group": {"verdict": "contradicts 'the gauge group appears'; supports 'the symmetry of the system organises the pieces'",
                  "cases": "second moments 2 and 6 at 2 of 2 blocks and 24 of 24 whole M; no SU(2)-tied group among 14 pieces"},
        "prediction": {"verdict": "supports, small cases", "cases": "band edge of block A 1 of 1; rank 9 of T+ 1 of 1; bad primes of E0_M 26 of 26; block B band edge failed"},
    },
    "failed": [
        "count.convolve on signed pieces above q = 46000",
        "T[3][0] of block A as four numbers of full weight",
        "Euler factors of T-, T_sgn, T_std by power sums",
        "T+ as eight mirrored numbers",
        "T+ as the genus-3 curve of T[1][1]",
        "LMFDB search for W and for C_8 twisted by -3",
        "value test: 0 of 1014",
        "block B band edge as the largest special value",
        "isotropic T[2][0] without the twist: 176 of 237",
    ],
    "open": [
        "numbers of T-, T_sgn, T_std; try the further split at M = 0",
        "the curve behind the six numbers of T+; T[1][1] of block B",
        "W of block B",
        "the term chi(-1) p^2 in the isotropic block A at M = 0",
        "a value test with this background's own Green function",
    ],
    "scripts": ["equation.py", "su2count.py", "collect.py", "pieces.py", "symmetry.py", "plus.py", "group.py", "strip.py", "values.py", "row.py"],
}

with open(os.path.join(HERE, "row.json"), "w") as f:
    json.dump(row, f, indent=1)
print("row.json written:", len(row["pieces"]["block_A"]), "pieces in block A,", len(row["pieces"]["block_B"]), "in block B")
