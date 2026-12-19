"""At the centre of a pair of conjugate shells t^2 is a whole number d, and the four numbers split into two cards
of curves over Q:  y^2 = x^3 + (d - 8) x^2 + 16 x  and its twist by d. Labels from the LMFDB; one check by counting.

Run time: 10 s.   python3 split.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import cypari                        # noqa: E402
pari = cypari.pari
pari.allocatemem(10 ** 9)
from route import identify           # noqa: E402
import curved                        # noqa: E402

pari("card(d, D) = { my(E = ellminimalmodel(ellinit(elltwist(ellinit([0, d - 8, 0, 16, 0]), D))), g = ellglobalred(E), r); r = ellanalyticrank(E); [E[1..5], g[1], ellrootno(E), r[1]]; }")
CASES = {"N = 5, dodecahedron: vertices at c = -3, faces at c = -5": (5, [1, -6, 4], -3),
         "N = 7, Klein: vertices, shells 8 and 8 at c = -2, shells 6 and 6 at c = -3": (2, [1, -4, 2], -2),
         "N = 7, Klein: faces at c = -7": (7, [1, -14, 42], -7),
         "N = 8: vertices 3 -+ sqrt 3 at c = -3": (3, [1, -6, 6], -3),
         "N = 8: faces 8 -+ sqrt 8 at c = -8": (8, [1, -16, 56], -8),
         "N = 10: faces 10 -+ sqrt 20 at c = -10": (20, [1, -20, 80], -10),
         "N = 11: faces 11 -+ sqrt 11 at c = -11": (11, [1, -22, 110], -11),
         "N = 12: faces 12 -+ sqrt 12 at c = -12": (12, [1, -24, 132], -12),
         "N = 12: vertices 3 -+ sqrt 6 at c = -3": (6, [1, -6, 3], -3),
         "N = 13: faces 13 -+ sqrt 13 at c = -13 (39.a predicted from the line W = t^2 before this count)": (13, [1, -26, 156], -13)}
DECK = {c["id"] for c in json.load(open(os.path.join(HERE, "..", "cards.json")))}
res = {}
for name, (d, quad, c) in CASES.items():
    out = []
    for D in (1, int(pari.coredisc(d))):
        ai, N, sign, rank = pari(f"card({d}, {D})")
        look = identify.curve([int(v) for v in ai], int(N))
        out.append(dict(twist=D, conductor=int(N), sign=int(sign), order_of_zero=int(rank), card=look.get("L-function"), in_deck=look.get("L-function") in DECK,
                        coefficients=[int(v) for v in ai]))
    ok = tried = 0
    if quad:
        for p in (7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
            if any(o["conductor"] % p == 0 for o in out):
                continue
            a = [int(pari(f"ellap(ellinit({o['coefficients']}), {p})")) for o in out]
            want = [a[0] + a[1], a[0] ** 2 + a[1] ** 2 - 4 * p, a[0] ** 3 + a[1] ** 3 - 3 * p * (a[0] + a[1])]
            tried += 1
            ok += curved.piece_sums(quad, c, p) == want
    res[name] = dict(t_squared=d, cards=out, counts_equal=f"{ok} of {tried}")
    print(name, "| t^2 =", d, "|", [(o["card"], "in deck" if o["in_deck"] else "NOT in deck", "sign %+d" % o["sign"], "zero %d" % o["order_of_zero"]) for o in out], "| counts over p, p^2, p^3 equal:", ok, "of", tried)
json.dump(res, open(os.path.join(HERE, "split.json"), "w"), indent=1)
