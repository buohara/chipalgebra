"""The ladder of curvature: the meshes {N,3} for N = 3 .. 13, and the fields in which their shells lie.

For each N: the group order, vertices, edges, faces, genus, the angle missing at a vertex, the sum of those angles
against 2 pi x (Euler number), and the equation of the shells on vertices and on faces split over the rationals.
A factor of degree n in the eigenvalue gives a piece with 2n numbers of size sqrt p on (mesh) x (square net).

Also: the cards over Q at the centre of a pair of shells, y^2 = x^3 + (W - 8) x^2 + 16 x with W = t^2 a whole
number that is not a square, for W below 60.

Run time: 1 minute.   python3 ladder.py
"""
import json, os, sys
from fractions import Fraction
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import cypari                        # noqa: E402
pari = cypari.pari
pari.allocatemem(2 * 10 ** 9)
from route import identify           # noqa: E402
import meshes                        # noqa: E402


def split(L):
    """[(degree, multiplicity, discriminant of the field, the factor)] of the characteristic equation, by PARI"""
    M = "[" + ";".join(",".join(str(int(v)) for v in row) for row in L) + "]"
    fa = pari(f"factor(charpoly({M}))")
    out = []
    for i in range(int(pari.matsize(fa)[0])):
        f, m = fa[i, 0], int(fa[i, 1])
        d = int(pari.poldegree(f))
        out.append(dict(degree=d, multiplicity=m, field_disc=int(pari.nfdisc(f)) if d > 1 else 1, factor=str(f)))
    return sorted(out, key=lambda r: (r["degree"], r["field_disc"], r["factor"]))


if __name__ == "__main__":
    res = {}
    for N in range(3, 14):
        m = meshes.mesh(N)
        L0, L1, L2 = meshes.laplacians(m)
        chi = m["nV"] - m["nE"] + m["nF"]
        deficit = Fraction(6, N) - 1                          # in units of pi, at each vertex
        row = dict(group_order=len(m["G"]), V=m["nV"], E=m["nE"], F=m["nF"], genus=(2 - chi) // 2,
                   angle_missing_at_a_vertex_in_pi=str(deficit), gauss_bonnet=bool(deficit * m["nV"] == 2 * chi),
                   vertices=split(L0), faces=split(L2))
        res[N] = row
        fields = sorted({(r["degree"], r["field_disc"]) for r in row["vertices"] + row["faces"] if r["degree"] > 1})
        print(f"N = {N:2d}: group {row['group_order']:5d}, V E F = {row['V']} {row['E']} {row['F']}, genus {row['genus']}, "
              f"missing angle {deficit} pi, Gauss-Bonnet {row['gauss_bonnet']}; fields (degree, discriminant): {fields}")
        sys.stdout.flush()
    # the cards over Q on the line W = t^2
    pari("card(W, D) = { my(E = ellminimalmodel(ellinit(elltwist(ellinit([0, W - 8, 0, 16, 0]), D))), g = ellglobalred(E)); [E[1..5], g[1], ellrootno(E)]; }")
    deck = {c["piece"] if "piece" in c else c.get("label") for c in json.load(open(os.path.join(HERE, "..", "cards.json")))["cards"]} \
        if isinstance(json.load(open(os.path.join(HERE, "..", "cards.json"))), dict) else set()
    line = {}
    for W in range(2, 60):
        if int(W ** 0.5) ** 2 == W:
            continue
        D = int(pari.coredisc(W))
        out = []
        for tw in (1, D):
            ai, Ncond, sign = pari(f"card({W}, {tw})")
            look = identify.curve([int(v) for v in ai], int(Ncond))
            out.append(dict(conductor=int(Ncond), sign=int(sign), card=look.get("L-function")))
        line[W] = out
    res["line_W"] = line
    light = {W: [o["card"] for o in v if o["conductor"] < 100] for W, v in line.items() if any(o["conductor"] < 100 for o in v)}
    print("cards of conductor below 100 on the line W = t^2:", light)
    json.dump(res, open(os.path.join(HERE, "ladder.json"), "w"), indent=1)
