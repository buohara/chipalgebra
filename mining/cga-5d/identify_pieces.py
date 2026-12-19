"""Task 4: identification of the pieces.

    A. M = 0 (free row): the five numbers split at every prime into 1 + 2 + 2. They are matched against modular
       forms of weight 3 computed by PARI (no database needed), and the forms are then named by one LMFDB query.
           (60/p) p^2                                   one number
           p a_p(g) as the sum of a pair                g: weight 3, level 15, complex multiplication by sqrt(-15)
           (60/p) (eps a_p(h)^2 - 2 p^2) as the sum of a pair, eps = (-15/p)
                                                        h: weight 3, level 60, four conjugate forms
       The first and third lines together are the symmetric square of h, twisted by (-4/p): three numbers.
    B. Theory C at m = 0, branch (i) (the massless 3D mesh, M = 6): two numbers with sum a_p(f), f of weight 3, level 24.
    C. Pieces of even degree searched in the LMFDB by their factors at three primes (identify.lfunctions):
       the four numbers at M = 10, 6, 2 (degree 4, weight 4), the four numbers of the doubler at M = 6 (degree 4,
       weight 3), the six numbers of the doubler at M = 0 (degree 6, weight 3).
    D. The four numbers at M = 10, 6, 2 as products of two pairs. If the pairs have sums a1, a2 and products p, p^3,
       then A = a1^2 solves p^3 A^2 - (e2 + 2 p^4) A + p e1^2 = 0. The discriminant is recorded up to squares.
Writes identify.json.

Run:  python3 mining/cga-5d/identify_pieces.py      under a minute with the cache (six database queries)
"""
import json
import os

import cypari
import sympy as sp

import engine
from engine import count
from route import identify

HERE = os.path.dirname(os.path.abspath(__file__))
pari = cypari.pari
x = sp.Symbol("x")


def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def five(p, M):
    s = engine.power_sums(p, 5, M, 3)
    c = [c for c in count.euler_factor(s, 5, 4, p) if c["sizes"] and c["whole"]]
    return c[0]["e"], c[0]["sign"]


def split_m0(p):
    """(a_C / p, a_B) at M = 0: the sums of the two pairs after removing the number (60/p) p^2"""
    e, s = five(p, 0)
    poly = sp.Poly(x ** 5 + sum((-1) ** (i + 1) * e[i] * x ** (4 - i) for i in range(5)), x)
    q, r = sp.div(poly, sp.Poly(x - leg(60, p) * p * p, x))
    assert r.is_zero
    fs = [f for f, k in q.factor_list()[1] for _ in range(k)]
    if leg(-15, p) == -1:                       # the pair of g is p^2, -p^2
        assert sorted(f.degree() for f in fs) == [1, 1, 2]
        quad = [f for f in fs if f.degree() == 2][0]
        return 0, int(-quad.all_coeffs()[1])
    sums = [int(-f.all_coeffs()[1]) for f in fs]
    assert len(sums) == 2
    c = [a for a in sums if a % p == 0]
    assert len(c) == 1
    return c[0] // p, [a for a in sums if a != c[0]][0]


def main():
    pari.allocatemem(10 ** 9)
    out = {}
    primes = [p for p in engine.PRIMES if p >= 7]

    print("A. M = 0")
    data = {p: split_m0(p) for p in primes}
    mf = pari("mfinit([15,3,-15],0)")
    B = pari.mfeigenbasis(mf)
    okg = None
    for i in range(len(B)):
        co = pari.mfcoefs(B[i], 100)
        hits = sum(int(co[p]) == data[p][0] for p in primes)
        if hits == len(primes):
            okg = [int(co[n]) for n in range(1, 32)]
    print(f"   pair C = p x (numbers of g), g of weight 3 and level 15 with character (-15/.): {'%d of %d primes' % (len(primes), len(primes)) if okg else 'no match'}")
    mf = pari("mfinit([60,3,-15],0)")
    B = pari.mfeigenbasis(mf)
    F = pari.mffields(mf)
    okh = 0
    for i in range(len(B)):
        co = pari.mfcoefs(B[i], 100)
        hits = 0
        for p in primes:
            v = pari(f"lift(Mod(({co[p]})^2,{F[i]}))*kronecker(-15,{p})")
            hits += str(v) == str(leg(60, p) * data[p][1] + 2 * p * p)
        if hits == len(primes):
            okh = hits
            fieldh = str(F[i])
    print(f"   pair B: (60/p) (sum of the pair) + 2 p^2 = (-15/p) a_p(h)^2, h of weight 3 and level 60 with character (-15/.), "
          f"coefficient field {fieldh if okh else None}: {okh} of {len(primes)} primes")
    rows = identify._query("SELECT label, dim, char_conductor, is_cm, traces[1:31] FROM mf_newforms WHERE weight = 3 AND level IN (15, 24, 60) "
                           "ORDER BY label", ())
    labels = {}
    if rows is None:
        print("   LMFDB not reached: labels not looked up")
    else:
        for label, dim, cc, cm, tr in rows:
            tr = [int(t) for t in tr]
            if okg and int(dim) == 1 and tr == okg:
                labels["g"] = label
            if int(dim) == 4 and label.startswith("60.3.") and int(cc) == 15:
                labels.setdefault("h", []).append(label)
        print(f"   LMFDB labels: g = {labels.get('g')}; h = {labels.get('h')} (the forms of dimension 4 at level 60 with character of conductor 15)")
    out["M=0"] = {"one": "(60/p) p^2", "g": labels.get("g"), "h": labels.get("h"), "g_primes": len(primes) if okg else 0, "h_primes": okh,
                  "pairs": {str(p): {"a_g": data[p][0], "sum_B": data[p][1]} for p in primes}}

    print("B. theory C, m = 0, branch (i): the massless 3D mesh")
    nc = json.load(open(os.path.join(HERE, "null_cells.json")))
    two = {int(p): e for p, e in nc["massless_two"].items()}
    mf = pari("mfinit([24,3,-24],0)")
    Bs = pari.mfeigenbasis(mf)
    Fs = pari.mffields(mf)
    lab = None
    for i in range(len(Bs)):
        if int(pari.poldegree(Fs[i])) != 1:
            continue
        co = pari.mfcoefs(Bs[i], 100)
        if all(int(co[p]) == two[p][0] and two[p][1] == leg(-24, p) * p * p for p in two):
            tr = [int(co[n]) for n in range(1, 32)]
            for label, dim, cc, cm, t in rows or []:
                if int(dim) == 1 and [int(v) for v in t] == tr:
                    lab = label
            print(f"   the two numbers are those of a form of weight 3, level 24, character (-24/.): {len(two)} of {len(two)} primes; LMFDB label {lab}")
            break
    else:
        print("   no match at level 24")
    out["massless 3D"] = {"label": lab, "primes": len(two)}

    print("C. searches in the LMFDB by factors at three primes")
    fr = json.load(open(os.path.join(HERE, "free_row.json")))

    def factor(e):
        return [1] + [(-1) ** (i + 1) * int(v) for i, v in enumerate(e)]

    searches = []
    for M in ("10", "6", "2"):
        searches.append((f"free row, M = {M}: four numbers of size p^2", 4, 4, {p: factor(fr["special"][M][str(p)]["e"]) for p in (7, 11, 13)}))
    searches.append(("theory C, branch (ii), M = 6: four numbers of size p^(3/2)", 4, 3,
                     {p: factor(nc["massless_four"][str(p)]["e"]) for p in (5, 7, 11)}))
    searches.append(("theory C, branch (ii), M = 0: six numbers of size p^(3/2)", 6, 3,
                     {p: factor(nc["six"][f"{p},0"]) for p in (7, 11, 13)}))
    out["searches"] = []
    for name, deg, w, euler in searches:
        res = identify.lfunctions(deg, w, euler)
        verdict = "not looked up" if res is None else ("not in the LMFDB" if not res else [r["label"] for r in res])
        print(f"   {name}: degree {deg}, weight {w}: {verdict}")
        print(f"      factors: " + "; ".join(f"p = {p}: {c}" for p, c in euler.items()))
        out["searches"].append({"piece": name, "degree": deg, "weight": w, "euler": {str(p): c for p, c in euler.items()}, "result": verdict})
    print("D. the four numbers at a special value as products of two pairs: the discriminant up to squares")
    out["pairs_over_quadratic_field"] = {}
    for M, D in (("10", 30), ("6", 6), ("2", 3)):
        hit = tot = 0
        for p, v in fr["special"][M].items():
            p, e = int(p), v["e"]
            if v["sign"] != 1:
                continue
            disc = (e[1] + 2 * p ** 4) ** 2 - 4 * p ** 4 * e[0] ** 2
            core = 1
            for q, k in sp.factorint(disc).items():
                if k % 2:
                    core *= q
            tot += 1
            hit += core == D
        print(f"   M = {M}: discriminant = {D} x square at {hit} of {tot} primes with ({D}/p) = +1: the squares of the two pair sums are conjugate in Q(sqrt {D})")
        out["pairs_over_quadratic_field"][M] = {"field": f"Q(sqrt {D})", "primes": hit, "tried": tot}
    json.dump(out, open(os.path.join(HERE, "identify.json"), "w"), indent=1)
    print("wrote identify.json")


if __name__ == "__main__":
    main()
