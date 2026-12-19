"""Waves whose step factors are units, and a prediction read from them.

On the dodecahedron the shell T1 is mu = 3 - sqrt5, so t = c + 3 - sqrt5. With phi the golden ratio,
    X = -1/phi          gives  X + 1/X = -sqrt5
    Y = phi^(2k)        gives  Y + 1/Y = L(2k) = 2, 3, 7, 18, 47, 123, ...   (the Lucas numbers of even index)
so at c = L(2k) - 3 = -1, 0, 4, 15, 44, 120 the pair of shells has an exact wave whose step factors are powers of
the golden ratio. The massless point c = 4 is the case k = 2.

Prediction, made from the wave before the L-function is computed: at c = 15, 44, 120 (outside the strip of
pieces.py) the wave never returns to its start, and the L-function of the pair has a zero at the centre.
Check: PARI's order of the point, the sign, and the order of the zero where the conductor allows.

Part 2: the pair of Klein's faces at c = -1 has a zero and no wave in the box of slope.py. The slope fixes
(fraction) x (height of the missing wave), which says how far out the wave is.

Run time: 3 minutes.   python3 units.py   (after pieces.py, waves.py, slope.py)
"""
import json, os, sys, time
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import waves                         # noqa: E402
from waves import pari, mulK, inv    # noqa: E402

pari.allocatemem(4 * 10 ** 9)
pari("hgt(d, t, x, y) = { my(K = nfinit(w^2 - d), E = ellinit([0, t^2 - 8, 0, 16, 0], K)); ellheight(E, [x, y]); }")
pari("sgn(d, t) = { my(K = nfinit(w^2 - d), E = ellinit([0, t^2 - 8, 0, 16, 0], K)); [idealnorm(K, ellglobalred(E)[1]), ellrootno(E)]; }")
pari("ctr(d, t) = { my(K = nfinit(w^2 - d), E = ellinit([0, t^2 - 8, 0, 16, 0], K), L = lfuncreate(E), r = lfunorderzero(L)); [r, lfun(L, 1, r) / r!, lfun(L, 1)]; }")
pari("pair(d, t, x1, y1, x2, y2) = { my(K = nfinit(w^2 - d), E = ellinit([0, t^2 - 8, 0, 16, 0], K)); ellheight(E, [x1, y1], [x2, y2]); }")
pari("pers(d, t0, t1, k) = { my(out = List(), t, E); foreach([1, -1], e, t = (t0 + e * t1 * sqrt(d)) / k; E = ellinit([0, t^2 - 8, 0, 16, 0]); listput(out, E.omega[1])); Vec(out); }")

D = 5
PHI = (Fraction(1, 2), Fraction(1, 2))


def power(x, k):
    out = (Fraction(1), Fraction(0))
    for _ in range(k):
        out = mulK(out, x, D)
    return out


if __name__ == "__main__":
    res = {"unit_waves": [], "summary": {}}
    hit = tried = 0
    for k in range(0, 6):
        Y = power(PHI, 2 * k)
        X = tuple(-v for v in inv(PHI, D))
        Xi, Yi = inv(X, D), inv(Y, D)
        t = (X[0] + Xi[0] + Y[0] + Yi[0], X[1] + Xi[1] + Y[1] + Yi[1])
        assert t[1] == -1 and t[0].denominator == 1
        c = int(t[0]) - 3
        el = lambda v: f"Mod(({v[0]}) + ({v[1]})*w, w^2 - {D})"
        order = waves.order(X, t, D)
        N, sign = (int(v) for v in pari(f"sgn({D}, {el(t)})"))
        row = dict(k=k, c=c, X="-1/phi", Y=f"phi^{2 * k}", t=f"{t[0]} - sqrt5", order_of_the_wave=order,
                   conductor_norm=N, sign=sign, predicted=k >= 3)
        if N < 5 * 10 ** 10:
            t0 = time.time()
            r, lead, plain = pari(f"ctr({D}, {el(t)})")
            row["order_of_zero"], row["leading_value"], row["seconds"] = int(r), float(lead), round(time.time() - t0, 1)
            row["L(1)"] = float(plain)
            if order == 0 and int(r) == 2:                      # a double zero: two independent waves are expected
                per = pari(f"pers({D}, {int(t[0])}, -1, 1)")
                waves.B = 12
                found = sorted({waves.value(n, m, D) for n, m in waves.search(int(t[0]), -1, 1, D)},
                               key=lambda v: max(abs(v[0].numerator), v[0].denominator, abs(v[1].numerator), v[1].denominator))
                free = [x for x in found if waves.order(x, t, D) == 0][:24]
                pts = [waves.weier(x, t, D) for x in free]
                best = None
                for i in range(len(pts)):
                    for j in range(i + 1, len(pts)):
                        g = [[float(pari(f"pair({D}, {pts[a][0]}, {pts[a][1]}, {pts[a][2]}, {pts[b][1]}, {pts[b][2]})")) for b in (i, j)] for a in (i, j)]
                        det = g[0][0] * g[1][1] - g[0][1] * g[1][0]
                        if det > 1e-6 and (best is None or det < best[0]):
                            best = (det, i, j)
                row["waves_found"] = len(found)
                if best:
                    det, i, j = best
                    row["two_independent_waves"] = [dict(X=f"{free[a][0]} + ({free[a][1]}) sqrt5", Y=f"{pts[a][3][0]} + ({pts[a][3][1]}) sqrt5") for a in (i, j)]
                    row["regulator"] = det
                    row["second_order_ratio"] = float(lead) * D ** 0.5 / (float(per[0]) * float(per[1]) * det)
            if order == 0 and int(r) == 1:
                ts, xs, ys, _ = waves.weier(X, t, D)
                h = float(pari(f"hgt({D}, {ts}, {xs}, {ys})"))
                per = pari(f"pers({D}, {int(t[0])}, -1, 1)")
                row["height"] = h
                row["slope_ratio"] = float(lead) * D ** 0.5 / (float(per[0]) * float(per[1]) * h)
        if k >= 3:
            tried += 1
            tried -= "order_of_zero" not in row
            hit += order == 0 and row.get("order_of_zero", 0) >= 1
        res["unit_waves"].append(row)
        print(row)
        sys.stdout.flush()
    res["summary"]["zero_predicted_from_a_unit_wave"] = f"{hit} of {tried} computed (c = 15, 44); c = 120 has sign + and is not computed"
    print(res["summary"])

    # Part 2: the height predicted for the wave that was not found
    P = json.load(open(os.path.join(HERE, "pieces.json")))
    r = next(x for x in P["Klein faces, shells 8 and 8"]["strip"] if x["c"] == -1)
    per = pari("pers(7, 6, -1, 1)")
    prod = r["leading_value"] * 7 ** 0.5 / (float(per[0]) * float(per[1]))
    S = json.load(open(os.path.join(HERE, "slope.json")))
    hs = [x["height"] for fam, rows in S.items() if fam != "summary" for x in rows if x.get("height")]
    res["klein_faces_c_-1"] = dict(fraction_times_height=prod, largest_height_found_elsewhere=max(hs),
                                   note="fraction is 1/2, 1, 2, 4 or 8 in the 32 cases of slope.py")
    print(res["klein_faces_c_-1"])
    json.dump(res, open(os.path.join(HERE, "units.json"), "w"), indent=1)
