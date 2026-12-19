"""The slope at the centre against the exact wave, and the two waves predicted from a zero.

For a pair with a zero of order 1 at the centre and a wave P that never returns (waves.py):
    L'(1) sqrt(d) / (real period x real period x height of P)
is computed, with the height from PARI. A simple fraction means that the slope is read from the wave.

The search box of waves.py found no wave at two c with a zero. The zero predicts one. The box is doubled here.

Run time: 1 minute.   python3 slope.py   (after pieces.py and waves.py)
"""
import json, os, sys
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import waves                         # noqa: E402
from waves import pari               # noqa: E402

pari("hgt(d, t, x, y) = { my(K = nfinit(w^2 - d), E = ellinit([0, t^2 - 8, 0, 16, 0], K)); ellheight(E, [x, y]); }")
pari("pers(d, t0, t1, k) = { my(out = List(), t, E); foreach([1, -1], e, t = (t0 + e * t1 * sqrt(d)) / k; E = ellinit([0, t^2 - 8, 0, 16, 0]); listput(out, E.omega[1])); Vec(out); }")
P = json.load(open(os.path.join(HERE, "pieces.json")))
fams = {"dodecahedron vertices, shells T1 and T2": (lambda c: (c + 3, -1, 1), 5),
        "Klein vertices, shells 8 and 8": (lambda c: (c + 2, -1, 1), 2),
        "Klein vertices, shells 7 and 7": (lambda c: (2 * c + 7, -1, 2), 17),
        "Klein faces, shells 8 and 8": (lambda c: (c + 7, -1, 1), 7)}
res, simple, tried, missed = {}, 0, 0, []
for name, (tf, d) in fams.items():
    rows = []
    for r in P[name]["strip"]:
        if r.get("order_of_zero") != 1:
            continue
        c = r["c"]
        t0, t1, k = tf(c)
        t = (Fraction(t0, k), Fraction(t1, k))
        waves.B = 8
        found = sorted({waves.value(n, m, d) for n, m in waves.search(t0, t1, k, d)},
                       key=lambda v: max(abs(v[0].numerator), v[0].denominator, abs(v[1].numerator), v[1].denominator))
        free = [x for x in found if waves.order(x, t, d) == 0]
        box = 8
        if not free:
            waves.B = box = 16
            found = sorted({waves.value(n, m, d) for n, m in waves.search(t0, t1, k, d)},
                           key=lambda v: max(abs(v[0].numerator), v[0].denominator, abs(v[1].numerator), v[1].denominator))
            free = [x for x in found if waves.order(x, t, d) == 0]
            missed.append(dict(family=name, c=c, found_in_box_16=bool(free),
                               X=f"{free[0][0]} + ({free[0][1]}) sqrt({d})" if free else None))
        if not free:
            rows.append(dict(c=c, wave=None))
            continue
        hs = []
        for x in free[:8]:
            ts, xs, ys, Y = waves.weier(x, t, d)
            hs.append((float(pari(f"hgt({d}, {ts}, {xs}, {ys})")), x, Y))
        h, x, Y = min(hs, key=lambda v: v[0])                       # the wave of least height found
        per = pari(f"pers({d}, {t0}, {t1}, {k})")
        ratio = r["leading_value"] * abs(r["disc"]) ** 0.5 / (float(per[0]) * float(per[1]) * h)
        best = Fraction(ratio).limit_denominator(64)
        ok = abs(ratio - float(best)) < 1e-9 * max(1, abs(ratio))
        tried += 1
        simple += ok
        rows.append(dict(c=c, X=f"{x[0]} + ({x[1]}) sqrt({d})", Y=f"{Y[0]} + ({Y[1]}) sqrt({d})", height=h,
                         slope=r["leading_value"], ratio=ratio, fraction=str(best) if ok else None, box=box))
        print(f"{name}, c = {c:3d}: X = {x[0]} + ({x[1]}) sqrt({d}), Y = {Y[0]} + ({Y[1]}) sqrt({d}), height {h:.6f}, "
              f"L'(1) sqrt(d) / (periods x height) = {ratio:.9f} {'= ' + str(best) if ok else '(no simple fraction)'}")
        sys.stdout.flush()
    res[name] = rows
res["summary"] = dict(simple_fraction=f"{simple} of {tried}", predicted_waves=missed)
print(res["summary"])
json.dump(res, open(os.path.join(HERE, "slope.json"), "w"), indent=1)
