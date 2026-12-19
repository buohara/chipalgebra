"""The second wave at a double zero, and the wave missing at Klein's faces, in a larger box.

units.py finds a zero of order 2 at the centre for the dodecahedron pair at c = 15 and c = 44, and one exact wave
(the unit wave). A double zero asks for a second wave independent of the first. The slope, or the second-order
coefficient, fixes (fraction) x (regulator), so the size of the missing wave is known roughly in advance.

The search is the one of waves.py, X = n / m with n, m = a + b sqrt d, cut into slices over a to save memory.

Run time: 30 s.   python3 second.py   (after units.py); the box is |a|, |b| <= 60
"""
import json, os, sys, time
from fractions import Fraction
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import waves                         # noqa: E402
from waves import pari, mulK, is_square    # noqa: E402

pari("pair(d, t, x1, y1, x2, y2) = { my(K = nfinit(w^2 - d), E = ellinit([0, t^2 - 8, 0, 16, 0], K)); ellheight(E, [x1, y1], [x2, y2]); }")
pari("pers(d, t0, t1, k) = { my(out = List(), t, E); foreach([1, -1], e, t = (t0 + e * t1 * sqrt(d)) / k; E = ellinit([0, t^2 - 8, 0, 16, 0]); listput(out, E.omega[1])); Vec(out); }")


def search_big(t0, t1, k, d, B):
    rng = np.arange(-B, B + 1)
    b, e, f = (g.ravel() for g in np.meshgrid(rng, rng, rng, indexing="ij"))
    primes = [p for p in range(7, 400) if all(p % q for q in range(2, int(p ** 0.5) + 1)) and d % p and pow(d, (p - 1) // 2, p) == 1][:8]
    tabs = []
    for p in primes:
        w = next(x for x in range(1, p) if x * x % p == d % p)
        qr = np.zeros(p, dtype=bool)
        qr[(np.arange(p) ** 2) % p] = True
        tabs += [(p, ww, qr) for ww in (w, p - w)]
    out = set()
    for a in range(0, B + 1):                                    # n and -n give X and -X ... both signs of m are kept
        keep = ((e != 0) | (f != 0)) & ((a != 0) | (b != 0))
        for p, ww, qr in tabs:
            idx = np.nonzero(keep)[0]
            if len(idx) == 0:
                break
            n = (a + b[idx] * ww) % p
            m = (e[idx] + f[idx] * ww) % p
            T = (t0 + t1 * ww) % p
            nm = n * m % p
            A = ((T * nm - k * n * n - k * m * m) ** 2 - 4 * k * k * nm * nm) % p
            keep[idx[~qr[A]]] = False
        for i in np.nonzero(keep)[0]:
            n, m = (a, int(b[i])), (int(e[i]), int(f[i]))
            nm = mulK(n, m, d)
            base = mulK((t0, t1), nm, d)
            n2, m2 = mulK(n, n, d), mulK(m, m, d)
            L = (base[0] - k * n2[0] - k * m2[0], base[1] - k * n2[1] - k * m2[1])
            sq = mulK(L, L, d)
            nm2 = mulK(nm, nm, d)
            A = (sq[0] - 4 * k * k * nm2[0], sq[1] - 4 * k * k * nm2[1])
            if is_square(A[0], A[1], d):
                out.add(waves.value(n, m, d))
    return sorted(out, key=lambda v: max(abs(v[0].numerator), v[0].denominator, abs(v[1].numerator), v[1].denominator))


if __name__ == "__main__":
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    U = json.load(open(os.path.join(HERE, "units.json")))
    res = {"box": B}
    cases = [("dodecahedron vertices, c = 15", 18, -1, 1, 5, 2), ("dodecahedron vertices, c = 44", 47, -1, 1, 5, 2),
             ("Klein faces, c = -1", 6, -1, 1, 7, 1)]
    for name, t0, t1, k, d, zero in cases:
        t = (Fraction(t0, k), Fraction(t1, k))
        t_start = time.time()
        found = search_big(t0, t1, k, d, B)
        free = [x for x in found if waves.order(x, t, d) == 0]
        pts = [waves.weier(x, t, d) for x in free]
        row = dict(order_of_zero=zero, waves_found=len(found), that_never_return=len(free), seconds=round(time.time() - t_start, 1))
        if free:
            h = [float(pari(f"pair({d}, {p[0]}, {p[1]}, {p[2]}, {p[1]}, {p[2]})")) for p in pts]
            i0 = min(range(len(pts)), key=lambda i: h[i])
            row["least_wave"] = dict(X=f"{free[i0][0]} + ({free[i0][1]}) sqrt({d})", height=h[i0])
            best = None
            for j in range(len(pts)):
                g = float(pari(f"pair({d}, {pts[i0][0]}, {pts[i0][1]}, {pts[i0][2]}, {pts[j][1]}, {pts[j][2]})"))
                det = h[i0] * h[j] - g * g
                if det > 1e-6 and (best is None or det < best[0]):
                    best = (det, j)
            if best:
                det, j = best
                row["second_wave"] = dict(X=f"{free[j][0]} + ({free[j][1]}) sqrt({d})", Y=f"{pts[j][3][0]} + ({pts[j][3][1]}) sqrt({d})", height=h[j], regulator=det)
        if zero == 2:
            u = next(r for r in U["unit_waves"] if r["c"] == t0 - 3)
            per = pari(f"pers({d}, {t0}, {t1}, {k})")
            row["fraction_times_regulator"] = u["leading_value"] * d ** 0.5 / (float(per[0]) * float(per[1]))
            if "second_wave" in row:
                row["ratio"] = row["fraction_times_regulator"] / row["second_wave"]["regulator"]
        if zero == 1 and free:
            prod = U["klein_faces_c_-1"]["fraction_times_height"]
            row["fraction_times_height"] = prod
            row["ratio"] = prod / row["least_wave"]["height"]
        res[name] = row
        print(name, row)
        sys.stdout.flush()
    json.dump(res, open(os.path.join(HERE, "second.json"), "w"), indent=1)
