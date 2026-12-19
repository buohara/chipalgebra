"""The pieces of the spin-2 field on (cube or dodecahedron) x (square net).

Cube: the shells are whole, mu = 2 (E, x2), 4 (T2, x3), 8 (A2, x1), and the pieces are cards of the square net.
Dodecahedron: the shells are mu = (7 - sqrt5)/2 (H, x5), (15 - sqrt5)/2 (T2, x3), 5 + sqrt5 (G, x4). The conjugate
shells are not in the spin-2 field (they are in the field of spin 4), so the equation of the spin-2 field alone
has coefficients in Q(sqrt 5). The pair is counted here, and the curve over Q(sqrt 5) is the same for both.

Run time: 1 minute.   python3 spin_pieces.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import pieces, curved                # noqa: E402
from pieces import pari, identify    # noqa: E402

FAM = {"dodecahedron spin 2, shell H (x5), mu = (7 - sqrt5)/2": dict(pol="a^2-a-1", mu="4-a", quad=[1, -7, 11], field="2.2.5.1"),
       "dodecahedron spin 2, shell T2 (x3), mu = (15 - sqrt5)/2": dict(pol="a^2-a-1", mu="8-a", quad=[1, -15, 55], field="2.2.5.1"),
       "dodecahedron spin 2, shell G (x4), mu = 5 + sqrt5": dict(pol="a^2-a-1", mu="4+2*a", quad=[1, -10, 20], field="2.2.5.1")}
res = {}
for name, f in FAM.items():
    ok = tried = 0
    for p in (7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        for c in (4, 5):
            inf = pieces.info(f, c)
            if any(b[0] == p for b in inf["bad"]) or p == 5:
                continue
            tried += 1
            ok += [int(x) for x in pari(f"sums({f['pol']}, {f['mu']}, {c}, {p})")] == curved.piece_sums(f["quad"], c, p)
    rows, rule = [], 0
    for c in range(-10, 9):
        inf = pieces.info(f, c)
        rule += inf["rule_holds"]
        if inf["conductor_norm"] < 5000:
            inf["lmfdb"] = pieces.lmfdb(f, inf)
        if inf["conductor_norm"] < 10 ** 6:
            r, lead = pari(f"centre({f['pol']}, {f['mu']}, {c})")
            inf["order_of_zero"] = int(r)
        rows.append(inf)
    res[name] = dict(family=f, pari_equals_counts=f"{ok} of {tried}", rule_for_odd_bad_primes=f"{rule} of {len(rows)}", strip=rows)
    print(f"{name}: PARI = counts {ok} of {tried}; bad primes rule {rule} of {len(rows)}; 3 bad at {sum(any(b[0] == 3 for b in r['bad']) for r in rows)} of {len(rows)}")
    for r in rows:
        lab = r.get("lmfdb")
        lab = sorted(lab)[0] if isinstance(lab, dict) else (lab or "")
        print(f"   c = {r['c']:3d}  norm {r['conductor_norm']:>8d}  sign {r['sign']:+d}  zero {r.get('order_of_zero', '')}  {lab}")
# the cube: whole shells
cube = {}
for c in range(4, 11):
    out = {}
    for mu, lab in ((2, "E (x2)"), (4, "T2 (x3)"), (8, "A2 (x1)")):
        ai, N, sign = pari(f"rat({c + mu})")
        out[lab] = identify.curve([int(v) for v in ai], int(N)).get("L-function")
    cube[c] = out
    print(f"cube spin 2, c = {c}: {out}")
res["cube spin 2"] = cube
json.dump(res, open(os.path.join(HERE, "spin_pieces.json"), "w"), indent=1)
