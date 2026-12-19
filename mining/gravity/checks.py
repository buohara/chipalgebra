"""Further checks on the curved rows: where the plain count differs, even powers, shared L-functions, values.

Run time: 20 s.   python3 checks.py  (after meshes.py, curved.py, pieces.py)
"""
import json, os, sys
from fractions import Fraction
import numpy as np
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import meshes, curved               # noqa: E402

res = {}
# 1. the plain count differs from the pieces exactly at the primes where two eigenvalues agree modulo p
x = sp.Symbol("x")
ker = json.load(open(os.path.join(HERE, "curved.json")))["kernel_check"]
tested = (3, 5, 7, 11, 13, 17, 19, 23)
agree = 0
for N in (4, 5, 7):
    m = meshes.mesh(N)
    for kind, L in zip(("vertices", "edges", "faces"), meshes.laplacians(m)):
        sqfree = sp.prod([sp.Poly(f, x).as_expr() for f, _ in sp.factor_list(sp.Matrix(L.tolist()).charpoly(x).as_expr())[1]])
        disc = int(sp.discriminant(sqfree, x))
        pred = [p for p in tested if disc % p == 0]
        found = ker[f"N={N} {kind}"]["primes_that_differ"]
        agree += pred == found
        res[f"N={N} {kind}"] = dict(primes_where_eigenvalues_meet=pred, primes_where_plain_count_differs=found,
                                    all_primes_of_the_discriminant=sorted(int(p) for p in sp.factorint(abs(disc))),
                                    equal=ker[f"N={N} {kind}"]["equal"], differ=ker[f"N={N} {kind}"]["differ"])
        print(f"N={N} {kind}: eigenvalues meet at {pred}; plain count differs at {found}; discriminant primes {res[f'N={N} {kind}']['all_primes_of_the_discriminant']}")
res["collision_rule"] = f"{agree} of 9"
# 2. even powers, shared L-functions, values
P = json.load(open(os.path.join(HERE, "pieces.json")))
even = even_bad = 0
vals, signs = {}, {}
for name, r in P.items():
    if "strip" not in r:
        continue
    for row in r["strip"]:
        badset = {(b[0], b[1]) for b in row["bad"]}
        for p, f, e in row["predicted"]:
            if p > 2 and e % 2 == 0:
                even += 1
                even_bad += (p, f) in badset
        if "value_over_periods" in row:
            v = row["value_over_periods"]
            vals.setdefault(name, []).append((row["c"], v["fraction"], v["error"]))
    signs[name] = {row["c"]: (row["sign"], row.get("order_of_zero")) for row in r["strip"]}
res["even_powers"] = f"an odd prime that meets a special value to an even power is bad in {even_bad} of {even}"
allv = [v for vs in vals.values() for v in vs]
res["values"] = dict(cases=len(allv), max_error=max(v[2] for v in allv), fractions=sorted({v[1] for v in allv}, key=Fraction),
                     by_family={k: [(c, f) for c, f, _ in v] for k, v in vals.items()})
zero = [(s, o) for d in signs.values() for s, o in d.values() if o is not None]
res["sign_and_zero"] = dict(sign_plus_no_zero=sum(1 for s, o in zero if s == 1 and o == 0), sign_plus=sum(1 for s, o in zero if s == 1),
                            sign_minus_order_1=sum(1 for s, o in zero if s == -1 and o == 1), sign_minus=sum(1 for s, o in zero if s == -1))
# shared: dodecahedron faces at c = vertices at c + 2; Klein 8,8 at c = Klein 6,6 at c - 1
def same(a, b, shift):
    A = {row["c"]: row for row in P[a]["strip"]}
    B = {row["c"]: row for row in P[b]["strip"]}
    cs = [c for c in A if c + shift in B]
    return sum(A[c]["j"] == B[c + shift]["j"] for c in cs), len(cs)
res["shared"] = {"dodecahedron faces at c = vertices at c + 2": "%d of %d" % same("dodecahedron faces, shells T1 and T2", "dodecahedron vertices, shells T1 and T2", 2),
                 "Klein shells 6 and 6 at c = shells 8 and 8 at c + 1": "%d of %d" % same("Klein vertices, shells 6 and 6", "Klein vertices, shells 8 and 8", 1)}
print(json.dumps({k: res[k] for k in ("collision_rule", "even_powers", "values", "sign_and_zero", "shared")}, indent=1)[:3000])
json.dump(res, open(os.path.join(HERE, "checks.json"), "w"), indent=1)
