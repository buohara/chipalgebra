"""Labels in the LMFDB for the curves over cubic fields of cubic.py, matched by conductor norm and j.

Run time: 20 s.   python3 cubic_lookup.py   (after cubic.py)
"""
import json, os, sys
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import cubic                         # noqa: E402
from cubic import pari, identify     # noqa: E402

pari("conj3(g, c) = { my(v = mk3(g, c), K = v[1], j = v[2].j, G = nfgaloisconj(K)); vector(#G, i, my(z = lift(subst(lift(j), variable(K.pol), Mod(G[i], K.pol)))); vector(3, k, polcoef(z, k - 1))); }")
res = json.load(open(os.path.join(HERE, "cubic.json")))
for name, r in res.items():
    g = r["cubic"]
    gs = f"x^3 + ({g[1]})*x^2 + ({g[2]})*x + ({g[3]})"
    label = f"3.3.{r['field_disc']}.1"
    for row in r["strip"]:
        if row["conductor_norm"] >= 5000:
            continue
        mine = {tuple(Fraction(str(v)) for v in js) for js in pari(f"conj3({gs}, {row['c']})")}
        rows = identify._query("SELECT class_label, jinv, rank FROM ec_nfcurves WHERE field_label = %s AND conductor_norm = %s",
                               (label, row["conductor_norm"]))
        if rows is None:
            row["lmfdb"] = "not looked up"
        else:
            hit = sorted({lab for lab, jinv, rank in rows if tuple(Fraction(x) for x in jinv.split(",")) in mine})
            row["lmfdb"] = hit or f"not in the LMFDB ({len(rows)} curves of this norm there)"
            row["rank"] = sorted({rank for lab, jinv, rank in rows if lab in hit})
        print(name, "| c =", row["c"], "| norm", row["conductor_norm"], "| sign", row["sign"], "|", row["lmfdb"], row.get("rank"))
json.dump(res, open(os.path.join(HERE, "cubic.json"), "w"), indent=1)
