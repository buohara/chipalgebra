"""Are the whole 5D L-functions in the LMFDB? One query per M by conductor, degree 5 and the factor at one good
prime, and one count of all L-functions of degree 5 and weight 4 there. Writes lmfdb.json. Run time: 1 minute."""
import json

import lfun5
import lib5
from route import identify

tab = lfun5.load(60000)
out = {"count_degree5_weight4": None, "searches": []}
rows = identify._query("SELECT count(*) FROM lfunc_search WHERE degree = %s AND motivic_weight = %s", [5, 4])
out["count_degree5_weight4"] = None if rows is None else int(rows[0][0])
print("L-functions of degree 5 and weight 4 in the LMFDB:", out["count_degree5_weight4"])
for M in (1, 3, 7, 14, 0):
    r = json.load(open(f"centre/{M}.json"))
    L = lfun5.Lfun(M, 400, {k: v for k, v in tab.items() if k == "cols" or k < 400})
    p = next(q for q in (13, 17, 19, 23, 29) if not lib5.met(M, q))
    found = identify.lfunctions(5, 4, {p: L.fac[p]}, conductor=r["N"])
    out["searches"].append({"M": M, "conductor": r["N"], "prime": p, "factor": L.fac[p], "found": found})
    print("M =", M, "conductor", r["N"], "factor at", p, L.fac[p], "->", found)
json.dump(out, open("lmfdb.json", "w"), indent=1)
