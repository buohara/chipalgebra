"""Task 1 and 5 of the route (identify): the L-functions of the strip against the LMFDB, and against each other.

Usage: python3 lookup.py        (needs strip.json and feq.json; writes lookup.json)
Run time: about 20 seconds; 38 queries by conductor to the LMFDB copy, each a fraction of a second.

a. Each M with an established conductor is searched in the LMFDB by degree 4, weight 3, its conductor and its
   factors at the first two good primes below 100 (route.identify.lfunctions).
b. Fingerprint: two M with the same L-function, or the same up to a sign character, would have t_p equal, or equal
   up to sign, at every common good prime. All pairs M < M' are compared at the good primes below 300.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ewcount  # noqa: E402,F401  (puts the repository root on the path)
from route import identify  # noqa: E402

if __name__ == "__main__":
    S = json.load(open(os.path.join(HERE, "strip.json")))["factors"]
    rows = json.load(open(os.path.join(HERE, "feq.json")))
    out = {"lmfdb": {}, "pairs": {}}
    found = asked = 0
    for r in rows:
        if not r.get("established"):
            continue
        M = r["M"]
        euler = {}
        for f in S[str(M)]:
            if f["p"] < 100 and len(euler) < 2:
                p = f["p"]
                euler[p] = [1, -f["e1"], f["e2"], -p ** 3 * f["e1"], p ** 6]
        hits = identify.lfunctions(4, 3, euler, conductor=r["conductor"])
        if hits is None:
            print("LMFDB not reached")
            break
        asked += 1
        found += bool(hits)
        out["lmfdb"][M] = [h["label"] for h in hits]
        if hits:
            print(f"   M = {M}: {hits}")
    total = identify._query("SELECT count(*) FROM lfunc_search WHERE degree = 4 AND motivic_weight = 3", [])
    print(f"a. found in the LMFDB: {found} of {asked} (the LMFDB holds {total[0][0] if total else '?'} L-functions of degree 4 and weight 3)")
    out["lmfdb_found"] = [found, asked]

    t = {int(M): {f["p"]: f["t"] for f in fs} for M, fs in S.items() if fs}
    same = twist = pairs = 0
    closest = (0, None)
    for M in sorted(t):
        for M2 in sorted(t):
            if M2 <= M:
                continue
            common = [p for p in t[M] if p in t[M2]]
            eq = sum(t[M][p] == t[M2][p] for p in common)
            ab = sum(abs(t[M][p]) == abs(t[M2][p]) for p in common)
            pairs += 1
            same += eq == len(common)
            twist += ab == len(common)
            if ab / len(common) > closest[0]:
                closest = (ab / len(common), (M, M2, ab, len(common)))
    print(f"b. pairs M < M' with equal t_p at every common good prime below 300: {same} of {pairs};"
          f" equal up to sign: {twist} of {pairs}; closest pair (M, M', agreeing, common): {closest[1]}")
    out["pairs"] = {"same": same, "same_up_to_sign": twist, "tried": pairs, "closest": closest[1]}
    json.dump(out, open(os.path.join(HERE, "lookup.json"), "w"), indent=1)
