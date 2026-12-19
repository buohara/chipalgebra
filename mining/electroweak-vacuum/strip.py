"""Task 1, the strip along M: the equation of the four numbers at every good prime below 300, M = 1 .. 40.

Run time: about 6 seconds. Writes strip.json.

For each odd prime p < 300 the counts over p and p^2 elements give t_p and t_(p^2) for every M at once
(ewcount.tables: one transform; one dot product per M). route.count.euler_factor turns the two sums into
x^4 - e1 x^3 + e2 x^2 - p^3 e1 x + p^6 = 0 and checks whole coefficients and root sizes p^(3/2). A prime is good for
M when it does not divide 2 M (M^2 - 16)(M^2 - 64). The equation is then factored over the rationals (PARI).
An M whose equation factors at every good prime has a piece that splits.
"""
import json
import os
import sys

import cypari

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ewcount as ew  # noqa: E402
from ewcount import count  # noqa: E402

pari = cypari.pari
MS = list(range(0, 41))
PMAX = 300

if __name__ == "__main__":
    data = {M: [] for M in MS}
    accepted = tries = 0
    third = [0, 0]
    for p in ew.primes(3, PMAX):
        K = 3 if p <= 43 else 2                          # a third count, not used for the fit, where it is cheap
        sums = ew.power_sums(p, MS, K)
        for M in MS:
            if (2 * ew.special(M)) % p == 0:
                continue
            cands = [c for c in count.euler_factor(sums[M][:2], 4, 3, p) if c["sizes"] and c["whole"] and c["checks"]]
            tries += 1
            if len(cands) != 1:
                print(f"   M = {M}, p = {p}: {len(cands)} candidates", flush=True)
                continue
            accepted += 1
            e1, e2 = cands[0]["e"][0], cands[0]["e"][1]
            if K == 3:                                    # rule 3: reproduce a count that was not used
                e = [1, e1, e2, p ** 3 * e1, p ** 6]
                P = [None, sums[M][0], sums[M][1]]
                P.append(e[1] * P[2] - e[2] * P[1] + 3 * e[3])          # Newton: p3 = e1 p2 - e2 p1 + 3 e3
                third[1] += 1
                third[0] += P[3] == sums[M][2]
            poly = f"x^4-({e1})*x^3+({e2})*x^2-({p ** 3 * e1})*x+{p ** 6}"
            fac = pari(f"factor({poly})")
            degs = sorted(int(pari.poldegree(fac[0][i])) for i in range(len(fac[0])) for _ in range(int(fac[1][i])))
            pieces = []
            if degs == [2, 2]:
                for i in range(len(fac[0])):
                    for _ in range(int(fac[1][i])):
                        pieces.append(-int(pari.polcoef(fac[0][i], 1)))   # x^2 - a x + p^3: a
            data[M].append({"p": p, "t": sums[M][0], "e1": e1, "e2": e2, "degrees": degs, "pair": sorted(pieces)})
    print(f"good (M, p) pairs with one accepted equation (whole coefficients, sizes p^(3/2)): {accepted} of {tries}")
    print(f"count over p^3 elements predicted by the equation (p <= 43): {third[0]} of {third[1]}")
    print()
    print("  M  good primes  equation factors at  first primes: degrees")
    split = []
    for M in MS:
        rows = data[M]
        nfac = sum(1 for r in rows if r["degrees"] != [4])
        if rows and nfac == len(rows):
            split.append(M)
        print(f"  {M:2d}  {len(rows):3d}          {nfac:3d}                 " + " ".join(f"{r['p']}:{''.join(map(str, r['degrees']))}" for r in rows[:8]))
    print()
    print("M whose equation factors at every good prime below 300:", split)
    json.dump({"pmax": PMAX, "split": split, "accepted": [accepted, tries], "third_count": third,
               "factors": {str(M): data[M] for M in MS}}, open(os.path.join(HERE, "strip.json"), "w"))
