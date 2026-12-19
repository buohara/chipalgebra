"""Task 3, the group: moments of the numbers at the good primes below 300000, for every M. Writes group.json.

Run time: about 5 seconds (needs cache/ from tp_table.py and the second sums cached by feq.py).

x_p = t_p / p^(3/2) is the sum of the four numbers at p after scaling to size 1. If the four numbers are spread as
the eigenvalues of a random matrix of the full group for four numbers in mirrored pairs (USp(4), the symplectic
4 x 4 unitary matrices), the averages of x^2, x^4, x^6 are 1, 3, 14. If the piece were two independent pairs
(SU(2) x SU(2)) they would be 2, 10, 70; one pair twice 4, 32, 320.
The second coefficient b_p = e_p / p^3 is known only for p < 550; its averages for USp(4) are 1 and 2 (b, b^2).
The standard errors quoted are those of a sample of this size from USp(4).
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ewcount as ew  # noqa: E402
import tp_table  # noqa: E402

if __name__ == "__main__":
    ps, table = tp_table.load()
    t2path = [n for n in os.listdir(tp_table.CACHE) if n.startswith("t2_")]
    t2 = json.load(open(os.path.join(tp_table.CACHE, sorted(t2path)[-1]))) if t2path else {}
    usp = {2: 1, 4: 3, 6: 14, 8: 84, 12: 4719, 16: 0}
    out = {}
    print(f"primes 3 <= p < {int(ps[-1]) + 1}: {len(ps)}")
    print("   M   primes   <x^2>    <x^4>    <x^6>    | b: primes  <b>    <b^2>   | within 3 standard errors of USp(4)")
    n = len(ps)
    se = {2: (2 / n) ** 0.5, 4: ((84 - 9) / n) ** 0.5, 6: ((4719 - 196) / n) ** 0.5}
    npass = 0
    for M in range(1, 41):
        if M in (4, 8):
            continue
        good = np.array([(2 * ew.special(M)) % int(p) != 0 for p in ps])
        x = table[good, M] / ps[good].astype(np.float64) ** 1.5
        m = {k: float(np.mean(x ** k)) for k in (2, 4, 6)}
        b = []
        for p, row in t2.items():
            p = int(p)
            if (2 * ew.special(M)) % p:
                i = int(np.searchsorted(ps, p))
                t1 = int(table[i, M])
                b.append((t1 * t1 - row[str(M)]) / 2 / p ** 3)
        b = np.array(b)
        ok = all(abs(m[k] - usp[k]) < 3 * se[k] for k in (2, 4, 6))
        npass += ok
        out[M] = {"primes": int(good.sum()), "x2": m[2], "x4": m[4], "x6": m[6], "b_primes": len(b),
                  "b1": float(b.mean()) if len(b) else None, "b2": float((b ** 2).mean()) if len(b) else None, "usp4": bool(ok)}
        print(f"  {M:2d}   {int(good.sum()):5d}   {m[2]:.3f}    {m[4]:.3f}    {m[6]:6.2f}   |   {len(b):3d}     "
              f"{(b.mean() if len(b) else float('nan')):.3f}  {((b ** 2).mean() if len(b) else float('nan')):.3f}   | {ok}")
    print(f"USp(4) values: 1, 3, 14 (b: 1, 2); standard errors {se[2]:.3f}, {se[4]:.3f}, {se[6]:.2f}")
    print(f"M with all three moments within 3 standard errors of USp(4): {npass} of {len(out)}")
    # the special values: t_p = eps p + a_p, one pair
    for M in (4, 8):
        chi = np.where(ps % 4 == 1, 1, -1) if M == 4 else 1
        sel = ps > 3
        y = (table[sel, M] - (chi[sel] if M == 4 else 1) * ps[sel]) / ps[sel].astype(np.float64) ** 1.5
        print(f"M = {M}: t_p - eps p over p^(3/2): <y^2> = {np.mean(y ** 2):.3f}, <y^4> = {np.mean(y ** 4):.3f}, <y^6> = {np.mean(y ** 6):.2f}"
              f"   (one pair, SU(2): 1, 2, 5)")
        out[M] = {"y2": float(np.mean(y ** 2)), "y4": float(np.mean(y ** 4)), "y6": float(np.mean(y ** 6))}
    json.dump({"moments": out, "usp4": [1, 3, 14], "standard_errors": [se[2], se[4], se[6]], "passes": [npass, 38]},
              open(os.path.join(HERE, "group.json"), "w"), indent=1)
