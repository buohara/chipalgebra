"""The massless points M = 2, 6, 10: the whole L-function of the four-number piece (size p^2 each).

At a massless point the five numbers become four (cga-5d: product (D / p) p^8, D = 3, 6, 30). The vanishing cell
has type (2,2), so the Gamma factor expected is Gamma_C(s) Gamma_C(s-1) with s <-> 5 - s; Gamma_R(s-1) Gamma_R(s-2)
times Gamma_C(s) and the two factors of the five-number piece cut to four are tried as controls.
Odd bad primes: M = 6 and 2 meet one other special value at 3 only; M = 10 meets one at 3 and one at 5.
The prime 2 is open and is found from the functional equation (even.solve).

Usage: python3 special.py P     Run time: about 1 minute per M. Writes special.json.
"""
import json
import sys
import time

import even
import lfun5
import lib5

pari = lfun5.pari
GC = "[-1,0,0,1]"                                            # Gamma_C(s) Gamma_C(s-1)
OTHER = {"R(s-1)R(s-2)C(s)": "[-2,-1,0,1]", "R(s)R(s-1)C(s-1)": "[-1,-1,0,0]", "R(s-2)^2 C(s)": "[-2,-2,0,1]"}

if __name__ == "__main__":
    P = int(sys.argv[1])
    tab = lfun5.load(P)
    out = []
    for M in (6, 2, 10):
        t0 = time.time()
        L = lfun5.Special(M, P - 1, tab)
        print("M =", M, "conductor away from 2:", L.N, "factors at 3, 5, 7:", L.fac[3], L.fac[5], L.fac[7], flush=True)
        L, rows = even.solve(M, tab, P - 1, vga=GC, L=L)
        res, e, eps, two = rows[0]
        others = [r[0] for r in rows if (r[1], r[2]) != (e, eps)]
        clear = res < 1e-9 and res < 1e-3 * min(others)
        row = {"M": M, "D": lfun5.D4[M], "solve": [list(r) for r in rows[:4]], "clear": clear}
        if clear:
            N = L.N * 2 ** e
            an = L.an(two=two)
            bits = lfun5.check(an, N, eps, GC)
            ctl = {name: max(lfun5.check(an, N, s, v) or -999 for s in (1, -1)) for name, v in OTHER.items()}
            ctl["/2"] = max(lfun5.check(an, N // 2, s, GC) or -999 for s in (1, -1))
            ctl["/3"] = max(lfun5.check(an, N // 3, s, GC) or -999 for s in (1, -1))
            ctl["x7"] = max(lfun5.check(an, N * 7, s, GC) or -999 for s in (1, -1))
            ctl["other_sign"] = lfun5.check(an, N, -eps, GC)
            lfun5.check(an, N, eps, GC)
            vals = [float(pari(f"lfun(L,5/2,{d})")) if d else float(pari("lfun(L,5/2)")) for d in range(4)]
            row.update({"N": N, "N_factored": str(pari(f"factor({N})")).replace("Mat", ""), "factor_2": two, "exp_2": e,
                        "factor_3": L.fac[3], "factor_5": L.fac[5], "sign": eps, "bits": bits, "controls": ctl,
                        "centre": vals, "order": next((d for d in range(4) if abs(vals[d]) > 1e-9), None),
                        "L3": float(pari("lfun(L,3)")), "L2": float(pari("lfun(L,2)")), "L4": float(pari("lfun(L,4)")),
                        "euler": {str(p): L.fac[p] for p in (7, 11, 13, 17, 19, 23)}})
        row["seconds"] = round(time.time() - t0, 1)
        print(json.dumps(row), flush=True)
        out.append(row)
    json.dump(out, open("special.json", "w"), indent=1)
