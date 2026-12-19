"""Third stage of lfun8.py: the factor at 2 as 1/Q(T) with Q of degree 0 to 3, by enumeration.
Run time: about 2 minutes.     Usage: python3 lfun8_two.py B N0

lfun8_solve.py leaves the coefficients a_(2^k) free and finds no solution up to 2^7. For the 6D piece that method
found the polynomial form (1 + 16T, power 2^7) and not the true form (1/(1 + 4T), power 2^5), so the true form of
the 8D piece may be within reach although its polynomial form is not. Here every Q with whole coefficients whose
numbers can have sizes up to 2^(7/2) is tried: Q = 1 + c1 T + c2 T^2 + c3 T^3, the last coefficient + or - a power
of 2. The functional equation is tested through theta sums: Theta(1/t) = eps t^8 Theta(t) at 20 values of t.
"""
import json
import sys
import time

import numpy as np

import lfun8
from lfun8 import pari, coefficients, load, VGA, W
from lfun8_solve import bad_factors

if __name__ == "__main__":
    B, N0 = int(sys.argv[1]), int(sys.argv[2])
    t0 = time.time()
    pari.allocatemem(6 * 10 ** 9)
    pari("default(realprecision, 38)")
    factors, bad = load(B)
    factors.update(bad_factors())
    an_odd = coefficients(B, factors)
    pari(f"an={[int(x) for x in an_odd[1:]]}")
    pari(f"L0=lfuncreate([an,0,{VGA},{W},{N0},1])")
    ts = [1.03 + 0.03 * j for j in range(20)]
    K = int(np.log2(B))
    mats = {}
    for e in range(0, 13):
        hs = [2 * k - e for k in range(K + 1)]
        if int(pari(f"lfunthetacost(L0,{2.0 ** (-e / 2) / ts[-1]!r})")) > B:
            break
        Fi = np.array([[float(pari(f"real(lfuntheta(L0,{2.0 ** (h / 2) / t!r}))")) for h in hs] for t in ts])
        Fd = np.array([[float(pari(f"real(lfuntheta(L0,{2.0 ** (h / 2) * t!r}))")) for h in hs] for t in ts])
        tw = np.array(ts)[:, None] ** W
        scale = (np.abs(Fi[:, :1]) + tw * np.abs(Fd[:, :1]))
        for eps in (1, -1):
            mats[(e, eps)] = (Fi - eps * tw * Fd) / scale
    print("theta tables for powers 2^0 .. 2^%d" % max(e for e, _ in mats), round(time.time() - t0), "s", flush=True)
    # candidates
    cands = [(0, 0, 0)]
    for j in range(0, 4):
        cands += [(s * 2 ** j, 0, 0) for s in (1, -1)]
    for j in range(0, 8):
        m = int(2 * 2 ** (j / 2))
        cands += [(c1, s * 2 ** j, 0) for s in (1, -1) for c1 in range(-m, m + 1)]
    for j in range(0, 11):
        for s in (1, -1):
            cands += [(c1, c2, s * 2 ** j) for c1 in range(-34, 35) for c2 in range(-384, 385)]
    C = np.array(cands, dtype=np.float64)
    S = np.zeros((len(C), K + 1))
    S[:, 0] = 1
    for n in range(1, K + 1):
        S[:, n] = -(C[:, 0] * S[:, n - 1] + (C[:, 1] * S[:, n - 2] if n >= 2 else 0) + (C[:, 2] * S[:, n - 3] if n >= 3 else 0))
    print(len(C), "candidates", round(time.time() - t0), "s", flush=True)
    rows = []
    for (e, eps), A in mats.items():
        res = np.zeros(len(C))
        for lo in range(0, len(C), 200000):
            res[lo:lo + 200000] = np.linalg.norm(S[lo:lo + 200000] @ A.T, axis=1)
        order = np.argsort(res)[:3]
        for i in order:
            rows.append((float(res[i]), e, eps, [int(v) for v in C[i]]))
    rows.sort()
    for r in rows[:12]:
        print(f"    residual {r[0]:.1e}  2^{r[1]}  sign {r[2]:+d}  Q = 1 + {r[3][0]} T + {r[3][1]} T^2 + {r[3][2]} T^3", flush=True)
    json.dump({"B": B, "N0": N0, "candidates": len(C), "best": rows[:12]}, open(f"{lfun8.HERE}/lfun8_two_{N0}.json", "w"), indent=1)
    print(round(time.time() - t0), "s")
