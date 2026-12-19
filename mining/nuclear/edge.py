"""The free field in 4, 6 and 8 dimensions at its band edge M = 2n, where a pair starts to bind, and the spread of
the traces over the primes.  Run time: about 3 minutes.

At the band edge of the 4D field the four numbers drop to the pair of 6.4.a.a and the number p
(mining/electroweak-vacuum). Part 1 repeats that as a check of this script, then does the same in 6D (E = 12) and in
8D (E = 16, the threshold of the free pair on the 4D mesh): one number eps p^(n/2 - 1) is taken out, the rest is
fitted as n - 2 mirrored numbers from the first (n - 2) / 2 counts, and the further counts test the fit.
Part 2: the averages of x^2 and x^4, x = trace / p^((n-1)/2), over the good primes below 3000 at fixed E.
"""
import json
import sys
import time

import numpy as np
import sympy as sp

sys.path.insert(0, __file__.rsplit("/mining/", 1)[0])
from route import count                                          # noqa: E402
from pair_free import t_at                                       # noqa: E402

x = sp.Symbol("x")


def edge_numbers(p, n, kmax):
    E = 2 * n
    sums = []
    for k in range(1, kmax + 1):
        sums.append(t_at(count.Field(p, k), E)[f"t{n}"])
    out = []
    for eps in (1, -1):
        rest = [s - (eps * p ** (n // 2 - 1)) ** (k + 1) for k, s in enumerate(sums)]
        for c in count.numbers_at_prime(rest, degree=n - 2, weight=n - 1, p=p):
            if c["whole"] and c["sizes"] and c["checks"]:
                poly = sp.Poly(x ** (n - 2) + sum((-1) ** (i + 1) * int(e) * x ** (n - 3 - i) for i, e in enumerate(c["e"])), x)
                out.append({"eps": eps, "sign": c["sign"], "tested": c["tested"], "e": [int(v) for v in c["e"]],
                            "factors": [str(f.as_expr()) for f, _ in sp.factor_list(poly)[1]]})
    return sums, out


if __name__ == "__main__":
    t0 = time.time()
    res = {"edge": {}, "moments": {}}
    for n, primes, kmax in ((4, (11, 13, 17, 19), 4), (6, (11, 13, 17, 19), 5), (8, (11, 13, 17), 5)):
        for p in primes:
            sums, out = edge_numbers(p, n, kmax)
            res["edge"][f"{n},{p}"] = {"sums": [str(s) for s in sums], "fits": out}
            print(f"{n}D band edge, p = {p}:", [(o["eps"], o["sign"], o["tested"], o["factors"]) for o in out],
                  round(time.time() - t0), "s", flush=True)
        json.dump(res, open(__file__.replace(".py", ".json"), "w"), indent=1)
    primes = [int(p) for p in sp.primerange(11, 3000)]
    for E in (2, 20, 16, 18):
        tr = {4: [], 6: [], 8: []}
        used = 0
        for p in primes:
            special = any((E - 4 * j) % p == 0 for j in range(-4, 5))
            if special and E != 16:
                continue
            t = t_at(count.Field(p, 1), E)
            used += 1
            for n in tr:
                v = t[f"t{n}"]
                if E == 2 * n:
                    v -= p ** (n // 2 - 1)
                tr[n].append(float(v) / p ** ((n - 1) / 2))
        row = {n: [float(np.mean(np.array(v) ** 2)), float(np.mean(np.array(v) ** 4)), float(np.mean(v))] for n, v in tr.items()}
        res["moments"][str(E)] = {"primes": used, "x2_x4_x": row}
        print(f"E = {E}: {used} primes; mean x^2, x^4, x for n = 4, 6, 8:", {n: [round(a, 3) for a in r] for n, r in row.items()},
              round(time.time() - t0), "s", flush=True)
        json.dump(res, open(__file__.replace(".py", ".json"), "w"), indent=1)
