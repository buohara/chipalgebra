"""The prediction test: conductor, sign aside, and every bad factor of M not used to find the rule.

Usage: python3 predict.py        (needs local.json; writes predict.json; caches its counts in cache/)
Run time: about 4 minutes the first time (counts for primes below 180000), 1 minute afterwards.

The rule read from M = 1 .. 40 (feq.py):
    p >= 5 dividing M, M^2 - 16 or M^2 - 64:  p^1, with the factor of the special value met modulo p
    p = 3:   3^1 and (1 - 3T)(1 + 4T + 27T^2) if 3 divides M;  3^2 and 1 - 9T^2 otherwise
    p = 2:   M odd: good.  M = 2 mod 4: 2^5, factor 1.  M = 4 mod 8: 2^6, factor 1.
             M = 8 mod 16: 2^2, factor 1 - 4T^2.  M = 0 mod 16: 2^4, factor 1 - 2T.
It is applied to M = 41, 42, 44, 45, 46, 48, 52, 56, 60, 72, 80: the whole numbers from 41 to 48 whose
predicted conductor is in reach of 180000 coefficients (43 and 47 are not), and five more that fill the classes at 2.
For each M the functional equation is tested once per sign with the predicted conductor and factors: no search.
A pass is 40 bits or more (of 64). M = 64 (known before, mass_family.py) is run as a check of the script.
"""
import json
import os
import sys

import cypari
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ewcount as ew  # noqa: E402
import feq  # noqa: E402
import tp_table  # noqa: E402

pari = cypari.pari
NEW = [41, 42, 44, 45, 46, 48, 52, 56, 60, 72, 80]
CHECK = [64]
B = 180000


def two_rule(M):
    """(factor at 2, power of 2 in the conductor) by the rule of M = 1 .. 40"""
    if M % 2:
        return feq.LOCAL["two"]["odd"], 0
    if M % 4 == 2:
        return [1], 5
    if M % 8 == 4:
        return [1], 6
    if M % 16 == 8:
        return [1, 0, -4], 2
    return [1, -2], 4


def counts(Ms):
    path = os.path.join(tp_table.CACHE, "predict_tp.npz")
    if os.path.exists(path):
        d = np.load(path)
        if list(d["Ms"]) == list(Ms):
            return d["primes"], d["table"], {int(p): {int(M): int(v) for M, v in zip(Ms, row)} for p, row in zip(d["p2"], d["t2"])}
    ps = ew.primes(3, B)
    table = np.zeros((len(ps), max(Ms) + 1), dtype=np.int64)
    for i, p in enumerate(ps):
        r = ew.t_prime(p, Ms)
        for M in Ms:
            table[i, M] = r[M]
    p2 = ew.primes(3, int(B ** 0.5) + 2)
    t2 = np.zeros((len(p2), len(Ms)), dtype=np.int64)
    for i, p in enumerate(p2):
        F, G2 = ew.tables(p, 2)
        t2[i] = [ew.t_from_tables(F, G2, M)[0] for M in Ms]
    np.savez(path, Ms=np.array(Ms), primes=np.array(ps, dtype=np.int64), table=table, p2=np.array(p2), t2=t2)
    return counts(Ms)


if __name__ == "__main__":
    pari.allocatemem(2 * 10 ** 9)
    pari.default("realprecision", 19)
    Ms = NEW + CHECK
    ps, table, t2 = counts(Ms)
    out, passes = [], 0
    print("  M   class at 2   bad primes                 predicted conductor                               sign  bits   L or L' at 2")
    for M in Ms:
        C = feq.Coefficients(M, int(ps[-1]), ps, table, t2)
        two, e = two_rule(M)
        N = C.cond_odd * 2 ** e
        an = C.full(two)
        res = {eps: feq.check(an, N, eps) for eps in (1, -1)}
        eps = max(res, key=lambda s: -1 if res[s] is None else res[s])
        bits = res[eps]
        ok = bits is not None and bits >= feq.PASS
        row = {"M": M, "bad_primes": ew.bad_primes(M), "conductor": N, "factor_at_2": two, "exp2": e, "sign": eps,
               "bits": bits, "other_sign_bits": res[-eps], "pass": ok, "new": M in NEW}
        if ok:
            feq.check(an, N, eps)
            vals = [float(pari("lfun(L,2)"))] + [float(pari(f"lfun(L,2,{d})")) for d in (1, 2)]
            row["rank"] = next(d for d in range(3) if abs(vals[d]) > 1e-8)
            row["central"] = vals
            row["L1"] = float(pari("lfun(L,1)"))
        if M in NEW:
            passes += ok
        out.append(row)
        cls = "odd" if M % 2 else "2 mod 4" if M % 4 == 2 else "4 mod 8" if M % 8 == 4 else "8 mod 16" if M % 16 == 8 else "0 mod 16"
        fact = str(pari(f"factor({N})")).replace("Mat", "")
        lead = row["central"][row["rank"]] if ok else float("nan")
        print(f"  {M:2d}  {cls:9s}    {str(row['bad_primes']):26s} {N:10d} = {fact:38s} {eps:+d}   {bits}    {lead:.10f}"
              f"{'' if M in NEW else '   (known before)'}", flush=True)
    print(f"\npredictions that pass: {passes} of {len(NEW)}")
    print(f"L(1) = 0 (below 10^-15; the factor at infinity has a pole there): {sum(abs(r.get('L1', 1)) < 1e-15 for r in out)} of {len(out)}")
    json.dump({"rows": out, "passes": [passes, len(NEW)]}, open(os.path.join(HERE, "predict.json"), "w"), indent=1)
