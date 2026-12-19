"""Task 2 and 4: the whole L-function for each M, its conductor and sign from the functional equation, and the rank.

Usage: python3 feq.py M [M ...]        (needs cache/ from tp_table.py; writes feq/M.json for each M)
       python3 feq.py --table           prints the table of every M done so far and writes feq.json
Run time: 4 to 35 seconds per M (conductors from 315 to 8.6 x 10^7), the search at 2 for an even M included; the
first run also counts over p^2 elements for p < 590 (25 seconds). All 38 M: about 7 minutes, in three or four runs.

The factors:
    good p (p not dividing 2 M (M^2-16)(M^2-64)):  1 - t_p T + e_p T^2 - p^3 t_p T^3 + p^6 T^4 from counts over p and
                 p^2 elements (p^2 <= B), or 1 - t_p T + ... from the count over p elements (only t_p enters below B)
    bad p >= 5:  the factor of the special value that M meets modulo p (local.json, from counts)
    p = 3:       1 + T + 15 T^2 - 81 T^3 if 3 divides M, else 1 - 9 T^2 (local.json, from counts)
    p = 2:       M odd: 1 + T - 2 T^2 + 8 T^3 + 64 T^4 (good prime, from counts). M even: searched.
The conductor that the conjecture predicts for odd M is the product of the bad primes, with 3^2 when 3 does not
divide M (two special values meet there). The functional equation s <-> 4 - s with the factor
Gamma_R(s-1) Gamma_R(s)^2 Gamma_R(s+1) is tested with PARI (lfuncheckfeq) at 19 digits; the result is the number of
bits to which it holds (64 at most). Controls: the same test with one bad prime removed from the conductor,
and with one good prime added, must fail.
For even M the count over 2^k elements leaves nothing for the factor at 2, so the factor and the power of 2 are
searched: each candidate factor with each power 2^0 .. 2^12 and each sign.
Rank: the order of vanishing at the centre s = 2, from the sign and the first derivatives.
"""
import json
import os
import sys
import time

import cypari
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ewcount as ew  # noqa: E402
import tp_table  # noqa: E402

pari = cypari.pari
OUT = os.path.join(HERE, "feq")
LOCAL = json.load(open(os.path.join(HERE, "local.json")))
PASS = 40                    # bits: a functional equation that holds to this many bits counts as established
TWO = [[1], [1, -2], [1, 2], [1, -1], [1, 1], [1, 0, -4], [1, 0, 4], [1, -4], [1, 4], [1, 0, 8], [1, 0, -8],
       [1, 2, 8], [1, -2, 8], [1, 4, 8], [1, -4, 8], [1, 0, 2], [1, 0, -2], [1, 0, -1], [1, 0, 1],
       [1, -2, 0, 16, -64], [1, 2, 0, -16, -64]]      # candidates for the factor at 2 when M is even


def e2_table(pmax):
    """{p: {M: t_(p^2)(M)}} for odd p < pmax, every M = 0 .. 40; cached"""
    path = os.path.join(tp_table.CACHE, f"t2_{pmax}.json")
    if os.path.exists(path):
        return {int(p): {int(M): v for M, v in row.items()} for p, row in json.load(open(path)).items()}
    out = {}
    for p in ew.primes(3, pmax):
        F, G2 = ew.tables(p, 2)
        out[p] = {M: ew.t_from_tables(F, G2, M)[0] for M in tp_table.MS}
    json.dump(out, open(path, "w"))
    return out


def bad_factor(M, p):
    """the factor at an odd bad prime p of M, and the exponent of p in the predicted conductor"""
    if p == 3:
        return (LOCAL["three"]["0"], 1) if M % 3 == 0 else (LOCAL["three"]["1"], 2)
    for M0 in (0, 4, 8):
        if (M - M0) % p == 0 or (M + M0) % p == 0:
            return LOCAL["special"][str(p)][str(M0)], 1
    raise ValueError("not a bad prime")


class Coefficients:
    """a_1 .. a_B of the L-function at M, with the factor at 2 left open"""

    def __init__(self, M, B, ps, table, t2):
        self.M, self.B = M, B
        bad = [p for p in ew.bad_primes(M) if p != 2]
        self.bad, self.cond_odd, fac = bad, 1, {}
        for p in bad:
            fac[p], e = bad_factor(M, p)
            self.cond_odd *= p ** e
        an = np.zeros(B + 1, dtype=np.int64)
        an[1] = 1
        for p, row in zip(ps, table):
            p = int(p)
            if p > B:
                break
            if p in fac:
                c = fac[p]
            elif p * p <= B:
                t1 = int(row[M])
                c = [1, -t1, (t1 * t1 - t2[p][M]) // 2, -p ** 3 * t1, p ** 6]
            else:
                c = [1, -int(row[M])]
            an = self._put(an, p, c)
        self.odd = an

    def _put(self, an, p, c):
        B = self.B
        s, pk = [1], p
        while pk <= B:
            s.append(-sum(c[j] * s[len(s) - j] for j in range(1, min(len(s), len(c) - 1) + 1)))
            pk *= p
        new = an.copy()
        for k in range(1, len(s)):
            idx = np.arange(1, B // p ** k + 1)
            new[idx * p ** k] += an[idx] * s[k]
        return new

    def full(self, two):
        return self._put(self.odd, 2, two)


def check(an, N, eps, n=None):
    """bits to which the functional equation holds (64 at most at 19 digits); None when more coefficients are needed"""
    pari(f"Ltest=lfuncreate([n->vector(n,i,1),0,[-1,0,0,1],4,{N},{eps}])")
    need = int(1.08 * int(pari("lfunthetacost(Ltest)"))) + 10       # lfuncheckfeq asks for about 1.067 times this
    if need > len(an) - 1:
        return None
    pari(f"an={[int(x) for x in an[1:need + 1]]}")
    pari(f"L=lfuncreate([an,0,[-1,0,0,1],4,{N},{eps}])")
    try:
        return -int(pari("lfuncheckfeq(L)"))
    except Exception:
        return None


def run(M, ps, table, t2, B):
    t0 = time.time()
    C = Coefficients(M, B, ps, table, t2)
    res = {"M": M, "bad_primes": ew.bad_primes(M), "B": B}
    if M % 2:
        two = LOCAL["two"]["odd"]
        an = C.full(two)
        N = C.cond_odd
        best = max(((check(an, N, eps), eps) for eps in (1, -1)), key=lambda x: (x[0] is not None, x[0] or 0))
        res.update({"factor_at_2": two, "exp2": 0, "searched": 0})
    else:
        best, tried = (None, 0), 0
        for two in TWO:
            an = C.full(two)
            for e in range(0, 13):
                for eps in (1, -1):
                    b = check(an, C.cond_odd * 2 ** e, eps)
                    tried += 1
                    if b is not None and (best[0] is None or b > best[0]):
                        best = (b, eps, two, e)
            if best[0] is not None and best[0] >= PASS:
                break                                   # an established equation ends the search
        if best[0] is None:
            res.update({"conductor": None, "note": "more coefficients needed"})
            return res
        bits, eps, two, e = best
        an, N = C.full(two), C.cond_odd * 2 ** e
        best = (bits, eps)
        res.update({"factor_at_2": two, "exp2": e, "searched": tried})
    bits, eps = best
    res.update({"conductor": N, "sign": eps, "bits": bits, "established": bits is not None and bits >= PASS})
    if bits is None:
        res["note"] = "more coefficients needed"
        return res
    res["conductor_factored"] = str(pari(f"factor({N})")).replace("Mat", "")
    if res["established"]:
        res["other_sign_bits"] = check(an, N, -eps)
        # controls: a bad prime removed, a good prime added
        controls = {}
        for p in [q for q in ew.bad_primes(M)]:
            b = check(an, N // p, eps) if N % p == 0 else None
            b2 = check(an, N // p, -eps) if N % p == 0 else None
            controls[f"/{p}"] = max(x for x in (b, b2, -99) if x is not None)
        good = next(q for q in ew.primes(2, 60) if q not in ew.bad_primes(M))
        controls[f"x{good}"] = max(x for x in (check(an, N * good, eps), check(an, N * good, -eps), -99) if x is not None)
        res["controls"] = controls
        res["controls_fail"] = all(v < PASS // 2 for v in controls.values())
        # rank: order of vanishing at the centre
        check(an, N, eps)
        vals = [float(pari(f"lfun(L,2,{d})")) if d else float(pari("lfun(L,2)")) for d in range(4)]
        order = next(d for d in range(4) if abs(vals[d]) > 1e-8)
        res.update({"central": vals, "rank": order})
        res["L3"] = float(pari("lfun(L,3)"))
    res["seconds"] = round(time.time() - t0, 1)
    return res


def table_all():
    rows = []
    for name in sorted(os.listdir(OUT), key=lambda s: int(s.split(".")[0])):
        rows.append(json.load(open(os.path.join(OUT, name))))
    print("  M  bad primes               conductor     factored                         2: factor      sign  bits  controls fail  rank  L or L' at 2")
    for r in rows:
        if r.get("conductor") is None or r.get("bits") is None:
            print(f"  {r['M']:2d}  {str(r['bad_primes']):24s} not established: {r.get('note')}")
            continue
        lead = r["central"][r["rank"]] if r.get("established") else float("nan")
        print(f"  {r['M']:2d}  {str(r['bad_primes']):24s} {r['conductor']:10d}  {r['conductor_factored']:32s} {str(r['factor_at_2']):14s} "
              f"{r['sign']:+d}    {r['bits']:3d}   {str(r.get('controls_fail', '-')):5s}          {r.get('rank', '-')}    {lead:.12f}")
    json.dump(rows, open(os.path.join(HERE, "feq.json"), "w"), indent=1)
    est = [r for r in rows if r.get("established")]
    exact = [r for r in est if sorted(int(p) for p in pari(f"factor({r['conductor']})[,1]")) == r["bad_primes"]]
    ctl = [v for r in est for v in r["controls"].values() if v != -99]        # -99: not testable with the cached coefficients
    print(f"\nfunctional equation established (>= {PASS} bits): {len(est)} of {len(rows)} M tried")
    print(f"primes of the conductor = primes dividing M (M^2-16)(M^2-64): {len(exact)} of {len(est)}")
    print(f"controls (one bad prime removed, or one good prime added) that fail (< {PASS // 2} bits): "
          f"{sum(v < PASS // 2 for v in ctl)} of {len(ctl)}; largest {max(ctl)} bits")
    print("signs:", {s: [r["M"] for r in est if r["sign"] == s] for s in (1, -1)})
    print("order of vanishing at s = 2:", {k: [r["M"] for r in est if r["rank"] == k] for k in sorted({r["rank"] for r in est})})
    two = {}
    for r in est:
        if r["M"] % 2 == 0:
            cls = "2 mod 4" if r["M"] % 4 == 2 else "4 mod 8" if r["M"] % 8 == 4 else "8 mod 16" if r["M"] % 16 == 8 else "0 mod 16"
            two.setdefault((cls, r["exp2"], str(r["factor_at_2"])), []).append(r["M"])
    print("even M, by class: (class, power of 2, factor at 2): M")
    for k, v in sorted(two.items()):
        print("   ", k, v)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    if "--table" in sys.argv:
        table_all()
        sys.exit()
    pari.allocatemem(2 * 10 ** 9)
    pari.default("realprecision", 19)
    ps, table = tp_table.load()
    B = int(ps[-1])
    t2 = e2_table(int(B ** 0.5) + 2)
    for M in map(int, sys.argv[1:]):
        r = run(M, ps, table, t2, B)
        json.dump(r, open(os.path.join(OUT, f"{M}.json"), "w"), indent=1)
        print({k: v for k, v in r.items() if k not in ("central",)}, flush=True)
