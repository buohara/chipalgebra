"""Background B, vertex block (named check), on the 4D mesh: the numbers at each prime at the symmetric point M = 0.

The count is a sum over the fibres of two families of curves (su3lib.py, count_B.py):

    N_q(M) = sum over s of  N33(s^3 - 6 s) * N2(M - s),        N33 = q - 3 - 8e - a0 - 4 a1 - 4 a2,  N2 = q - 3 - a0

The pieces that are new on the 4D mesh are the sums of products of traces

    Z_j(M) = sum over s of  a_j(s^3 - 6 s) * a0(M - s),     j = 0, 1, 2   (once, four times, four times).

a0(t) and a2(t) depend on t only through W = t^2:
    a0(t) = A(W),   A(W)  = trace of  y^2 = x (x + 16)(x + W)           (two-isogenous to X + 1/X + Y + 1/Y = t)
    a2(t) = A2(W),  A2(W) = trace of  y^2 = x^3 - 48 x - 128 + 16 W
Both tables come from one transform each, for every W of the field, squares or not (section 6 of FINDINGS.md).

At M = 0 the sum over s has the mirror s -> -s. With W = s^2 and G(W) = W (W - 6)^2 = (s^3 - 6 s)^2 it splits:

    plus   P_j(q) = sum over W of          A_j(G(W)) A(W)
    minus  Q_j(q) = sum over W of  chi(W)  A_j(G(W)) A(W)

Terms from the two points where both families are singular (W = 0 and W = infinity) are taken off the plus sums:
    j = 0:  T+ = -(P_0 + 2 q + 1)                         T- = -Q_0
    j = 2:  T+ = -(P_2 + q A2(0) + trace of y^2 = x^3 + 16)     T- = -Q_2
T+ and T- over p, p^2, ... are then tested as sums of powers of d numbers of size p^(3/2) (count.euler_factor).

Parts.
 1. The same bookkeeping on the free field, where the answer is known (kb/COUNTING.md): four new numbers.
 2. The numbers at each prime at M = 0: degrees 6 and 10 (j = 0) and 6 and 10 (j = 2).
 3. The primes 5 and 11, where M = 0 meets a second special value modulo p.
 4. The spread of the first sums over primes, and the group.
 5. Other M: the first sum for every M modulo p, its size and spread.

Run from the repository root:  python3 mining/strong-su3/euler_B.py          (about 4 minutes, peak memory 1.4 GB)
                               python3 mining/strong-su3/euler_B.py --lmfdb  (adds two searches of the LMFDB)
Writes euler_B.json.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from su3lib import Tables, legendre_trace, primes, shifted_trace  # noqa: E402
from route import count  # noqa: E402

import cypari  # noqa: E402
pari = cypari.pari


def a2_table(F):
    """A2[W] = trace of y^2 = x^3 - 48 x - 128 + 16 W for every W"""
    x = np.arange(F.q)
    f = F.sub(F.sub(F.pow(x, 3), F.mul(F.num(48), x)), F.num(128))
    return shifted_trace(F, np.bincount(f, minlength=F.q).astype(np.int64), 16)


def parity_sums(p, K, pieces=("0", "2")):
    """T+ and T- for k = 1..K: {'0+': [...], '0-': [...], '2+': [...], '2-': [...]}"""
    out = {f"{j}{sg}": [] for j in pieces for sg in "+-"}
    aV = [int(x) for x in pari(f"my(E=ellinit([0,0,0,0,16]*Mod(1,{p})),a=ellap(E),v=[a,a^2-2*{p}]);"
                               f"for(k=3,{max(K, 3)},v=concat(v,[a*v[k-1]-{p}*v[k-2]]));v")]
    for k in range(1, K + 1):
        F = count.Field(p, k)
        q = F.q
        A = legendre_trace(F)
        W = np.arange(q)
        G = F.mul(W, F.pow(F.sub(W, F.num(6)), 2))
        if "0" in pieces:
            prod = A[G] * A[W]
            out["0+"].append(-(int(prod.sum()) + 2 * q + 1))
            out["0-"].append(-int((F.chi * prod).sum()))
        if "2" in pieces:
            A2 = a2_table(F)
            prod = A2[G] * A[W]
            out["2+"].append(-(int(prod.sum()) + q * int(A2[0]) + aV[k - 1]))
            out["2-"].append(-int((F.chi * prod).sum()))
        del F
    return out


def accept(sums, degree, p):
    """the candidate of count.euler_factor that has whole coefficients and roots of size p^(3/2) and reproduces
    at least one sum beyond the first degree/2. With exactly degree/2 sums the size test alone is not a test:
    it passed for degrees 10, 8 and 6 on the same sums at p = 11 (FINDINGS.md, section 6)."""
    need = degree // 2
    if len(sums) < need + 1:
        return None
    good = [c for c in count.euler_factor(sums, degree=degree, weight=3, p=p) if c["whole"] and c["sizes"] and c["checks"]]
    if len(good) != 1:
        return None
    return {"e": [int(x) for x in good[0]["e"]], "sign": good[0]["sign"], "extra": len(sums) - need}


def polystr(e):
    d = len(e)
    return f"x^{d}" + "".join(f"{(-1) ** (i + 1) * c:+d}*x^{d - 1 - i}" for i, c in enumerate(e))


def part1():
    print("1. The bookkeeping on the free field: -(sum_v A(v^2) A((M - v)^2) + 1 + q) = (four new numbers) + q a0(M)")
    ok = n = 0
    for p in (7, 11, 13):
        for k in (1, 2, 3):
            T = Tables(p, k)
            F, q = T.F, T.q
            A = legendre_trace(F)
            v = np.arange(q)
            hat = A[F.mul(v, v)]
            assert (hat[1:] == T.a0[1:]).all() and hat[0] == 1
            Z = count.convolve(F, [hat, hat])
            N4 = count.convolve(F, [F.c] * 4)
            for M in range(1, p):
                new4 = q ** 3 - 4 * q ** 2 + 4 * q - 7 - 3 * q * int(T.a0[M]) - int(N4[M])
                n += 1
                ok += -(int(Z[M]) + 1 + q) == new4 + q * int(T.a0[M])
    print(f"   {ok} of {n} cases (p = 7, 11, 13; fields of p, p^2, p^3 elements; every M modulo p but 0, where the")
    print("   singular fibres of the two factors coincide)")
    print("   A(t^2) equals the count-based trace a0(t) for every t != 0, and A(0) = 1 (the node of the fibre at t = 0)")


def part2(results):
    print("\n2. M = 0: the numbers at each prime (x^d - e1 x^(d-1) + e2 x^(d-2) - ..., roots of size p^(3/2))")
    plan = {7: 7, 13: 6, 17: 4, 19: 4, 23: 4, 29: 4, 31: 4, 37: 4}
    names = {"0+": ("a0 plus", 6), "0-": ("a0 minus", 10), "2+": ("a2 plus", 6), "2-": ("a2 minus", 10)}
    for p, K in plan.items():
        t0 = time.time()
        sums = parity_sums(p, K)
        results["sums"][str(p)] = sums
        for key, (name, deg) in names.items():
            r = accept(sums[key], deg, p)
            if r is None:
                if len(sums[key]) > deg // 2:
                    print(f"   p = {p:2d} {name:9s} degree {deg}: no equation with whole coefficients and roots of size p^(3/2)")
                continue
            fac = [int(x) for x in pari(f"apply(poldegree, factor({polystr(r['e'])})[,1]~)")]
            r["factor_degrees"] = fac
            results["euler"].setdefault(key, {})[str(p)] = r
            print(f"   p = {p:2d} {name:9s} degree {deg}: e = {r['e'][:deg // 2]}, sign {r['sign']:+d}, "
                  f"further counts reproduced: {r['extra']}, splits over the fractions into degrees {fac}")
        print(f"      ({time.time() - t0:.0f} s)", flush=True)
    for key, (name, deg) in names.items():
        got = results["euler"].get(key, {})
        tried = [p for p, K in plan.items() if K > deg // 2]
        print(f"   {name}: {deg} numbers of size p^(3/2), with at least one further count reproduced, at {len(got)} of "
              f"{len(tried)} primes tried ({', '.join(map(str, tried))})")


def part3(results):
    print("\n3. The primes 5 and 11, where a second special value meets M = 0")
    print("   special values of M: x + y with x in {0, +-2, +-sqrt 6, +-1 +- sqrt 3} (where s^3 - 6 s is 0 or +-4) and y in {0, +-4};")
    print("   M = 0 is x = y = 0; modulo 5, sqrt 6 = 4 = -y; modulo 11, 1 + sqrt 3 = -4 = y. Predicted bad primes: 2, 3, 5, 11.")
    names = {"0+": ("a0 plus", 6), "0-": ("a0 minus", 10), "2+": ("a2 plus", 6), "2-": ("a2 minus", 10)}
    for p, K in ((5, 7), (11, 6)):
        sums = parity_sums(p, K)
        results["sums"][str(p)] = sums
        for key, (name, deg) in names.items():
            full = accept(sums[key], deg, p)
            found = None
            for eps in (1, -1):                       # one number equal to +-p and deg - 2 numbers of size p^(3/2)
                r = accept([v - (eps * p) ** (k + 1) for k, v in enumerate(sums[key])], deg - 2, p)
                if r:
                    found = (eps, r)
            results["bad"].setdefault(key, {})[str(p)] = {
                "full_degree": full is not None,
                "reduced": None if found is None else {"number": found[0] * p, "e": found[1]["e"], "extra": found[1]["extra"]}}
            line = f"   p = {p:2d} {name:9s}: {deg} numbers of size p^(3/2): {'yes' if full else 'no'}"
            if found:
                line += (f"; instead {deg - 2} numbers of size p^(3/2) and the number {found[0] * p:+d}: "
                         f"{deg - 1} numbers, further counts reproduced: {found[1]['extra']}")
            print(line)


def part4(results):
    print("\n4. The spread over primes at M = 0: x_p = (first sum) / p^(3/2)")
    ps = [p for p in primes(7, 20000) if p != 11]
    xs = {"0+": [], "0-": [], "2+": [], "2-": []}
    t0 = time.time()
    for p in ps:
        F = count.Field(p, 1)
        A = legendre_trace(F)
        A2 = a2_table(F)
        W = np.arange(p)
        G = W * (W - 6) % p * (W - 6) % p
        aV = int(pari(f"ellap(ellinit([0,0,0,0,16]*Mod(1,{p})))"))
        pr0, pr2 = A[G] * A[W], A2[G] * A[W]
        n = p ** 1.5
        xs["0+"].append(-(int(pr0.sum()) + 2 * p + 1) / n)
        xs["0-"].append(-int((F.chi * pr0).sum()) / n)
        xs["2+"].append(-(int(pr2.sum()) + p * int(A2[0]) + aV) / n)
        xs["2-"].append(-int((F.chi * pr2).sum()) / n)
    print(f"   {len(ps)} primes from 7 to 20000 without 11  ({time.time() - t0:.0f} s)")
    print("   piece      degree  mean    mean x^2  mean x^4  mean x^6   largest |x|")
    for key, (name, deg) in {"0+": ("a0 plus", 6), "0-": ("a0 minus", 10), "2+": ("a2 plus", 6), "2-": ("a2 minus", 10)}.items():
        x = np.array(xs[key])
        m = [float(x.mean()), float((x ** 2).mean()), float((x ** 4).mean()), float((x ** 6).mean()), float(np.abs(x).max())]
        se = [float((x ** k).std() / len(x) ** 0.5) for k in (1, 2, 4, 6)]
        results["spread"][key] = {"primes": len(ps), "mean": m[0], "m2": m[1], "m4": m[2], "m6": m[3], "max": m[4],
                                  "standard_errors": se}
        print(f"   {name:9s}  {deg:2d}     {m[0]:+.3f}  {m[1]:.3f}     {m[2]:.2f}      {m[3]:.1f}       {m[4]:.2f}"
              f"      standard errors {se[0]:.3f}, {se[1]:.3f}, {se[2]:.2f}, {se[3]:.1f}")
    print("   the whole symplectic group USp(d), d >= 6: mean 0, mean x^2 = 1, mean x^4 = 3, mean x^6 = 15")
    # the sign of the pairing: mean of (second sum) / p^3 is -1 for a symplectic group, +1 for an orthogonal one
    ps2 = [p for p in primes(7, 400) if p != 11]
    acc = {"0+": [], "0-": [], "2+": [], "2-": []}
    for p in ps2:
        s2 = parity_sums(p, 2)
        for key in acc:
            acc[key].append(s2[key][1] / p ** 3)
    for key in acc:
        results["spread"][key]["second_sum_mean"] = float(np.mean(acc[key]))
    print(f"   mean of (second sum) / p^3 over {len(ps2)} primes below 400: "
          + ", ".join(f"{k}: {float(np.mean(v)):+.2f}" for k, v in acc.items()) + "   (symplectic: -1, orthogonal: +1)")


def part5(results):
    print("\n5. Other M: the first sum T(M) = -(sum_s a0(s^3 - 6 s) a0(M - s) + 1 + q) for every M modulo p")
    def special(p):
        r = np.arange(p)
        xs = [0, 2, p - 2] + [int(v) for v in r[(r * r - 6) % p == 0]] \
            + [int(v) for v in r[(((r - 1) ** 2 - 3) % p == 0) | (((r + 1) ** 2 - 3) % p == 0)]]
        return {(x + y) % p for x in xs for y in (0, 4, p - 4)}
    small = {p: len(special(p)) for p in (5, 7, 11, 13, 17, 19, 23)}
    results["other_M"]["special_residues"] = small
    print("   number of special values of M modulo p: " + ", ".join(f"{n} of {p}" for p, n in small.items()))
    print("   at p = 5, 7, 11, 13 every M is special; 17 is the first prime with a general M")
    print("   prime    M not special   largest |T| / p^(3/2)   mean x^2   mean x^4   mean x^6")
    for p in (1009, 10007, 100003):
        F = count.Field(p, 1)
        A = legendre_trace(F)
        sv = np.arange(p)
        hat = A[sv * sv % p]
        g = (sv ** 3 - 6 * sv) % p
        Z = count.convolve(F, [hat[g], hat])
        sp_ = special(p)
        keep = np.array([M not in sp_ for M in range(p)])
        x = -(Z[keep] + 1 + p) / p ** 1.5
        m = [float(np.abs(x).max()), float((x ** 2).mean()), float((x ** 4).mean()), float((x ** 6).mean())]
        results["other_M"][str(p)] = {"values": int(keep.sum()), "max": m[0], "m2": m[1], "m4": m[2], "m6": m[3]}
        print(f"   {p:6d}   {int(keep.sum()):6d}          {m[0]:.2f}                    {m[1]:.3f}      {m[2]:.2f}       {m[3]:.1f}")
    print("   18 numbers of size p^(3/2) give |T| / p^(3/2) <= 18; the number 18 is computed from the special fibres, not measured")
    # a measured lower bound: M = 1 at p = 17 (17 divides none of the distances from 1 to the special values)
    p, M, sums = 17, 1, []
    for k in range(1, 6):
        F = count.Field(p, k)
        A = legendre_trace(F)
        sv = np.arange(F.q)
        hat = A[F.mul(sv, sv)]
        g = F.sub(F.pow(sv, 3), F.mul(F.num(6), sv))
        sums.append(-(int(count.convolve(F, [hat[g], hat])[M]) + 1 + F.q))
        del F
    fits = [d for d in (2, 4, 6, 8) if accept(sums, d, p)]
    results["other_M"]["M=1,p=17"] = {"sums": sums, "degrees_that_fit": fits}
    print(f"   M = 1, p = 17, sums over p .. p^5: {sums}")
    print(f"   equations of degree 2, 4, 6, 8 with roots of size p^(3/2) that reproduce a further sum: {fits or 'none'}"
          "  (so more than 8 numbers)")


def lookups(results):
    from route import identify
    print("\n6. LMFDB searches by the factors at 7 and 13")
    for key, deg in (("0+", 6), ("0-", 10)):
        eu = {}
        for p in (7, 13):
            e = results["euler"][key][str(p)]["e"]
            eu[p] = [1] + [(-1) ** (i + 1) * c for i, c in enumerate(e)]
        rows = identify.lfunctions(deg, 3, eu)
        results["lmfdb"][key] = "not reached" if rows is None else [r["label"] for r in rows]
        print(f"   degree {deg}, weight 3: {'not reached' if rows is None else (rows if rows else 'no L-function with these factors')}")


if __name__ == "__main__":
    results = {"sums": {}, "euler": {}, "bad": {}, "spread": {}, "other_M": {}, "lmfdb": {}}
    part1()
    part2(results)
    part3(results)
    part4(results)
    part5(results)
    if "--lmfdb" in sys.argv:
        lookups(results)
    json.dump(results, open(os.path.join(HERE, "euler_B.json"), "w"), indent=1)
