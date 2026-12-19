"""The free electron's row: four numbers per prime, the bad primes, the whole L-function, the spread.

Run from the repository root:  python3 mining/qed-electron/free_row.py        (about 45 seconds; writes free.json)

Equation (equation.py):  u0 - u1 - u2 - u3 + m^2 + 4 = 0.  Changing the sign of the step factor along time gives
u0 + u1 + u2 + u3 = M with M = m^2 + 4, the free field of free_ladder.py at that M. The family in M has the
special values M = 0, 4, -4, 8, -8 (NOTES.md); for the electron m^2 = M - 4, so m = 0 and m = 2 are special.

Count (COUNTING.md, worked case): over the field of q = p^k elements
    P_k = q^3 - 4 q^2 + 4 q - 7 - 3 q a_q(E_M) - N4(M),     a_q(E_M) = q - 3 - N2(M),
N2, N4 = number of solutions of u1 + u2 = M and of u1 + .. + u4 = M, each for every M from one transform.

1. the fast count against plain enumeration
2. m = 1 (M = 5): four numbers at each good prime up to 97 under rule 3 (two sums fix the equation, the third
   and fourth counts test it); two numbers are not accepted
3. the bad primes 3, 5, 13 (where M meets a special value) and the prime 2 (counted by enumeration)
4. the whole L-function: conductor, sign, functional equation; values at s = 1, 2, 3
5. the spread of the numbers over the primes (group)
6. the two transitions m = 0 and m = 2: two numbers per prime, from weight-4 modular forms
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from ff import accepted, newton_fit, show                          # noqa: E402
from route import count, identify                                  # noqa: E402

OUT = os.path.join(HERE, "free.json")


def primes(a, b):
    return [p for p in range(max(a, 2), b) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


def counts(p, k, Ms=None):
    """N2(M) for every M in the prime field and N4(M) for the M in Ms (default: all), over the field of p^k
    elements. N2 comes from one transform. The second step is an exact sum for each M: count.convolve refuses
    four pieces above q = 46340 (its guard on exactness), so the last convolution is a dot product of whole
    numbers."""
    F = count.Field(p, k)
    q = F.q
    n2 = count.convolve(F, [F.c] * 2)
    assert 4 * q ** 3 < 2 ** 63
    w = np.arange(q)
    n4 = {}
    for M in (range(p) if Ms is None else Ms):
        M %= p
        idx = (M - w) % p if k == 1 else F.sub(np.full(q, M), w)
        n4[M] = int(np.dot(n2, n2[idx]))
    return q, n2[:p], n4


def power_sum(p, k, M):
    q, n2, n4 = counts(p, k, [M])
    a2 = q - 3 - int(n2[M % p])
    return q ** 3 - 4 * q ** 2 + 4 * q - 7 - 3 * q * a2 - n4[M % p], a2, n4[M % p]


def char2(M, K):
    """the same sums over the fields of 2^k elements, by enumeration (route.count.Field takes odd primes only)"""
    out = []
    for k in range(1, K + 1):
        irr = {1: 0b11, 2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101, 6: 0b1000011}[k]
        q = 1 << k

        def mul(a, b):
            r = 0
            while b:
                if b & 1:
                    r ^= a
                a <<= 1
                if a & q:
                    a ^= irr
                b >>= 1
            return r
        inv = {a: next(b for b in range(1, q) if mul(a, b) == 1) for a in range(1, q)}
        c = np.zeros(q, dtype=np.int64)
        for x in range(1, q):
            c[x ^ inv[x]] += 1
        idx = np.arange(q)
        n2 = np.array([int((c * c[t ^ idx]).sum()) for t in range(q)])
        n4 = int((n2 * n2[(M % 2) ^ idx]).sum())
        a2 = q - 3 - int(n2[M % 2])
        out.append(q ** 3 - 4 * q ** 2 + 4 * q - 7 - 3 * q * a2 - n4)
    return out


def trimmed_factor(sums):
    """the factor 1 + c_1 T + ... from power sums by Newton's rule, with no mirror rule (for bad primes):
    uses the first four sums, and returns (factor, how many further sums it reproduces, how many were given)"""
    from fractions import Fraction
    e = [Fraction(1)]
    for k in range(1, 5):
        e.append(sum((-1) ** (i - 1) * e[k - i] * sums[i - 1] for i in range(1, k + 1)) / k)
    if any(v.denominator != 1 for v in e):
        return None, 0, 0
    c = [int((-1) ** i * v) for i, v in enumerate(e)]
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    d = len(c) - 1
    P = list(sums[:4])
    for k in range(5, len(sums) + 1):
        P.append(sum((-1) ** (i - 1) * e[i] * P[k - i - 1] for i in range(1, d + 1)))
    return c, sum(P[k - 1] == sums[k - 1] for k in range(5, len(sums) + 1)), len(sums) - 4


def dirichlet(fac, B):
    """a_1 .. a_B from the factors {p: [1, c_1, c_2, ...]} (factor 1 + c_1 T + ...)"""
    an = np.zeros(B + 1, dtype=object)
    an[1] = 1
    for p in sorted(fac):
        c, s, pk = fac[p], [1], p
        while pk <= B:
            s.append(-sum(c[j] * s[len(s) - j] for j in range(1, min(len(s), len(c) - 1) + 1)))
            pk *= p
        new = an.copy()
        for k in range(1, len(s)):
            idx = np.arange(1, B // p ** k + 1)
            new[idx * p ** k] += an[idx] * s[k]
        an = new
    return [int(x) for x in an[1:]]


def main():
    import cypari
    pari = cypari.pari
    pari.allocatemem(10 ** 9, 2 * 10 ** 9, silent=True)
    pari.default("realprecision", 38)
    res = {}
    M = 5

    print("1. fast count against plain enumeration, u0 - u1 - u2 - u3 + m^2 + 4 = 0")
    inv = lambda p: np.array([0] + [pow(a, -1, p) for a in range(1, p)], dtype=np.int64)
    ok = total = 0
    for p in (5, 7, 11):
        iv = inv(p)
        _, _, n4 = counts(p, 1)
        for m in (0, 1, 2, 3):
            plain = count.torus_count(lambda a, b, c, d: (a + iv[a]) - (b + iv[b]) - (c + iv[c]) - (d + iv[d]) + m * m + 4, p, 4)
            total += 1
            ok += plain == int(n4[(m * m + 4) % p])
    print(f"   {ok} of {total} cases agree (p = 5, 7, 11; m = 0, 1, 2, 3)")

    print("\n2. m = 1 (M = 5): the numbers at good primes")
    bad = [p for p in primes(2, 100) if (2 * M * (M * M - 16) * (M * M - 64)) % p == 0]
    print("   primes where M = 5 meets a special value 0, +-4, +-8 (and 2):", bad)
    good = [p for p in primes(3, 100) if p not in bad]
    fac, four, two, rows = {}, 0, 0, []
    for p in good:
        K = 4 if p <= 23 else 3
        sums = [power_sum(p, k, M)[0] for k in range(1, K + 1)]
        acc4 = accepted(newton_fit(sums, 4, 3, p))
        acc2 = accepted(newton_fit(sums, 2, 3, p))
        four += bool(acc4)
        two += bool(acc2)
        if acc4:
            e = acc4[0]["e"]
            fac[p] = [1, -e[0], e[1], -e[2], e[3]]
            rows.append((p, e[0], e[1], acc4[0]["reproduced"], acc4[0]["tested"]))
    print(f"   four numbers of size p^(3/2) accepted under rule 3: {four} of {len(good)} good primes from 7 to 97;"
          f" two numbers accepted: {two} of {len(good)}")
    print("   (p, sum of the numbers, sum of their products in pairs, further counts reproduced, of):")
    for i in range(0, len(rows), 4):
        print("     ", rows[i:i + 4])
    print("   p = 7:", show([-fac[7][1], fac[7][2], -fac[7][3], fac[7][4]]), "   p = 11:", show([-fac[11][1], fac[11][2], -fac[11][3], fac[11][4]]))
    res["good"] = {"primes": good, "four_accepted": four, "two_accepted": two,
                   "factors": {str(p): fac[p] for p in fac}}

    print("\n3. bad primes")
    badfac = {}
    for p, K in ((3, 9), (13, 5)):
        sums = [power_sum(p, k, M)[0] for k in range(1, K + 1)]
        four_ok = bool(accepted(newton_fit(sums, 4, 3, p)))
        c, rep, tested = trimmed_factor(sums)
        badfac[p] = c
        print(f"   p = {p:2d}: four numbers of size p^(3/2) accepted: {four_ok}; factor from counts {c}"
              f" (1 + c_1 T + ...), {rep} of {tested} further counts reproduced")
    # p = 5 divides M: the count is that of M = 0, and N4 = q^3 - 2 q^2 - 7 - (alpha^k + beta^k) with alpha, beta the
    # numbers of the weight-4 form of level 8 (eta(2z)^4 eta(4z)^4)
    pari("f8 = lfunan(lfunetaquo([2,4;4,4]), 100)")
    a8 = [int(v) for v in pari("f8")]
    print("   weight-4 form of level 8, a_3, a_5, a_7, a_11:", [a8[p - 1] for p in (3, 5, 7, 11)])
    ok = total = 0
    for p, K in ((5, 6), (3, 6), (7, 5), (11, 4)):
        S = [a8[p - 1], a8[p - 1] ** 2 - 2 * p ** 3]
        while len(S) < K:
            S.append(a8[p - 1] * S[-1] - p ** 3 * S[-2])
        for k in range(1, K + 1):
            q, _, n4 = counts(p, k, [0])
            total += 1
            ok += int(n4[0]) == q ** 3 - 2 * q ** 2 - 7 - S[k - 1]
    print(f"   at M = 0: N4 = q^3 - 2 q^2 - 7 - (alpha^k + beta^k) in {ok} of {total} cases (p = 3, 5, 7, 11; hand check:"
          f" p = 5, 125 - 50 - 7 + 2 = 70)")
    badfac[5] = [1, -a8[4] - 5, 125 + 5 * a8[4], -625]              # (1 - 5 T)(1 - a_5 T + 125 T^2)
    print(f"   p =  5: factor (1 - 5 T)(1 - a_5 T + 125 T^2) = {badfac[5]}; the part 1 - 5 T is fixed by step 4")
    s2 = char2(M, 6)
    acc = accepted(newton_fit(s2, 4, 3, 2))
    e = acc[0]["e"]
    badfac[2] = [1, -e[0], e[1], -e[2], e[3]]
    print(f"   p =  2: sums over 2, 4, .., 64 elements {s2}; four numbers accepted: {bool(acc)},"
          f" {acc[0]['reproduced']} of {acc[0]['tested']} further counts; factor {badfac[2]}  (2 is a good prime)")
    res["bad"] = {str(p): badfac[p] for p in badfac}

    print("\n4. the whole L-function", flush=True)
    B = 6000
    allfac = dict(badfac)
    for p in primes(3, B):
        if p in allfac:
            continue
        if p in fac:
            allfac[p] = fac[p]
        elif p * p <= B:
            t1, t2 = power_sum(p, 1, M)[0], power_sum(p, 2, M)[0]
            allfac[p] = [1, -t1, (t1 * t1 - t2) // 2, -p ** 3 * t1, p ** 6]
        else:
            allfac[p] = [1, -power_sum(p, 1, M)[0]]
    res["a_p"] = {str(p): -allfac[p][1] for p in sorted(allfac)}
    an = dirichlet(allfac, B)
    print("   a_1 .. a_16:", an[:16])
    pari(f"an = {an}")
    tried = {}
    for N in (585, 195, 1755, 2925, 1170, 2340):
        for eps in (1, -1):
            pari(f"Lt = lfuncreate([an, 0, [-1, 0, 0, 1], 4, {N}, {eps}])")
            tried[(N, eps)] = -int(pari("lfuncheckfeq(Lt)"))
    best = max(tried, key=tried.get)
    print("   functional equation s <-> 4 - s, bits that hold, by (conductor, sign):", tried)
    alt = {}
    for label, f5 in (("without 1 - 5 T", [1, -a8[4], 125]), ("with 1 + 5 T", [1, -a8[4] + 5, 125 - 5 * a8[4], 625])):
        pari(f"an2 = {dirichlet({**allfac, 5: f5}, B)}")
        alt[label] = max(-int(pari(f"lfuncheckfeq(lfuncreate([an2, 0, [-1, 0, 0, 1], 4, {N}, 1]))")) for N in (585, 2925))
    print("   other factors at 5, best of conductors 585 and 2925:", alt)
    N, eps = best
    pari(f"L = lfuncreate([an, 0, [-1, 0, 0, 1], 4, {N}, {eps}])")
    print(f"   conductor {N} = 3^2 * 5 * 13, sign {eps:+d}, holds to {tried[best]} bits with {B} coefficients")
    vals = {s: str(pari(f"lfun(L, {s})")) for s in (1, 2, 3)}
    print("   L(1) =", vals[1][:24], "  L(2) =", vals[2][:24], "  L(3) =", vals[3][:24])
    res["L"] = {"conductor": N, "sign": eps, "bits": tried[best], "coefficients": B, "values": vals,
                "tried": {f"{k[0]},{k[1]}": v for k, v in tried.items()}, "other_factors_at_5": alt}

    print("\n5. the spread over the primes: x = (sum of the numbers) / p^(3/2), y = (sum of products in pairs) / p^3", flush=True)
    xs = np.array([-allfac[p][1] / p ** 1.5 for p in sorted(allfac) if p not in badfac])
    ys = []
    for p in primes(7, 400):
        if p in badfac:
            continue
        if len(allfac[p]) == 5:
            ys.append(allfac[p][2] / p ** 3)
        else:
            t1, t2 = power_sum(p, 1, M)[0], power_sum(p, 2, M)[0]
            ys.append((t1 * t1 - t2) / 2 / p ** 3)
    ys = np.array(ys)
    mom = {"n_x": len(xs), "x1": float(xs.mean()), "x2": float((xs ** 2).mean()), "x4": float((xs ** 4).mean()),
           "n_y": len(ys), "y1": float(ys.mean()), "y2": float((ys ** 2).mean())}
    print(f"   {mom['n_x']} primes below {B}: mean x = {mom['x1']:.3f}, mean x^2 = {mom['x2']:.3f}, mean x^4 = {mom['x4']:.3f}")
    print(f"   {mom['n_y']} primes below 400: mean y = {mom['y1']:.3f}, mean y^2 = {mom['y2']:.3f}")
    print("   the symplectic group of 4 x 4 arrays, USp(4), gives 0, 1, 3 and 1, 2; a product of two plane turns"
          " SU(2) x SU(2) gives 0, 2, 10 and 2, 5")
    res["spread"] = mom

    print("\n6. the transitions m = 0 (M = 4) and m = 2 (M = 8)")
    pari("g12 = mfcoefs(mfeigenbasis(mfinit([12, 4], 0))[1], 100)")
    a12 = [int(v) for v in pari("g12")][1:]
    pari("f6 = lfunan(lfunetaquo([1,2;2,2;3,2;6,2]), 100)")
    a6 = [int(v) for v in pari("f6")]
    pari("E8 = ellinit([0, 56, 0, 16, 0])")
    ok4 = ok8 = total = 0
    for p in primes(5, 60):
        _, _, n4 = counts(p, 1, [4, 8])
        chi = 1 if p % 4 == 1 else -1
        total += 1
        ok4 += int(n4[4 % p]) == p ** 3 - 4 * p ** 2 + 4 * p - 7 - a12[p - 1] - 4 * chi * p
        ok8 += int(n4[8 % p]) == p ** 3 - 4 * p ** 2 + 3 * p - 7 - a6[p - 1] - 3 * p * int(pari(f"ellap(E8, {p})"))
    print(f"   m = 0: N = p^3 - 4 p^2 + 4 p - 7 - a_p(g) - 4 chi(p) p, g the weight-4 form of level 12: {ok4} of {total} primes 5 to 59")
    print(f"   m = 2: N = p^3 - 4 p^2 + 3 p - 7 - a_p(f) - 3 p a_p(E), f the weight-4 form of level 6, E the plane curve at 8"
          f" (conductor {int(pari('ellglobalred(E8)[1]'))}): {ok8} of {total} primes")
    res["transitions"] = {"m=0": {"form": "weight 4, level 12", "pass": ok4, "of": total},
                          "m=2": {"form": "weight 4, level 6", "pass": ok8, "of": total}}

    print("\n7. the LMFDB")
    hits = identify.lfunctions(4, 3, {2: badfac[2], 7: fac[7]}, conductor=585)
    print("   L-functions of degree 4, weight 3, conductor 585 with these factors at 2 and 7:", hits)
    E5 = pari("ellminimalmodel(ellinit([0, 17, 0, 16, 0]))")
    ainvs = [int(E5[i]) for i in range(5)]
    cond5 = int(pari("ellglobalred(ellinit([0, 17, 0, 16, 0]))[1]"))
    look = identify.curve(ainvs, cond5)
    print(f"   the plane curve at M = 5 (three times p times its number sits in the count): conductor {cond5}, {look}")
    res["lmfdb"] = {"degree4": hits, "plane_curve": {"ainvs": ainvs, "conductor": cond5, "lookup": look}}
    json.dump(res, open(OUT, "w"), indent=1, sort_keys=True)
    print(f"\nwritten: {OUT}")


if __name__ == "__main__":
    main()
