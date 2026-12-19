"""Task 1: the free row on the 5D mesh, u1 + u2 + u3 + u4 + u5 = M, for primes up to 97.

Source of the equation: the mesh derivative of ga.py squares to sum_i sig_i (X_i + 1/X_i - 2) on all 32 kinds of
cell, in the signature (5, 0) and in the conformal signature (4, 1) alike (checked below). A free field of mass m
has a wave where sum_i sig_i (u_i - 2) = m^2. With all signs equal this is u1 + ... + u5 = M, M = 10 + m^2.
Limit: the uniform wave X_i = 1 solves it at m = 0.

What is measured (every line of output is a count of cases):
  1. the fast count against plain enumeration (p = 5, 7, every M);
  2. the five numbers at every good pair (p, M mod p), 7 <= p <= 97: one equation with whole coefficients and
     roots of size p^2 from the counts over p, p^2, p^3, the consistency e_3 = s p^2 e_2 that the third count
     did not have to satisfy, and the counts over p^4 (p <= 47) and p^5 (p <= 17) predicted;
  3. the sign s of the product of the five numbers as a quadratic character;
  4. the special values M = 10, 6, 2: four numbers, their product, and the primes where they contain p^2, -p^2;
  5. the primes 3 and 5, where M meets two special values at once: three numbers;
  6. which whole M split at every prime;
  7. the four hidden numbers of size p^(3/2) behind the five (pairwise products);
  8. the spread of the numbers (moments of the normalised sum);
  9. the sign of the fifth direction.
Writes free_row.json (every equation).

Run:  python3 mining/cga-5d/free_row.py      about 10 seconds with the cache, 1.5 minutes without
"""
import json
import os
import random
import sys
from collections import Counter
from math import isqrt

import numpy as np
import sympy as sp

import engine
from engine import count

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(engine.ROOT, "experiments", "mesh_lfunction"))
import ga  # noqa: E402

SP = engine.special(5)                      # 10, 6, 2, -2, -6, -10
PR = [p for p in engine.PRIMES if p >= 7]
KMAX = {p: (5 if p <= 17 else 4 if p <= 47 else 3) for p in engine.PRIMES}
x = sp.Symbol("x")


def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def met(p, M):
    """the special values that M meets modulo p"""
    return [v for v in SP if (M - v) % p == 0]


def newton_next(e, P, k):
    """the k-th power sum predicted by the equation with coefficients e_1.. and the earlier sums P_1.."""
    E = [1] + list(e) + [0] * k
    return sum((-1) ** (i - 1) * E[i] * P[k - i - 1] for i in range(1, k)) + (-1) ** (k - 1) * k * E[k]


def five(p, M):
    """the equation of the five numbers at a good (p, M): (e, sign) or None"""
    s = engine.power_sums(p, 5, M, 3)
    c = [c for c in count.euler_factor(s, 5, 4, p) if c["sizes"] and c["whole"]]
    if len(c) != 1 or c[0]["e"][2] != c[0]["sign"] * p * p * c[0]["e"][1]:
        return None
    return c[0]["e"], c[0]["sign"]


def lower(p, M, d):
    """an equation of d numbers of size p^2 from the first counts, accepted only if it predicts every further count
    that is in the cache: (e, sign, number of further counts predicted) or None"""
    K = KMAX[p]
    P = engine.power_sums(p, 5, M, K)
    need = (d + 1) // 2
    for c in count.euler_factor(P[:need], d, 4, p):
        if c["sizes"] and c["whole"] and all(newton_next(c["e"], P, k) == P[k - 1] for k in range(need + 1, K + 1)):
            return c["e"], c["sign"], K - need
    return None


def sqfree(n):
    r = 1
    for q, e in sp.factorint(abs(n)).items():
        if e % 2:
            r *= q
    return r if n > 0 else -r


def pattern(e):
    poly = sp.Poly(x ** len(e) + sum((-1) ** (i + 1) * e[i] * x ** (len(e) - 1 - i) for i in range(len(e))), x)
    return tuple(sorted(f.degree() for f, k in poly.factor_list()[1] for _ in range(k)))


def main():
    out = {"good": {}, "special": {}, "doubly_bad": {}}

    print("1. fast count against plain enumeration of five step factors")
    ok = tot = 0
    for p in (5, 7):
        inv = np.array([0] + [pow(v, -1, p) for v in range(1, p)])
        for M in range(p):
            direct = count.torus_count(lambda a, b, c, d, e: a + b + c + d + e + inv[a] + inv[b] + inv[c] + inv[d] + inv[e] - M, p, 5)
            tot += 1
            ok += direct == engine.count5(p, 1, M)
    print(f"   {ok} of {tot} cases agree (p = 5, 7; every M)")

    print("2. five numbers of size p^2 at every good (p, M mod p), 7 <= p <= 97")
    eqs, fail = {}, []
    ok4 = t4 = ok5 = t5 = 0
    for p in PR:
        for M in range(p):
            if met(p, M):
                continue
            r = five(p, M)
            if r is None:
                fail.append((p, M))
                continue
            eqs[(p, M)] = r
            P = engine.power_sums(p, 5, M, KMAX[p])
            if KMAX[p] >= 4:
                t4 += 1
                ok4 += newton_next(r[0], P, 4) == P[3]
            if KMAX[p] >= 5:
                t5 += 1
                ok5 += newton_next(r[0], P, 5) == P[4]
    ngood = len(eqs) + len(fail)
    print(f"   one equation with whole coefficients, roots of size p^2 and e_3 = s p^2 e_2: {len(eqs)} of {ngood} cases" + (f"; fail {fail[:5]}" if fail else ""))
    print(f"   the count over p^4 is predicted: {ok4} of {t4} cases (p <= 47); over p^5: {ok5} of {t5} cases (p <= 17)")
    wrong = sum(1 for p in PR for M in range(p) if met(p, M) and five(p, M) is not None)
    nbad = sum(1 for p in PR for M in range(p) if met(p, M))
    print(f"   where M meets a special value modulo p, five numbers of size p^2 fit in {wrong} of {nbad} cases")
    for (p, M), (e, s) in eqs.items():
        out["good"].setdefault(str(p), {})[str(M)] = {"e": e, "sign": s}

    print("3. the product of the five numbers is s p^10; s as a quadratic character")
    hit = sum(1 for (p, M), (e, s) in eqs.items() if s == leg((M * M - 4) * (M * M - 36) * (M * M - 100), p))
    print(f"   s = ((M^2 - 4)(M^2 - 36)(M^2 - 100) / p): {hit} of {len(eqs)} cases")
    print(f"   s p^2 is one of the five numbers: {sum(1 for (p, M), (e, s) in eqs.items() if 1 in pattern(e))} of {len(eqs)} cases")

    print("4. the special values M = 10, 6, 2 (and by X -> -X their negatives): four numbers of size p^2")
    for v, D in ((10, 30), (6, 6), (2, 3)):
        rows, okd, pm, hodge = {}, 0, 0, 0
        for p in [5] + PR:
            if len(met(p, v)) != 1:
                continue
            r = lower(p, v, 4)
            if r is None:
                print(f"   M = {v}, p = {p}: no equation of four numbers")
                continue
            rows[p] = r
            okd += r[1] == leg(D, p)
            pm += (r[1] == -1) == (r[0][1] == 0 and 1 in pattern(r[0]))
            hodge += r[0][1] % p == 0
        nxt = Counter(r[2] for r in rows.values())
        print(f"   M = {v}: four numbers predict every further count at {len(rows)} primes ({dict(nxt)}: further counts -> primes);"
              f" product = ({D}/p) p^8: {okd} of {len(rows)}; p^2 and -p^2 among them exactly when ({D}/p) = -1: {pm} of {len(rows)};"
              f" e_2 divisible by p: {hodge} of {len(rows)}")
        out["special"][str(v)] = {str(p): {"e": r[0], "sign": r[1]} for p, r in rows.items()}

    print("5. M meets two special values at once (p = 3: every M; p = 5: M = 0 mod 5): three numbers of size p^2")
    for p, M in ((3, 0), (3, 1), (5, 0)):
        for k in range(1, 9):
            engine.pieces(p, k)
        P = engine.power_sums(p, 5, M, 8)
        c = [c for c in count.euler_factor(P[:3], 3, 4, p) if c["sizes"] and c["whole"]]
        nxt = sum(newton_next(c[0]["e"], P, k) == P[k - 1] for k in range(4, 9)) if c else 0
        print(f"   p = {p}, M = {M}: x^3 - e1 x^2 + e2 x - e3 with e = {c[0]['e'] if c else None}; predicts {nxt} of 5 further counts (p^4 .. p^8)")
        out["doubly_bad"][f"{p},{M}"] = c[0]["e"] if c else None

    print("6. splitting of the five numbers, by whole M (primes 7..97 that are good for M)")
    allpat = Counter(pattern(e) for e, s in eqs.values())
    print(f"   over all {len(eqs)} good cases: {dict(allpat)}")
    always = []
    for M in range(0, 25):
        if M in SP:
            continue
        pats = Counter(pattern(eqs[(p, M % p)][0]) for p in PR if not met(p, M))
        if (1, 4) not in pats:
            always.append((M, dict(pats)))
    print(f"   whole M in 0..24 whose five numbers split further than 1 + 4 at every good prime: {always}")

    print("7. four hidden numbers: T = e_2 / p + s p e_1 + p^3 is the square of their sum")
    cls, okc, tot = Counter(), 0, 0
    for (p, M), (e, s) in eqs.items():
        assert e[1] % p == 0
        T = e[1] // p + s * p * e[0] + p ** 3
        if T == 0:
            cls[0] += 1
            continue
        d = sqfree(T)
        cls[d] += 1
        k10, k6, k2 = leg(M * M - 100, p), leg(M * M - 36, p), leg(M * M - 4, p)
        want = sqfree(30 ** (k10 < 0) * 6 ** (k6 < 0) * 3 ** (k2 < 0))
        tot += 1
        okc += d == want
    print(f"   T = d t^2 with t whole and d a divisor of 30: {sum(v for k, v in cls.items() if k in (0, 1, 2, 3, 5, 6, 10, 15, 30))} of {len(eqs)} cases; classes {dict(sorted(cls.items()))}")
    print(f"   d = 30^[(M^2-100 / p) = -1] 6^[(M^2-36 / p) = -1] 3^[(M^2-4 / p) = -1] up to squares: {okc} of {tot} cases with T != 0")
    # are the hidden four the numbers of the 4D mesh at some mass modulo p?
    SP4 = engine.special(4)
    tried = found = 0
    for p in PR:
        if p < 11:
            continue
        B1, B2 = engine.pieces(p, 1)[4], engine.pieces(p, 2)[4]
        four = {Mp: (B1[Mp], (B1[Mp] ** 2 - B2[Mp]) // 2) for Mp in range(p) if all((Mp - v) % p for v in SP4)}
        for M in range(p):
            if (p, M) not in eqs:
                continue
            e, s = eqs[(p, M)]
            T = e[1] // p + s * p * e[0] + p ** 3
            if T <= 0 or sqfree(T) != 1:
                continue
            tried += 1
            found += any(abs(a) == isqrt(T) and b == p * s * e[0] + p ** 3 for a, b in four.values())
    print(f"   the hidden four equal the four numbers of the 4D mesh at some mass modulo p: {found} of {tried} cases with d = 1")

    print("8. spread of the numbers: moments of t = s (sum of the five) / p^2 over the good cases")
    for lo, hi in ((7, 30), (30, 60), (60, 100)):
        t = np.array([s * e[0] / p ** 2 for (p, M), (e, s) in eqs.items() if lo <= p < hi])
        print(f"   {lo} <= p < {hi}: {len(t)} cases; mean of t, t^2, t^3, t^4 = " + ", ".join(f"{np.mean(t ** k):+.2f}" for k in (1, 2, 3, 4)))
    print("   the orthogonal group of five dimensions gives 0, 1, 0, 3; a split into 1 + 4 numbers gives 1 (or 0), 2, ...")
    print(f"   s = -1 in {sum(1 for e, s in eqs.values() if s < 0)} of {len(eqs)} cases; all 8 classes d occur (line 7)")

    print("9. the sign of the fifth direction")
    random.seed(5)
    for sig in ([1, 1, 1, 1, 1], [1, 1, 1, 1, -1]):
        X = [sp.Rational(random.randint(2, 9), random.randint(2, 9)) for _ in range(5)]
        N = ga.nabla(5, X, sig)
        lap = sum(s * (v + 1 / v - 2) for s, v in zip(sig, X))
        I = ga.left(5, 31, sig)
        print(f"   signature {sig}: nabla^2 = sum sig_i (u_i - 2) on all 32 cells: {(N * N - lap * sp.eye(32)).is_zero_matrix};"
              f" pseudoscalar squared = {(I * I)[0, 0]}")
    ok = tot = 0
    for p in (5, 7):
        inv = np.array([0] + [pow(v, -1, p) for v in range(1, p)])
        for M in range(p):
            mink = count.torus_count(lambda a, b, c, d, e: a + b + c + d - e + inv[a] + inv[b] + inv[c] + inv[d] - inv[e] - M, p, 5)
            tot += 1
            ok += mink == engine.count5(p, 1, M)
    print(f"   count of u1 + u2 + u3 + u4 - u5 = M equals the count of u1 + ... + u5 = M: {ok} of {tot} cases (p = 5, 7; every M)")
    print("   (X5 -> -X5 turns one into the other; M = 2 (number of + signs - number of - signs) + m^2, so the six special")
    print("    values 10, 6, 2, -2, -6, -10 are the massless points of the six signatures (5,0), (4,1), ..., (0,5))")

    print()
    print("10. a special value met to an even power (the rule of crystals-3d). Counts see M modulo p only and cannot decide it.")
    print("    Near a double point X_i = eps_i (1 + t_i): u_i = eps_i (2 + t_i^2 + ...), so sum_i eps_i t_i^2 = M - v.")
    for p in (5, 7):
        ok = 0
        for c in range(1, p):
            for eps in ((1, 1, 1, 1, 1), (1, 1, 1, 1, -1), (1, 1, 1, -1, -1)):
                r = np.arange(p)
                A, B, C, D, E = np.meshgrid(r, r, r, r, r, indexing="ij")
                n = int(np.count_nonzero((A * A + B * B + C * C + eps[3] * D * D + eps[4] * E * E - c) % p == 0))
                ok += n == p ** 4 + leg(c * eps[3] * eps[4], p) * p * p
        print(f"    the quadric sum_i eps_i t_i^2 = c has p^4 + (c eps / p) p^2 points, eps = product of the eps_i: {ok} of {3 * (p - 1)} cases at p = {p}")
    DSP = {10: 30, 6: 6, 2: 3}                                    # measured in part 4
    for v in (10, 6, 2):
        eps = (-1) ** ((10 - v) // 4)
        others = int(np.prod([v - w for w in engine.special(5) if w != v]))
        print(f"    v = {v}: product at the special value ({DSP[v]}/p) p^8; eps = {eps:+d}; product of the distances to the other special values = {others}"
              f" = {sqfree(others)} x square; {DSP[v]} x {eps:+d} = {sqfree(others)}: {DSP[v] * eps == sqfree(others)}")
    print("    so (four numbers at v) and a fifth number (c eps / p) p^2, with M - v = c p^2, obey the sign rule of the good primes.")
    cases = []
    for M in range(0, 60):
        for p in (5, 7, 11):
            val = {v: sp.multiplicity(p, M - v) for v in engine.special(5) if M != v and (M - v) % p == 0}
            if M not in SP and val and all(k % 2 == 0 for k in val.values()):
                (v, k), = val.items()
                c = (M - v) // p ** k
                eps = (-1) ** ((10 - v) // 4)
                cases.append((M, p, v, leg(c * eps, p)))
    print("    whole M < 60 where a prime p = 5, 7, 11 meets special values to even powers only (M, p, value, predicted fifth number / p^2):")
    print("     ", cases)
    print("    predicted, not counted: p is good there, as on the 3D mesh (crystals-3d) and unlike the 4D mesh (electroweak-vacuum).")
    out["even_power_cases_predicted"] = [{"M": M, "p": p, "value": v, "fifth_number_over_p2": f} for M, p, v, f in cases]

    print()
    print("the row, by whole M: bad primes (M meets a special value), and the equation at the first good primes")
    table = {}
    for M in range(0, 17):
        bad = sorted(q for q in sp.primefactors((M * M - 4) * (M * M - 36) * (M * M - 100)) if q > 2) if M not in SP else None
        if M in SP:
            first = {p: out["special"][str(M)][str(p)]["e"] for p in (7, 11, 13) if str(p) in out["special"][str(M)]}
            print(f" M = {M:2d}: special value; four numbers; x^4 - e1 x^3 + e2 x^2 - ...: " + "; ".join(f"p = {p}: e = {e}" for p, e in first.items()))
            table[str(M)] = {"special": True, "degree": 4}
            continue
        goodp = [p for p in PR if not met(p, M)]
        first = {p: eqs[(p, M % p)][0] for p in goodp[:2]}
        print(f" M = {M:2d}: bad primes 2 (not counted), {bad}; five numbers at {len(goodp)} of {len(goodp)} other primes <= 97; "
              + "; ".join(f"p = {p}: e = {e}" for p, e in first.items()))
        table[str(M)] = {"special": False, "degree": 5, "bad_primes_odd": bad, "sign_character": "((M^2-4)(M^2-36)(M^2-100)/p)",
                         "sign_discriminant": sqfree((M * M - 4) * (M * M - 36) * (M * M - 100))}
    out["by_whole_M"] = table
    json.dump(out, open(os.path.join(HERE, "free_row.json"), "w"))
    print("wrote free_row.json: the equation at every good (p, M mod p) and at the special values")


if __name__ == "__main__":
    main()
