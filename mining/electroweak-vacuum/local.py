"""The special values M = 0, 4, 8 and the factors at the bad primes. Writes local.json.

Run time: about 3 seconds.

A prime p >= 5 divides at most one of M, M^2 - 16, M^2 - 64, and the count over a field of characteristic p depends
on M modulo p only. So the factor at a bad prime p of any M is read from the count at the special value that M
meets modulo p: 0, 4 or 8 (M and -M have equal counts: X -> -X). The counts over p, p^2, p^3 (and p^4 for p <= 19)
give the factor by Newton's rule with no assumption on its form. At M = 0 the plane curve u + v = 0 breaks into two
lines, the term 3 q a_q of the split is then 3q(1 - q), and the count shows one extra number p^2 that comes
from that term and is left out of the factor.
The three two-number pieces are then compared with the modular forms of weight 4 and levels 8, 12, 6.
p = 3: 4 = -8 and 8 = -4 modulo 3, so two special values meet. p = 2: counts over 2^k elements, k <= 16.
"""
import json
import os
import sys
from fractions import Fraction

import cypari

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ewcount as ew  # noqa: E402

pari = cypari.pari


def newton(ps):
    """elementary symmetric functions e_0 .. e_n from the power sums p_1 .. p_n"""
    e = [Fraction(1)]
    for k in range(1, len(ps) + 1):
        e.append(sum((-1) ** (i - 1) * e[k - i] * ps[i - 1] for i in range(1, k + 1)) / k)
    return e


def factor_from_sums(ps):
    """[1, c1, c2, ...] of prod (1 - x_i T) from power sums; None when a coefficient is not whole"""
    e = newton(ps)
    c = [(-1) ** i * e[i] for i in range(len(e))]
    if any(x.denominator != 1 for x in c):
        return None
    c = [int(x) for x in c]
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return c


def polmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


if __name__ == "__main__":
    forms = {0: ("8.4.a.a", 8), 4: ("12.4.a.a", 12), 8: ("6.4.a.a", 6)}
    coef = {}
    for M0, (label, level) in forms.items():
        pari(f"mf=mfinit([{level},4],0); f=mfeigenbasis(mf)[1]")
        assert int(pari("#mfeigenbasis(mf)")) == 1
        coef[M0] = [int(x) for x in pari("mfcoefs(f,60)")]             # a_0 .. a_60
    chi4 = lambda p: 1 if p % 4 == 1 else -1
    out = {"special": {}, "two": {}}
    passes = {0: [0, 0], 4: [0, 0], 8: [0, 0]}
    extra = [0, 0]
    print("factors at the special values, from counts over p, p^2, p^3 (p^4 for p <= 19)")
    for p in ew.primes(5, 60):
        K = 4 if p <= 19 else 3
        sums = ew.power_sums(p, [0, 4, 8], K)
        row = {}
        for M0 in (0, 4, 8):
            if M0 == 0:
                # degree 4 here (with the extra number p^2), so K = 3 does not fix it by Newton alone: use the
                # first two sums for the pair (a, the number eps p) and the third as the check
                s = [sums[0][k] - p ** (2 * (k + 1)) for k in range(K)]         # take the number p^2 away
            else:
                s = sums[M0]
            c = factor_from_sums(s[:3])
            assert c is not None and len(c) == 4, (p, M0, c)
            if K == 4:                                                             # the fourth count is not used above
                e = newton(s[:3])
                p4 = e[1] * s[2] - e[2] * s[1] + e[3] * s[0]
                extra[1] += 1
                extra[0] += p4 == s[3]
            a = coef[M0][p]
            eps = 1 if M0 != 4 else chi4(p)
            want = polmul([1, -eps * p], [1, -a, p ** 3])
            passes[M0][1] += 1
            passes[M0][0] += c == want
            row[M0] = c
        out["special"][p] = row
        print(f"   p = {p:2d}:  M = 0: {row[0]}   M = 4: {row[4]}   M = 8: {row[8]}")
    print(f"fourth count predicted by the factor (p <= 19): {extra[0]} of {extra[1]}")
    for M0, (label, level) in forms.items():
        eps = "+1" if M0 != 4 else "(-1/p)"
        print(f"M = {M0}: factor = (1 - {eps} p T)(1 - a_p T + p^3 T^2) with a_p of the weight-4 form of level {level}"
              f" ({label}): {passes[M0][0]} of {passes[M0][1]} primes 5 <= p <= 59")
    out["forms"] = {str(M0): {"label": label, "passes": passes[M0]} for M0, (label, level) in forms.items()}

    print("p = 3: counts over 3^k elements, k <= 8")
    sums = ew.power_sums(3, [0, 1, 2], 8)
    s0 = [sums[0][k] - 9 ** (k + 1) for k in range(8)]
    three = {"0": factor_from_sums(s0), "1": factor_from_sums(sums[1]), "2": factor_from_sums(sums[2])}
    print("   M = 0 mod 3:", three["0"], "  M = 1 mod 3:", three["1"], "  M = 2 mod 3:", three["2"])
    out["three"] = three

    print("p = 2: counts over 2^k elements, k <= 16")
    t = {0: [], 1: []}
    for k in range(1, 17):
        c = ew.counts2(k)
        q = 1 << k
        for m in (0, 1):
            N4, N2 = c[m]
            t[m].append(q ** 3 - 4 * q ** 2 + 4 * q - 7 - 3 * q * (q - 3 - N2) - N4)
    two_odd = factor_from_sums(t[1])
    print("   M odd: the factor from 16 counts is", two_odd, "(degree 4: 2 is a good prime); roots of size",
          [round(abs(complex(r)), 6) for r in pari(f"polroots(Pol({two_odd}))")], "against 2^1.5 =", round(2 ** 1.5, 6))
    print("   M even: t over 2^k elements =", t[0][:6], "... = 4^k in", sum(t[0][k] == 4 ** (k + 1) for k in range(16)),
          "of 16: the count leaves no number for the factor at 2")
    out["two"] = {"odd": two_odd, "even_t_is_4^k": all(t[0][k] == 4 ** (k + 1) for k in range(16))}
    json.dump(out, open(os.path.join(HERE, "local.json"), "w"), indent=1)

    # the three forms in the LMFDB
    try:
        from route import identify
        for M0, (label, level) in forms.items():
            rows = identify.newforms(4, level)
            if rows is None:
                print("   LMFDB not reached")
                break
            hit = [r["label"] for r in rows if r["traces"][:60] == coef[M0][1:61]]
            print(f"   LMFDB weight 4, level {level}: {[r['label'] for r in rows]}; coefficients 1..60 equal those used here: {hit}")
    except Exception as err:
        print("   LMFDB lookup failed:", err)
