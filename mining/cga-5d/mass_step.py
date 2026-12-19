"""Task 2: mass as the fifth step. Fixing the fifth step factor X5 turns the 5D field without mass into a 4D
field of mass M - u5, u5 = X5 + 1/X5.

Source. The 5D equation u1 + u2 + u3 + u4 + u5 = M read at fixed X5 is the 4D equation u1 + u2 + u3 + u4 = M - u5.
Limit: X5 = 1 (a wave that does not vary along the fifth direction) gives the 4D equation at M - 2, which is the
4D field with the same m^2 (M = 10 + m^2 in 5D, M - 2 = 8 + m^2 in 4D).

So over every field of q elements
    (a)  N5(M) = sum over X5 != 0 of N4(M - X5 - 1/X5),
and for the pieces that are new in each dimension (engine.py), with c(u) = number of X5 with X5 + 1/X5 = u,
    (b)  B5(M) = -2 - q B3(M) - sum over u of c(u) B4(M - u).
(b) follows from (a) by the rule S5 = g S4 - q S3 for the sizes of the pieces; it is checked here on its own.
Over the field of p elements (b) reads: the sum of the five numbers of the 5D mesh at M is minus the sum, over
the p - 1 values of the fifth step factor, of the sum of the four numbers of the 4D mesh at mass M - u5, minus
p times the sum of the three numbers of the 3D mesh at M, minus 2.

(c) The 4D masses in the sum include the 4D special values 8, 4, 0, -4, -8. Their pieces are named in
mining/electroweak-vacuum/row.json (6.4.a.a, 12.4.a.a, 8.4.a.a and a number +-p); the same forms are computed here
with PARI and compared with B4.

Run:  python3 mining/cga-5d/mass_step.py      about 1 minute
"""
import numpy as np

import engine
from engine import count


def main():
    print("(a) count in 5D = sum over the fifth step factor of counts in 4D, both by plain enumeration")
    ok = tot = 0
    for p in (5, 7):
        inv = np.array([0] + [pow(v, -1, p) for v in range(1, p)])
        for M in range(p):
            n5 = count.torus_count(lambda a, b, c, d, e: a + b + c + d + e + inv[a] + inv[b] + inv[c] + inv[d] + inv[e] - M, p, 5)
            n4 = sum(count.torus_count(lambda a, b, c, d: a + b + c + d + inv[a] + inv[b] + inv[c] + inv[d] - (M - x5 - int(inv[x5])), p, 4)
                     for x5 in range(1, p))
            tot += 1
            ok += n5 == n4
    print(f"    {ok} of {tot} cases (p = 5, 7; every M)")

    print("(b) B5(M) = -2 - q B3(M) - sum over u of c(u) B4(M - u), over fields of p, p^2, p^3 elements")
    ok = tot = 0
    for p in engine.PRIMES:
        for k in (1, 2, 3):
            if p ** k > 10 ** 6:
                continue
            F = engine.field(p, k)
            B = engine.pieces_all(p, k)
            u = np.arange(F.q)
            masses = range(F.q) if F.q <= 3000 else range(p)          # every M of the field, or every M modulo p
            for M in masses:
                conv = int(np.dot(F.c, B[4][F.sub(np.full(F.q, M), u)]))
                tot += 1
                ok += int(B[5][M]) == -2 - F.q * int(B[3][M]) - conv
    print(f"    {ok} of {tot} cases (p = 3..97; fields of up to 10^6 elements; every M of the field up to 3000 elements, else every M modulo p)")

    print("(c) the 4D pieces at the 4D special values against the forms named by electroweak-vacuum (PARI), p = 5..97")
    import cypari
    pari = cypari.pari
    for M4, level, extra, name in ((8, 6, lambda p: p, "p"), (4, 12, lambda p: p if p % 4 == 1 else -p, "(-1/p) p"), (0, 8, lambda p: p, "p")):
        co = [int(v) for v in pari.mfcoefs(pari.mfeigenbasis(pari(f"mfinit([{level},4],0)"))[0], 100)]
        ps = [p for p in engine.PRIMES if p >= 5]
        hit = sum(engine.pieces(p, 1)[4][M4 % p] == co[p] + extra(p) for p in ps)
        print(f"    B4({M4}) = a_p({level}.4.a.a) + {name}: {hit} of {len(ps)} primes")

    print("worked case, p = 7, M = 0:")
    p, M = 7, 0
    B = engine.pieces(p, 1)
    rows, total = [], 0
    for x5 in range(1, p):
        u5 = (x5 + pow(x5, -1, p)) % p
        m4 = (M - u5) % p
        rows.append((x5, u5, m4, B[4][m4]))
        total += B[4][m4]
    print("    X5, u5, 4D mass M - u5 modulo 7, sum of the 4D numbers there (B4):")
    for r in rows:
        print("     ", r)
    print("    (the masses 1 and 6 are the 4D special values 8 and -8 modulo 7: B4 = a_7(6.4.a.a) + 7 = -16 + 7)")
    print(f"    sum over X5 of B4 = {total};  3D: B3(0) = {B[3][0]};  -2 - 7 * {B[3][0]} - ({total}) = {-2 - 7 * B[3][0] - total};  5D: B5(0) = {B[5][0]}")

    print("special values: the 5D special values are the 4D special values +- 2, the ends u5 = +-2 of the fifth step:")
    s4, s5 = engine.special(4), engine.special(5)
    print(f"    4D: {s4};  +-2: {sorted({v + e for v in s4 for e in (2, -2)}, reverse=True)};  5D: {s5}")

    print("numbers in the sum (b) at a good M: 5 (5D) + 3 (3D, each times p) = 8, all of size p^2;")
    print("    at a 5D special value one 4D special mass sits at an end u5 = +-2 and the 5D piece has 4 numbers (free_row.py, part 4)")


if __name__ == "__main__":
    main()
