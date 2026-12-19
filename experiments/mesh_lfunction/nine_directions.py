"""The free field on a mesh of 9 directions: the row was written before any count, and is counted here.

Equation. As on every mesh (ga.py): u_1 + ... + u_9 = M, u_i = X_i + 1/X_i, M = 18 + m^2. The uniform wave
X_i = 1 solves it at M = 18, the field without mass.

The row, as written in NOTES.md on 19 December 2026 (commit 5230515) from the meshes of 3, 5 and 7 directions:

    1. special values M = 18, 14, 10, 6, 2, -2, -6, -10, -14, -18;
    2. nine numbers of size p^4 at every other M, and eight on a special value;
    3. one of the nine is s p^4, with s = ((M^2 - 324)(M^2 - 196)(M^2 - 100)(M^2 - 36)(M^2 - 4) / p);
    4. sixteen rotor numbers behind the nine: the square of their sum has the class d = product of 70, 70, 70, 30, 5
       over the pairs v = 18, 14, 10, 6, 2 with M^2 - v^2 not a square modulo p (9!, 8!, 2! 7!, 3! 6!, 4! 5! up to
       squares, the orders of the symmetry groups of the corners);
    5. at M = 18, eight numbers with product (70/p) p^32, and bad primes 2, 3, 5, 7.

Count. The exact counter of seven_directions.py, with pieces up to n = 9 and five primes l where the numbers need
them. The sums fix the equation of the numbers through the mirror symmetry z -> p^8 / z: four sums fix nine
numbers, the fifth fixes the sign s, and every later sum is a test.

Run:  python3 nine_directions.py count     the counts, kept in nine_directions.json (about 20 minutes, 6 GB)
      python3 nine_directions.py           the tests, from the kept counts (seconds)
"""
import json
import os
import sys
import time

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import seven_directions as sd  # noqa: E402

KEPT = os.path.join(HERE, "nine_directions.json")
PLAN = {3: 6, 5: 6, 7: 6, 11: 8, 13: 8, 17: 7, 19: 7, 23: 6, 29: 6, 31: 6}        # prime: largest k
SPECIAL = [18 - 4 * j for j in range(10)]
CLASS = {18: 70, 14: 70, 10: 70, 6: 30, 2: 5}


def count():
    K = sd.kernels()
    kept = json.load(open(KEPT)) if os.path.exists(KEPT) else {}
    for q, p, k in sorted((p ** k, p, k) for p, kmax in PLAN.items() for k in range(1, kmax + 1)):
        key = f"{p},{k}"
        if key in kept:
            continue
        t0 = time.time()
        kept[key] = {str(n): v for n, v in sd.pieces(p, k, K, nmax=9).items()}
        json.dump(kept, open(KEPT, "w"))
        print(f"p = {p}, k = {k}: {q} elements, {time.time() - t0:.0f} s", flush=True)


def tests():
    load = lambda path: {tuple(map(int, key.split(","))): {int(n): v for n, v in d.items()} for key, d in json.load(open(path)).items()}
    B = load(KEPT)
    sums = lambda p, M: [B[(p, k)][9][M % p] for k in range(1, PLAN[p] + 1)]
    good = [p for p in PLAN if p > 9]

    # 0. the counts against other counts
    import free_ladder
    ok = total = 0
    for p in (11, 13):
        for M in range(p):
            total += 1
            ok += free_ladder.from_pieces(p, 9, M, B[(p, 1)]) == free_ladder.brute(p, 9, M)
    print(f"0. direct count N_p(M) on the 9-direction mesh = the count rebuilt from the pieces: {ok} of {total} (p = 11, 13; every M)")
    seven = load(sd.KEPT)
    both = [key for key in B if key in seven]
    print(f"   the lists B_7 of this run = the lists of seven_directions.json: {sum(B[key][7] == seven[key][7] for key in both)} of {len(both)} fields")

    # 1, 2. nine numbers off the special values, eight on them
    print()
    print("1-2. numbers per prime of size p^4: the equation is fixed by the first sums and must give every later sum")
    print("  p   sums   cases off the special values: pass with 7, 8, 9, 10, 11 numbers   cases on them: pass with 8, 9")
    rs = (7, 8, 9, 10, 11)
    tot = {r: 0 for r in rs}
    tried = {r: 0 for r in rs}
    tot_on = on8 = on9 = 0
    factor = {}
    for p in good:
        sp_res = {v % p for v in SPECIAL}
        off = [M for M in range(p) if M not in sp_res]
        res = {r: 0 for r in rs}
        for M in off:
            P = sums(p, M)
            for r in rs:
                fits = sd.mirror_fit(P, r, p, 8)
                if fits is None:
                    res[r] = None
                    continue
                res[r] += len(fits) > 0
                if r == 9 and len(fits) == 1:
                    factor[(p, M)] = fits[0]
        r8 = sum(len(sd.mirror_fit(sums(p, M), 8, p, 8)) > 0 for M in sp_res)
        r9 = sum(len(sd.mirror_fit(sums(p, M), 9, p, 8)) > 0 for M in sp_res)
        for r in rs:
            if res[r] is not None:
                tot[r] += res[r]
                tried[r] += len(off)
        tot_on += len(sp_res); on8 += r8; on9 += r9
        print(f" {p:2d}   {PLAN[p]}      {len(off):2d} cases: " + "  ".join(" -" if res[r] is None else f"{res[r]:2d}" for r in rs)
              + f"            {len(sp_res)} cases: {r8}, {r9}")
    print(f" all: off the special values {tot[9]} of {tried[9]} cases pass with 9 numbers; with 7, 8, 10, 11 numbers "
          + ", ".join(f"{tot[r]} of {tried[r]}" for r in (7, 8, 10, 11)) + " pass")
    print(f"      on a special value {on8} of {tot_on} cases pass with 8 numbers and {on9} with 9")

    # 3. the real number and its sign
    x = sp.Symbol("x")
    sign = root = 0
    for (p, M), (s, e) in factor.items():
        prod = 1
        for v in CLASS:
            prod *= M * M - v * v
        sign += s == sd.leg(prod, p)
        root += sp.Poly(x ** 9 + sum((-1) ** (i + 1) * int(e[i]) * x ** (8 - i) for i in range(9)), x).eval(s * p ** 4) == 0
    print()
    print(f"3. one of the nine numbers is s p^4: {root} of {len(factor)} cases")
    print(f"   s = ((M^2 - 324)(M^2 - 196)(M^2 - 100)(M^2 - 36)(M^2 - 4) / p): {sign} of {len(factor)} cases")

    # 4. the rotor numbers
    seen, classes, tested = set(), 0, 0
    for (p, M), (s, e) in factor.items():
        T = p ** 16 + s * p ** 12 * int(e[0]) + p ** 8 * int(e[1]) + s * p ** 4 * int(e[2]) + int(e[3])
        if T:
            tested += 1
            d = sd.sqfree(T)
            seen.add(d)
            want = 1
            for v, c in CLASS.items():
                if sd.leg(M * M - v * v, p) < 0:
                    want *= c
            classes += d == sd.sqfree(want)
    print()
    print("4. with z_i = s (number i) / p^4, T = p^16 (1 + e_1(z) + e_2(z) + e_3(z) + e_4(z)) = p^16 (sum of the 16 rotor numbers)^2")
    print(f"   T = d t^2 with d = 70^[..324..] 70^[..196..] 70^[..100..] 30^[..36..] 5^[..4..] up to squares: {classes} of {tested} cases with T != 0")
    print(f"   classes d seen: {sorted(seen)}")

    # 5. the field without mass
    print()
    print("5. M = 18, the field without mass")
    eight = sgn = 0
    for p in good:
        fits = sd.mirror_fit(sums(p, 18), 8, p, 8)
        if len(fits) == 1:
            eight += 1
            sgn += fits[0][0] == sd.leg(70, p)
            if p in (11, 13):
                print(f"   p = {p}:  {sd.show(fits[0][1])}")
    print(f"   eight numbers of size p^4 at p = 11 .. 31: {eight} of {len(good)} primes;  product (70/p) p^32: {sgn} of {eight}")
    for p in (3, 5, 7):
        fits = sd.mirror_fit(sums(p, 18), 8, p, 8)
        print(f"   p = {p}: 18 meets {sum(1 for v in SPECIAL if (18 - v) % p == 0)} special values modulo {p}; eight numbers of size p^4: {len(fits) > 0}")

    print()
    print("example at m = 2 (M = 22)")
    s, e = factor[(13, 22 % 13)]
    print(f"   p = 13:  {sd.show(e)} = 0,  s = {s}")


if __name__ == "__main__":
    if sys.argv[1:] == ["count"]:
        count()
    else:
        tests()
