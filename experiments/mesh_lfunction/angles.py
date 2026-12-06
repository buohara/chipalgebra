"""Each prime acts on the solutions as one operation; its trace is the count. Pull out its angles.

Plane (c = 5) and 4D massless: a 2 x 2 action at each prime, a scale-and-turn
    a_p = 2 p^(w/2) cos(theta_p)            (w = 1 plane, w = 3 for the weight-4 form)
W, Z, Higgs: a 4 x 4 action, factor 1 - t T + e T^2 - p^3 t T^3 + p^6 T^4, eigenvalues
    p^(3/2) e^(+-i theta1), p^(3/2) e^(+-i theta2)        (two angles: a turn in 4D)
A turn in 4D splits into a left and a right turn, alpha = (theta1 + theta2)/2, beta = (theta1 - theta2)/2.
Tests: are the angles real (true turns)? Does the 4D turn split into two plane turns that are
themselves whole-number counts:
    product:  the factor is two 2 x 2 factors (t^2 - 4(e - 2p^3) a perfect square)
    left x right: t = A B, A = 2 sqrt(p) cos(alpha), B = 2 p cos(beta), A^2 and B whole numbers.
"""
import math

import cypari

from mesh4d import eta_product
from wzh_lfunction import bad, primes, t

pari = cypari.pari
P = primes(5, 60)

print("A. plane, c = 5: one angle per prime (degrees)")
pari("E=ellinit([1,1,1,-10,-10])")
row = []
for p in P[:12]:
    a = int(pari(f"ellap(E,{p})"))
    row.append(f"{p}:{math.degrees(math.acos(a / (2 * math.sqrt(p)))):.1f}")
print("   " + "  ".join(row))

print("B. 4D massless: one angle per prime (degrees)")
f6 = eta_product([(1, 2), (2, 2), (3, 2), (6, 2)], 60)
print("   " + "  ".join(f"{p}:{math.degrees(math.acos(f6[p] / (2 * p ** 1.5))):.1f}" for p in P[:12]))

print("C. W, Z, Higgs: two angles per prime, and the left and right turns")
for name, M in (("W", 18), ("Z", 21), ("Higgs", 32)):
    good = [p for p in P if p not in bad(M)]
    print(f"   {name} (M = {M})")
    real_all, prod_any, tens = True, [], []
    for p in good[:9]:
        t1, t2 = t(p, 1, M), t(p, 2, M)
        e = (t1 * t1 - t2) // 2
        S = t1 / (2 * p ** 1.5)                      # cos th1 + cos th2
        Pq = (e / p ** 3 - 2) / 4                    # cos th1 cos th2
        disc = S * S - 4 * Pq
        D = t1 * t1 - 4 * (e - 2 * p ** 3)
        prod_any.append(D >= 0 and math.isqrt(D) ** 2 == D)
        if disc < 0:
            real_all = False
            print(f"      p = {p:2d}: t = {t1}, e = {e}: angles not real")
            continue
        c1, c2 = (S + math.sqrt(disc)) / 2, (S - math.sqrt(disc)) / 2
        if max(abs(c1), abs(c2)) > 1 + 1e-12:
            real_all = False
            print(f"      p = {p:2d}: cosines {c1:.4f}, {c2:.4f}: not true turns")
            continue
        th1, th2 = math.acos(max(-1, min(1, c1))), math.acos(max(-1, min(1, c2)))
        al, be = (th1 + th2) / 2, (th1 - th2) / 2
        A2, B = 4 * p * math.cos(al) ** 2, 2 * p * math.cos(be)
        A2s, Bs = 4 * p * math.cos(be) ** 2, 2 * p * math.cos(al)
        tens.append(min(abs(A2 - round(A2)) + abs(B - round(B)), abs(A2s - round(A2s)) + abs(Bs - round(Bs))) < 1e-6)
        print(f"      p = {p:2d}: theta1 {math.degrees(th1):6.1f}  theta2 {math.degrees(th2):6.1f}   left {math.degrees(al):6.1f}  right {math.degrees(be):6.1f}"
              f"   4p cos^2(left) = {A2:9.4f}, 2p cos(right) = {B:9.4f}")
    print(f"      all true turns: {real_all};  splits into two plane turns with whole-number counts: {sum(prod_any)} of {len(prod_any)} primes;  left x right with whole numbers: {sum(tens)} of {len(tens)} primes")
