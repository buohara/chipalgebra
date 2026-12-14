"""The one-line counts of the two-loop diagram (two_loop_count.py), split into a polynomial in p and the numbers
that vary from prime to prime. One time direction, signature (+, -, -, -).

Changing the sign of the step factor along time turns each line's equation into u1 + u2 + u3 + u4 = M:
    photon line     u0 - u1 - u2 - u3 + 4 = 0          M = 4
    electron line   u0 - u1 - u2 - u3 + 4 = -m^2 = -1  M = 5

A. Photon line. M = 4 is a special value of the family (M^2 = 16), like the Euclidean M = 8. Found:
       N_p = p^3 - 4 p^2 + 4 p - 7 - a_p(g) - 4 chi(p) p,
   chi(p) = +1 or -1 as x^2 + 1 = 0 has or has not a solution modulo p, g the weight-4 form of level 12
   (found by search). Three of the four chi(p) p come from the plane equation u + v = 4, one from the 4D piece.
B. Electron line. M = 5 is a general value: four numbers per prime, by the law of wzh_lfunction.py,
       N_q = q^3 - 4 q^2 + 4 q - 7 - t_q - 3 q a_q(E_5),     E_5 the plane curve u + v = 5,
   t_q the power sums of the four roots of 1 - t_p T + e_p T^2 - p^3 t_p T^3 + p^6 T^4.
   Good primes: not 2, 3, 5, 13.
C. A value for the photon line. Its closed loop is the average over all waves of 1/(4 + u0 - u1 - u2 - u3), with
   the waves that satisfy the equation passed on one side. Found: the real part equals (3/pi^2) L(g, 2).
   (Euclidean, M = 8: (3/pi^2) L(f, 2) with f of level 6, mesh4d.py.) The imaginary part is not matched.

Needs cypari (PARI) for A and C.
"""
from fractions import Fraction

import numpy as np

from mesh4d import T, primes
from two_loop_count import indicator
from wzh_lfunction import sums, t


def chi4(p):
    return 1 if p % 4 == 1 else -1


def closed_loop(M, dps=30):
    """average of 1/(M - u1 - u2 - u3 - u4) over all waves, M taken just above the real axis; two planes at a time"""
    import mpmath as mp
    mp.mp.dps = dps
    tiny = mp.mpf(10) ** (5 - dps)

    def plane(E):                                    # average of 1/(E - u - v)
        z = mp.mpc(E, tiny)
        return 2 / (mp.pi * z) * mp.ellipk(16 / z ** 2)

    cuts = sorted(x for x in {-4, 0, 4, M - 4, M, M + 4} if -4 <= x <= 4)
    return mp.quad(lambda a: -plane(a).imag / mp.pi * plane(M - a), cuts)


def find_form(target, levels, chars):
    """weight-4 newforms with whole-number coefficients whose a_p equal target[p] - c chi(p) p at every prime given"""
    import cypari
    pari = cypari.pari
    out = []
    top = max(target) + 1
    for N in levels:
        pari(f"mf = mfinit([{N},4],0); B = mfeigenbasis(mf); F = mffields(mf)")
        for i in range(1, int(pari("#B")) + 1):
            if int(pari(f"poldegree(F[{i}])")) != 1:
                continue
            co = [int(x) for x in pari(f"mfcoefs(B[{i}], {top})")]
            for name, ch in chars.items():
                for c0 in (0, 1, -1):
                    for c in (1, -1):
                        if all(co[p] == target[p] - (c0 + c * ch(p)) * p for p in target if N % p):
                            out.append((N, i, name, c0, c, co[1:14]))
    return out


if __name__ == "__main__":
    ps = primes(5, 60)
    print("A. photon line, M = 4")
    R, ok_count, ok_plane = {}, True, True
    for p in ps:
        T4, S2 = T(p, 4, 4), T(p, 4, 2)
        N = p ** 3 - 4 * p ** 2 + 6 * p - 4 + T4
        if p <= 31:
            ok_count &= N == int(indicator(p, 0).sum())
        ok_plane &= S2 == -1 - chi4(p)
        R[p] = -T4 - 3 + 3 * p * S2
    print(f"   count from the law = count of two_loop_count.py (p up to 31): {ok_count};  plane piece = -1 - chi(p): {ok_plane}")
    print("   what is left after the polynomial and the plane piece, R_p:", [R[p] for p in ps])
    chars = {"1": lambda p: 1, "chi(-4)": chi4, "chi(8)": lambda p: 1 if p % 8 in (1, 7) else -1,
             "chi(-8)": lambda p: 1 if p % 8 in (1, 3) else -1, "chi(-3)": lambda p: 1 if p % 3 == 1 else -1,
             "chi(12)": lambda p: 1 if p % 12 in (1, 11) else -1}
    levels = [N for N in range(2, 200) if all(N % q for q in primes(5, 200))]
    found = find_form(R, levels, chars)
    for N, i, name, c0, c, co in found:
        print(f"   R_p = a_p(g) + ({c0}) p + ({c}) {name} p,  g = weight-4 form number {i} of level {N}, a_1.. = {co}")
    if found:
        N, i = found[0][:2]
        import cypari
        co = [int(x) for x in cypari.pari(f"mfcoefs(mfeigenbasis(mfinit([{N},4],0))[{i}], {max(ps)})")]
        law = all(p ** 3 - 4 * p ** 2 + 4 * p - 7 - co[p] - 4 * chi4(p) * p == p ** 3 - 4 * p ** 2 + 6 * p - 4 + T(p, 4, 4) for p in ps)
        print(f"   N_p = p^3 - 4 p^2 + 4 p - 7 - a_p(g) - 4 chi(p) p at every prime 5 to {max(ps)}: {law}")
        for p in (5, 7, 11, 13):
            ts = [t(p, k, 4) for k in range(1, 5)]
            r = np.roots([1, -co[p], p ** 3])
            ok = all(abs((np.sum(r ** k) + (chi4(p) * p) ** k).real - ts[k - 1]) < 1e-6 * p ** (1.5 * k) for k in range(1, 5))
            print(f"   p = {p}: counts over p, p^2, p^3, p^4 fit the factor (1 - a_p T + p^3 T^2)(1 - chi(p) p T), a_p = {co[p]}: {ok}")
    if not found:
        print("   no weight-4 form of level 2^a 3^b below 200 fits")

    if found:
        import cypari
        import mpmath as mp
        pari = cypari.pari
        pari.default("realprecision", 40)
        pari(f"mf = mfinit([{N},4],0); L = lfunmf(mf, mfeigenbasis(mf)[{i}])")
        loop8, loop4 = closed_loop(8), closed_loop(4)
        L2 = mp.mpf(str(pari("lfun(L,2)")).replace(" E", "e"))
        print("C. the photon line's closed loop, one time direction")
        print(f"   check of the integral at M = 8: {mp.nstr(loop8.real, 15)} (mesh4d.py: 0.15493339023106)")
        print(f"   real part {mp.nstr(loop4.real, 20)};  (3/pi^2) L(g,2) = {mp.nstr(3 * L2 / mp.pi ** 2, 20)};  difference {mp.nstr(loop4.real - 3 * L2 / mp.pi ** 2, 3)}")
        print(f"   imaginary part {mp.nstr(loop4.imag, 20)} (not matched)")

    print("B. electron line, M = 5 (good primes: not 2, 3, 5, 13)")
    print("    p      t_p        e_p   a_p(E_5)   four roots of size p^(3/2)   count from the law   counts over p^3")
    for p in [q for q in primes(7, 44) if q != 13]:
        t1, t2 = t(p, 1, 5), t(p, 2, 5)
        e2 = Fraction(t1 * t1 - t2, 2)
        poly = [1, -t1, e2, -p ** 3 * t1, p ** 6]
        r = np.roots([float(x) for x in poly])
        size = e2.denominator == 1 and bool(np.allclose(abs(r), p ** 1.5))
        aE = -1 - sums(p, 1, 5)[0]
        law = p ** 3 - 4 * p ** 2 + 4 * p - 7 - t1 - 3 * p * aE
        same = (law == int(indicator(p, -1).sum())) if p <= 31 else "-"
        k3 = (abs(np.sum(r ** 3).real - t(p, 3, 5)) < 1e-6 * p ** 4.5) if p <= 19 else "-"
        print(f"   {p:3d} {t1:8d} {int(e2):10d} {aE:8d} {str(size):>18s} {str(same):>26s} {str(k3):>18s}")
