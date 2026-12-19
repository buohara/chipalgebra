"""The bridge test: constants of n independent elements of SU(2) against the constants of the mesh of n directions.

    python3 group_average.py [digits]      100 digits by default, about 15 seconds

Where the equation comes from. An element U of SU(2) has eigenvalues e^(ik) and e^(-ik), and tr U = 2 cos k. The
average over the group of a function of the trace is the average over k of that function times 2 sin^2 k. The free
field has the same k with the weight 1. Two checks of the weight: the average of 1 is 1, and the average of
(tr U)^2 is 1. With 1/(M - sum) written as the integral of exp(-M t) exp(t sum) over t > 0,

    average of 1/(M - tr U_1 - ... - tr U_n)  =  integral over t > 0 of exp(-M t) (I_1(2t)/t)^n,

because the average of exp(t tr U) is I_0(2t) - I_2(2t) = I_1(2t)/t. The free field has I_0(2t) in its place.
Sign: the average is positive. Limits: I_1(2t)/t is 1 at t = 0, and for n = 1 the integral is (M - sqrt(M^2 - 4))/2,
which part 0 checks.

Prediction. The weight 2 sin^2 k = (4 - u^2)/2 is a polynomial in u = 2 cos k, so the average over the group is a
sum of averages over the mesh with polynomials on top. At the massless point M = 2n these lie in the span of the
constants of the mesh: 1 and 1/pi for n = 2; 1, W and 1/(pi^2 W) for n = 3, W the constant of the 3D mesh; and
1, Z0, Z1 and 1/pi^2 for n = 4.
"""
import sys

import mpmath as mp

mp.mp.dps = int(sys.argv[1]) if len(sys.argv) > 1 else 100
pi = mp.pi


def sI(nu, x):                          # exp(-x) I_nu(x)
    if x < 40 + 3 * mp.mp.dps:
        return mp.besseli(nu, x) * mp.exp(-x)
    s = term = mp.mpf(1)
    k = 0
    while abs(term) > mp.mpf(10) ** (-mp.mp.dps - 5):
        k += 1
        term *= -(4 * nu * nu - (2 * k - 1) ** 2) / (k * 8 * x)
        s += term
    return s / mp.sqrt(2 * pi * x)


def tail(g):                            # integral over t > 0 for a tail in whole powers of 1/t, through t = 1/x
    return mp.quad(g, [0, 0.25, 1]) + mp.quad(lambda x: g(1 / x) / x ** 2, [0, 0.01, 0.1, 1])


def tail2(g):                           # the same for a tail in half-whole powers, through t = 1/x^2
    return mp.quad(g, [0, 0.25, 1]) + mp.quad(lambda x: 2 * g(1 / x ** 2) / x ** 3, [0, 0.01, 0.1, 1])


def relation(name, nums, bound=10 ** 9):
    names, vals = zip(*nums)
    r = mp.pslq(list(vals), maxcoeff=bound, maxsteps=10 ** 6, tol=mp.mpf(10) ** (-mp.mp.dps + 12))
    if r is None:
        print(f"   {name}: no relation with whole numbers up to {bound}", flush=True)
        return None
    res = sum(a * v for a, v in zip(r, vals))
    print(f"   {name}: " + " ".join(f"{a:+d}·[{n}]" for a, n in zip(r, names) if a)
          + f" = 0   (residue {mp.nstr(res, 3)})", flush=True)
    return dict(zip(names, r))


def g(n):
    return lambda t: (sI(1, 2 * t) / t) ** n


print(f"0. One element: the integral against (M - sqrt(M^2 - 4))/2 at M = 3, {mp.mp.dps} digits")
one = mp.quad(lambda t: mp.exp(-t) * sI(1, 2 * t) / t, [0, 0.5, 2, 8, 30, mp.inf])
print(f"   difference {mp.nstr(one - (3 - mp.sqrt(5)) / 2, 3)}")

print("1. Two elements at M = 4, against the mesh of 2 directions")
H2 = tail(g(2))
print(f"   average = {mp.nstr(H2, 30)}")
relation("H2", [("H2", H2), ("1", mp.mpf(1)), ("1/pi", 1 / pi), ("1/pi^2", 1 / pi ** 2)])

print("2. Three elements at M = 6, against the mesh of 3 directions")
H3 = tail2(g(3))
W = tail2(lambda t: sI(0, 2 * t) ** 3)
print(f"   average = {mp.nstr(H3, 30)},  W = {mp.nstr(W, 30)}")
relation("H3", [("H3", H3), ("1", mp.mpf(1)), ("W", W), ("1/(pi^2 W)", 1 / (pi ** 2 * W))])

print("3. Four elements at M = 8, against the mesh of 4 directions")
H4 = tail(g(4))
Z0 = tail(lambda t: sI(0, 2 * t) ** 4)
Z1 = tail(lambda t: (sI(0, 2 * t) - sI(1, 2 * t)) ** 2 * sI(0, 2 * t) ** 2)
print(f"   average = {mp.nstr(H4, 30)}")
print(f"   Z0 = {mp.nstr(Z0, 30)},  Z1 = {mp.nstr(Z1, 30)}")
relation("H4", [("H4", H4), ("1", mp.mpf(1)), ("Z0", Z0), ("Z1", Z1), ("1/pi^2", 1 / pi ** 2)])
relation("H4 without Z1", [("H4", H4), ("1", mp.mpf(1)), ("Z0", Z0), ("1/pi^2", 1 / pi ** 2)])
relation("H4 without Z0", [("H4", H4), ("1", mp.mpf(1)), ("Z1", Z1), ("1/pi^2", 1 / pi ** 2)])
relation("H4 without 1/pi^2", [("H4", H4), ("1", mp.mpf(1)), ("Z0", Z0), ("Z1", Z1)])

print("4. The four mesh integrals behind the average: A_j = average over the mesh of u_1^2 ... u_j^2 / (8 - sum)")
Q = lambda t: 2 * sI(0, 2 * t) + 2 * sI(2, 2 * t)          # the average of u^2 exp(t u) over one direction
A = [tail(lambda t, j=j: Q(t) ** j * sI(0, 2 * t) ** (4 - j)) for j in range(5)]
print(f"   H4 - (16 A_0 - 16 A_1 + 6 A_2 - A_3 + A_4/16) = {mp.nstr(H4 - (16 * A[0] - 16 * A[1] + 6 * A[2] - A[3] + A[4] / 16), 3)}")
for j in range(1, 5):
    relation(f"A_{j}", [(f"A_{j}", A[j]), ("1", mp.mpf(1)), ("Z0", Z0), ("Z1", Z1), ("1/pi^2", 1 / pi ** 2)])
