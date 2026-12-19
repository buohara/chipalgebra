"""Background B, all cells (the field), at M = 0: an attempt at the numbers per prime. It fails, and gives a lower bound.

All cells:  (2 tau - 2 s^3 + 21 s)^2 = 27 (16 - s^2),  s = M - u3 - u4.  With v = 2 tau - 2 s^3 + 21 s the base of
the family is the conic v^2 = 27 (16 - s^2) in place of the line of s. The piece a0 at M = 0 is

    sum over the points (s, v) of the conic of  A(tau^2) A(s^2),      tau = s^3 - (21 s - v) / 2,

with A(W) the trace of y^2 = x (x + 16)(x + W) (su3lib.legendre_trace). The mirror (s, v) -> (-s, -v) sends tau
to -tau. With r = v / s the conic is  W = s^2 = 432 / (r^2 + 27), and tau^2 = W (W - 21/2 + r/2)^2. The sum splits:

    plus    sum over r of                         A(tau^2) A(W)
    minus   sum over r of  chi(3 (r^2 + 27))      A(tau^2) A(W)      (and the point r = infinity: W = 0, tau^2 = 108)

Computed from the special fibres (strip_B.py): 16 numbers in the plus piece and 20 in the minus piece. The minus
piece needs no further local terms, so it is the one tried here: sums over p .. p^7 at p = 7 and 13 (p^6),
tested as d numbers of size p^(3/2) for every even d that leaves one sum as a check.

Run from the repository root:  python3 mining/strong-su3/cells_B_attempt.py        (about 1 minute)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from su3lib import legendre_trace  # noqa: E402
from euler_B import accept  # noqa: E402
from route import count  # noqa: E402


def minus_sums(p, K):
    out = []
    for k in range(1, K + 1):
        F = count.Field(p, k)
        q = F.q
        A = legendre_trace(F)
        r = np.arange(q)
        den = F.add(F.mul(r, r), F.num(27))
        ok = den != 0
        W = np.zeros(q, dtype=np.int64)
        W[ok] = F.mul(F.num(432), F.inv(den[ok]))
        inner = F.add(F.sub(W, F.frac("21/2")), F.mul(F.frac("1/2"), r))
        tau2 = F.mul(W, F.mul(inner, inner))
        tw = F.chi[F.mul(F.num(3), den)]
        total = int((tw[ok] * A[tau2[ok]] * A[W[ok]]).sum()) + int(F.chi[F.num(3)]) * int(A[F.num(108)]) * int(A[0])
        out.append(-total)
        del F
    return out


def conic_check(p):
    """plus + minus equals the sum over the points of the conic, at a prime field"""
    F = count.Field(p, 1)
    A = legendre_trace(F)
    direct = 0
    for s in range(p):
        d = 27 * (16 - s * s) % p
        for v in range(p):
            if v * v % p == d:
                tau = (s ** 3 - (21 * s - v) * pow(2, -1, p)) % p
                direct += int(A[tau * tau % p]) * int(A[s * s % p])
    r = np.arange(p)
    den = (r * r + 27) % p
    ok = den != 0
    W = np.zeros(p, dtype=np.int64)
    W[ok] = 432 * np.array([pow(int(x), -1, p) for x in den[ok]]) % p
    inner = (W - 21 * pow(2, -1, p) + r * pow(2, -1, p)) % p
    tau2 = W * inner % p * inner % p
    both = int(((1 + F.chi[3 * den % p])[ok] * A[tau2[ok]] * A[W[ok]]).sum()) + (1 + int(F.chi[3 % p])) * int(A[108 % p]) * int(A[0])
    return direct == both


def main():
    ok = sum(conic_check(p) for p in (7, 13, 17, 19, 23, 29, 31))
    print(f"plus + minus = the sum over the points of the conic: {ok} of 7 primes (7..31)")
    for p, K in ((7, 7), (13, 6)):
        sums = minus_sums(p, K)
        fits = [d for d in range(2, 2 * (K - 1) + 1, 2) if accept(sums, d, p)]
        print(f"p = {p}: sums of the minus piece over p .. p^{K}: {sums}")
        print(f"        even degrees up to {2 * (K - 1)} that fit with roots of size p^(3/2) and reproduce a further sum: "
              f"{fits or 'none'}")
    print("The minus piece of all cells at M = 0 has more than 12 numbers at p = 7 and more than 10 at p = 13 (computed: 20).")
    print("Twenty numbers need sums over p .. p^11; 7^11 = 2.0e9 elements is out of reach of the table-based field.")


if __name__ == "__main__":
    main()
