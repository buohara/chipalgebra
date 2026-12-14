"""The two-loop count T_p of two_loop_count.py with everything built from fewer lines taken away.

One direction of the mesh contributes a point (u, u', w): u and u' for the two electron lines, w for the photon,
    u = X + 1/X,   u' = X' + 1/X',   w = X/X' + X'/X,      always on the cubic  u^2 + u'^2 + w^2 - u u' w = 4.
T_p = number of ways to choose one such point in each of the four directions with the three signed sums equal to
the three constants (m^2 - 4, m^2 - 4, -4). This is a convolution over p^3 entries, so large p is cheap.

The leftover. Regard the count as a function of the three constants. Take away every part that depends on only
one or two of them (those are counts with one or two of the three equations, i.e. fewer lines):
    leftover = T - (pairs)/p + (singles)/p^2 - (total)/p^3.
What remains depends on all three lines at once.

A. T_p by this route against two_loop_count.py; the leftover for the whole count.
B. The same for the part of the count the diagram's integrand can see: each point of the cubic counted once
   (unchanged when X and X' are both inverted in one direction).
C. Is the leftover built from the one-line numbers of one_line_counts.py? Fit on the first primes, test on the rest.

Usage: python3 two_loop_split.py [largest prime, default 200]     (about a minute; needs cypari for C)
"""
import sys

import numpy as np

from wzh_lfunction import primes, sums, t


def tables(p):
    """W[u, u', w] = number of (X, X') modulo p giving that point; S = 1 on the points of the cubic"""
    n = p - 1
    g0 = next(g for g in range(2, p) if len({pow(g, e, p) for e in range(n)}) == n)
    x = np.array([pow(g0, e, p) for e in range(n)], dtype=np.int64)
    u = (x + x[(-np.arange(n)) % n]) % p
    i, j = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    W = np.zeros((p, p, p))
    np.add.at(W, (u[i], u[j], u[(i - j) % n]), 1)
    a = np.arange(p)
    U, V, Wv = np.meshgrid(a, a, a, indexing="ij")
    S = ((U * U + V * V + Wv * Wv - U * V * Wv - 4) % p == 0).astype(np.float64)
    return W, S


def conv4_at(arr, target):
    """(arr(+) * arr(-) * arr(-) * arr(-))[target]: one direction with sign +, three with sign -"""
    F = np.fft.fftn(arr)
    A = np.rint(np.fft.ifftn(F * np.conj(F)).real).astype(np.int64)
    B = np.rint(np.fft.ifftn(np.conj(F) ** 2).real).astype(np.int64)
    for ax in range(arr.ndim):
        B = np.roll(np.flip(B, axis=ax), 1, axis=ax)
    B = np.roll(B, shift=target, axis=tuple(range(arr.ndim)))
    return int((A * B).sum())


def split(table, p, c):
    """T, and p^3 x leftover (a whole number)"""
    T = conv4_at(table, list(c))
    rest = -int(round(table.sum())) ** 4
    for keep in ((0, 1), (0, 2), (1, 2)):
        rest -= p ** 2 * conv4_at(table.sum(axis=tuple(set(range(3)) - set(keep))), [c[k] for k in keep])
    for keep in (0, 1, 2):
        rest += p * conv4_at(table.sum(axis=tuple(set(range(3)) - {keep})), [c[keep]])
    return T, p ** 3 * T + rest


if __name__ == "__main__":
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    known = {13: 205728, 17: 976208, 19: 1497444, 23: 4553172, 29: 15874756, 31: 22718680, 37: 54978972,
             41: 93985860, 43: 122316508}
    ps = primes(13, top + 1)
    print("A, B.  leftover / p^3 for the whole count and for the cubic's points counted once")
    print("    p              T_p   whole   once   p a square modulo 7")
    data, same = [], True
    for p in ps:
        c = ((1 - 4) % p, (1 - 4) % p, (-4) % p)
        W, S = tables(p)
        T, C = split(W, p, c)
        _, CS = split(S, p, c)
        same &= known.get(p, T) == T
        sq7 = pow(p, 3, 7) == 1
        data.append((p, C / p ** 3, CS / p ** 3, 1 if sq7 else -1))
        print(f"   {p:3d} {T:16d} {C / p ** 6:7.2f} {CS / p ** 6:6.2f}   {'yes' if sq7 else 'no'}")
    print(f"   T_p equal to two_loop_count.py for p up to 43: {same}")

    print("C.  the leftover against the one-line numbers: fit on the first half of the primes, test on the second")
    import cypari
    co = [int(x) for x in cypari.pari(f"mfcoefs(mfeigenbasis(mfinit([12,4],0))[1], {top})")]
    P = np.array([d[0] for d in data], float)
    c7 = np.array([d[3] for d in data], float)
    tt = np.array([t(p, 1, 3) for p in ps], float)
    aa = np.array([co[p] for p in ps], float)
    EE = np.array([-1 - sums(p, 1, 3)[0] for p in ps], float)
    half = len(ps) // 2
    for name, col in (("whole count", 1), ("cubic's points counted once", 2)):
        D = np.array([d[col] for d in data])
        for label, cols in (("p^3, p^2 with and without the square-modulo-7 sign", [P ** 3, P ** 3 * c7, P ** 2, P ** 2 * c7]),
                            ("the same plus p t_p, p a_p(g), p^2 a_p(E_3)", [P ** 3, P ** 3 * c7, P ** 2, P ** 2 * c7, P * tt, P * aa, P ** 2 * EE])):
            X = np.array(cols).T
            w = P ** -2.5
            coef, *_ = np.linalg.lstsq(X[:half] * w[:half, None], D[:half] * w[:half], rcond=None)
            res = (D - X @ coef) * w
            print(f"   {name}; {label}: p^3 coefficients {coef[0]:.2f}, {coef[1]:.2f};"
                  f" what is left / p^2.5: rms {np.sqrt((res[:half] ** 2).mean()):.1f} on the fitted primes,"
                  f" {np.sqrt((res[half:] ** 2).mean()):.1f} on the later ones, largest {abs(res[half:]).max():.1f}")
