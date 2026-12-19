"""Fast counts for a field in the SU(2) quarter-turn background on the 4D mesh. Imported by the other scripts.

Equation (block c = 12 or 20 of the real field, see equation.py and FINDINGS.md):

    (M - u1 - u2 - u3 - u4)^2 + u1^2 + u2^2 + u3^2 = c,        u_i = X_i + 1/X_i.

Route (Langlands, Fourier). Put rho = M - u1 - u2 - u3 - u4. The equation becomes the quadric

    Q_c:  u1^2 + u2^2 + u3^2 + rho^2 = c            with   u4 = M - (u1 + u2 + u3 + rho),

and the number of step factors over a point is the product of 1 + chi(u_i^2 - 4), chi the square test. The
mirror symmetries X_i -> 1/X_i split the count into sixteen sums over Q_c, of eight kinds:

    T[j][e](M) = sum over Q_c of chi(u_1^2 - 4) .. chi(u_j^2 - 4) * chi(u4^2 - 4)^e,     j = 0..3,  e = 0, 1
    N(M)       = sum over j of binom(3, j) (T[j][0] + T[j][1](M)).

Each T is found by a Fourier transform over the pair (t, w) = (u1 + u2 + u3 + rho, u1^2 + u2^2 + u3^2 + rho^2):
with H(a, b) = sum_u chi(u^2 - 4) e(-Tr(a u + b u^2)) and G(a, b) the same sum without chi,

    T[j][1](M) = q^-2 sum over a, b of H(a, b)^j G(a, b)^(4 - j) H(a, 0) e(Tr(a M + b c)).

One transform of length q per value of b gives T for every M at once: q^2 log q operations instead of q^4.
Over a field of p^k elements the values b, b^p, b^(p^2), ... give the same row up to a fixed reordering, so
only one b in each such set is transformed (k times less work).

The same code counts the isotropic form (branch constants 8 and 16, see `System`).

Run:  python3 mining/su2-background/su2count.py      (the self-test, a few seconds)
"""
import math
import os
import sys
from fractions import Fraction

import numpy as np
import scipy.fft

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from route import count  # noqa: E402

BINOM = (1, 3, 3, 1)


def primes(a, b):
    return [p for p in range(max(a, 2), b) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


class System:
    """The numbers that fix one whole-number form of the equation.

    weighted (the form of the notes, fourth-direction weight 1/sqrt 2):
        (M - u1 - u2 - u3 - u4)^2 + sum u_a^2 = c,   u = X + 1/X;        kappa = 4, kappa4 = 4, scale = 1
    isotropic (unit rotors, all four directions alike, step factors Y_a = X_a / sqrt 2):
        (2 (M - u4) - v1 - v2 - v3)^2 + sum v_a^2 = c,  v = 2 Y + 1/Y;   kappa = 8, kappa4 = 16, scale = 2
    kappa: v^2 - kappa is the square test for a space step factor. The fourth one enters as x = scale M - t with
    the square test x^2 - kappa4."""

    def __init__(self, kappa=4, kappa4=4, scale=1):
        self.kappa, self.kappa4, self.scale = kappa, kappa4, scale


WEIGHTED = System(4, 4, 1)
ISOTROPIC = System(8, 16, 2)


def trace_table(F):
    x = np.arange(F.q)
    t, y = x.copy(), x.copy()
    for _ in range(1, F.k):
        y = F.pow(y, F.p)
        t = F.add(t, y)
    assert int(t.max()) < F.p
    return t


def pieces(F, cs=(12, 20), system=WEIGHTED, batch=None, dtype=np.complex128):
    """T[c][j][e] for the constants c in cs: e = 0 a whole number, e = 1 an int64 array over M (element numbers,
    so entries 0..p-1 are the whole numbers M modulo p). Also returns the largest distance from a whole number
    met when rounding."""
    p, k, q = F.p, F.k, F.q
    shape = F.shape()
    u = np.arange(q)
    sq = F.mul(u, u)
    tr = trace_table(F)
    roots = np.exp(-2j * np.pi * np.arange(p) / p).astype(dtype)           # e(-x)
    chi_s = F.chi[F.sub(sq, np.full(q, F.num(system.kappa)))].astype(np.float64)
    chi_4 = F.chi[F.sub(sq, np.full(q, F.num(system.kappa4)))].astype(np.float64)
    H4 = scipy.fft.fftn(chi_4.reshape(shape).astype(dtype)).ravel()
    # phases e(-Tr(b u^2)) through logs: u^2 = g^l, b = g^m, phase = phexp[(l + m) mod (q - 1)]
    phexp = roots[tr[F.exp]]
    logsq = F.log[sq].copy()
    zero = sq == 0
    # one b for each set {b, b^p, ...}; weight = size of the set / k
    seen = np.zeros(q, dtype=bool)
    reps, wts = [], []
    for b in range(1, q):
        if seen[b]:
            continue
        orbit, y = [], b
        while not seen[y]:
            seen[y] = True
            orbit.append(y)
            y = int(F.pow(np.array([y]), p)[0])
        reps.append(b)
        wts.append(len(orbit) / k)
    reps, wts = np.array(reps), np.array(wts)
    cph = {c: np.conj(roots[tr[F.mul(reps, np.full(len(reps), F.num(c)))]]) for c in cs}   # e(+Tr(b c))
    acc = {c: [np.zeros(q, dtype=dtype) for _ in range(4)] for c in cs}
    if batch is None:
        batch = max(1, min(256, (1 << 22) // q))
    axes = tuple(range(1, k + 1))
    for start in range(0, len(reps), batch):
        b = reps[start:start + batch]
        ph = phexp[(F.log[b][:, None] + logsq[None, :]) % (q - 1)]
        ph[:, zero] = 1
        G = scipy.fft.fftn(ph.reshape((len(b),) + shape), axes=axes).reshape(len(b), q)
        H = scipy.fft.fftn((ph * chi_s[None, :]).reshape((len(b),) + shape), axes=axes).reshape(len(b), q)
        terms = [G ** 4, H * G ** 3, H ** 2 * G ** 2, H ** 3 * G]
        for c in cs:
            w = (cph[c][start:start + batch] * wts[start:start + batch])[:, None]
            for j in range(4):
                acc[c][j] += (terms[j] * w).sum(axis=0)
    if k > 1:                                                              # add the reordered copies: b -> b^p
        dual = np.zeros(q, dtype=np.int64)
        for i in range(k):
            dual += tr[F.mul(u, np.full(q, p ** i))] * p ** i
        frob = F.pow(u, p)
        perm = np.zeros(q, dtype=np.int64)                                 # perm[dual(a^p)] = dual(a)
        perm[dual[frob]] = dual
        for c in cs:
            for j in range(4):
                tot, cur = acc[c][j].copy(), acc[c][j]
                for _ in range(k - 1):
                    cur = cur[perm]
                    tot += cur
                acc[c][j] = tot
    out, worst = {}, 0.0
    # the factor chi((scale M - t)^2 - kappa4): reorder the result from x = scale M to M
    xs = F.mul(np.full(q, F.num(system.scale)), u)
    for c in cs:
        out[c] = []
        for j in range(4):
            A = acc[c][j]
            e0 = A[0].real / q + (-1) ** j * q ** (3 - j)
            v = scipy.fft.ifftn((A * H4).reshape(shape)).ravel().real / q
            corr = Fraction((-1) ** (j + 1) * q ** 2, q ** j)              # (-1)^(j+1) q^(2-j)
            e1 = v + float(corr)
            worst = max(worst, abs(e0 - round(e0)), float(np.max(np.abs(e1 - np.rint(e1)))),
                        abs(float(A[0].imag)) / q)
            out[c].append((int(round(e0)), np.rint(e1).astype(np.int64)[xs]))
    return out, worst


def total(T, M):
    """N(M) from the pieces of one constant c"""
    return sum(BINOM[j] * (T[j][0] + int(T[j][1][M])) for j in range(4))


# ---------------------------------------------------------------- plain enumeration, for checks only
def brute_pieces(F, M, c, system=WEIGHTED):
    """the eight sums by enumeration of (u1, u2, u3) and the square roots rho: q^3 operations"""
    q = F.q
    u = np.arange(q)
    sq = F.mul(u, u)
    chi_s = F.chi[F.sub(sq, np.full(q, F.num(system.kappa)))]
    chi_4 = F.chi[F.sub(sq, np.full(q, F.num(system.kappa4)))]
    U1, U2, U3 = (a.ravel() for a in np.meshgrid(u, u, u, indexing="ij"))
    s = F.add(F.add(U1, U2), U3)
    r = F.add(F.add(sq[U1], sq[U2]), sq[U3])
    rem = F.sub(np.full(len(r), F.num(c)), r)
    T = [[0, 0] for _ in range(4)]
    Mx = F.mul(np.array([F.num(system.scale)]), np.array([M]))[0]
    for sign in (1, -1):
        ok = (F.chi[rem] == 1) if sign == -1 else (F.chi[rem] >= 0)
        rho = F.sqrt(rem)
        if sign == -1:
            rho = F.neg(rho)
        x = F.sub(np.full(len(s), Mx), F.add(s, rho))
        w4 = chi_4[x]
        ws = [np.ones(len(s), dtype=np.int64), chi_s[U1], chi_s[U1] * chi_s[U2], chi_s[U1] * chi_s[U2] * chi_s[U3]]
        for j in range(4):
            T[j][0] += int(ws[j][ok].sum())
            T[j][1] += int((ws[j] * w4)[ok].sum())
    return T


def brute_weighted(p, M, c):
    """the count over (X1..X4) modulo p by plain enumeration (route.count.torus_count)"""
    inv = np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int64)

    def f(x1, x2, x3, x4):
        u1, u2, u3, u4 = ((x + inv[x]) % p for x in (x1, x2, x3, x4))
        return (M - u1 - u2 - u3 - u4) ** 2 + u1 * u1 + u2 * u2 + u3 * u3 - c
    return count.torus_count(f, p, 4)


def brute_isotropic(p, M, c):
    """the isotropic form over (Y1, Y2, Y3, X4) modulo p"""
    inv = np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int64)

    def f(y1, y2, y3, x4):
        v1, v2, v3 = ((2 * y + inv[y]) % p for y in (y1, y2, y3))
        u4 = (x4 + inv[x4]) % p
        return (2 * (M - u4) - v1 - v2 - v3) ** 2 + v1 * v1 + v2 * v2 + v3 * v3 - c
    return count.torus_count(f, p, 4)


NOTES_N = {5: 49, 7: 119, 11: 1143, 13: 1249, 17: 3505, 19: 5403, 23: 9855, 29: 21841, 31: 27599}

if __name__ == "__main__":
    import time
    t0 = time.time()
    print("fast route against plain enumeration (route.count.torus_count), weighted form")
    for p in (5, 7, 11):
        F = count.Field(p)
        T, worst = pieces(F)
        for c in (12, 20):
            for M in (8, 3):
                fast, slow = total(T[c], M % p), brute_weighted(p, M, c)
                print(f"   p = {p}, c = {c}, M = {M}: fast {fast}, enumeration {slow}, equal {fast == slow}")
        assert worst < 1e-6, worst
    print("the eight sums one by one against enumeration over the quadric, fields of p and p^2 elements")
    for p, k in ((5, 1), (7, 1), (5, 2), (7, 2), (3, 3)):
        F = count.Field(p, k)
        T, worst = pieces(F)
        Ti, _ = pieces(F, cs=(24, 40), system=ISOTROPIC)
        ok = True
        for c in (12, 20):
            for M in (8 % p, 1, p + 2 if k > 1 else 2):
                B = brute_pieces(F, M, c)
                ok &= all(T[c][j][0] == B[j][0] and int(T[c][j][1][M]) == B[j][1] for j in range(4))
        for c in (24, 40):
            for M in (8 % p, p + 2 if k > 1 else 2):
                B = brute_pieces(F, M, c, ISOTROPIC)
                ok &= all(Ti[c][j][0] == B[j][0] and int(Ti[c][j][1][M]) == B[j][1] for j in range(4))
        print(f"   q = {p}^{k}: all eight sums agree for c = 12, 20 (weighted) and 24, 40 (isotropic): {ok};"
              f" rounding {worst:.1e}")
    print("isotropic form against plain enumeration")
    for p in (5, 7):
        Ti, _ = pieces(count.Field(p), cs=(24, 40), system=ISOTROPIC)
        for c in (24, 40):
            fast, slow = total(Ti[c], 8 % p), brute_isotropic(p, 8, c)
            print(f"   p = {p}, c = {c}, M = 8: fast {fast}, enumeration {slow}, equal {fast == slow}")
    print("against the counts in NOTES.md (M = 8, c = 12)")
    got = {}
    for p in NOTES_N:
        T, worst = pieces(count.Field(p), cs=(12,))
        got[p] = total(T[12], 8 % p)
    print("   ", got, " all equal:", got == NOTES_N)
    print(f"({time.time() - t0:.0f} s)")
