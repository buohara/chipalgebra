"""A two-loop diagram counted modulo primes: an electron loop with one photon across it, on the 4D mesh with one
time direction (signature +, -, -, -).

Three lines, so three equations, in the step factors X and X' of the two electron lines (u_i = X_i + 1/X_i):

    electron      E(X)     = u0 - u1 - u2 - u3 + 4 + m^2 = 0          (energy^2 = mass^2 + momentum^2; consistency.py)
    electron      E(X')    = 0
    photon        Ph(X/X') = u0 - u1 - u2 - u3 + 4 = 0  at X/X'       (what one line gives up, the photon carries)

T_p = number of (X, X') modulo p satisfying all three. N_E, N_Ph = the counts for one line alone.

A. T_p by two routes: pairs of electron solutions listed one by one (small p), and a correlation over the mesh
   of p - 1 sites per side (all p).
B. Modulo p the count is the diagram itself, drawn on that mesh with every line cut off at p steps:
       T_p = N_E^2 N_Ph - sum over sites c != 0 of g_E(c) g_E(-c) g_Ph(c)      (mod p),
   g(c) = sum over paths of fewer than p steps from 0 to c, a path of j steps counting 1/M'^j.
"""
import sys
import numpy as np

SIG = (1, -1, -1, -1)


def primes(lo, hi):
    return [p for p in range(lo, hi + 1) if all(p % q for q in range(2, int(p ** 0.5) + 1))]


def generator(p):
    for g in range(2, p):
        if len({pow(g, k, p) for k in range(p - 1)}) == p - 1:
            return g


def indicator(p, const):
    """[sum_i sig_i u(a_i) + 4 - const = 0 mod p] over the mesh of p - 1 sites per side, X_i = g^(a_i)."""
    g, n = generator(p), p - 1
    u = np.array([(pow(g, a, p) + pow(g, -a, p)) % p for a in range(n)], dtype=np.int64)
    tot = sum(s * u.reshape([-1 if j == i else 1 for j in range(4)]) for i, s in enumerate(SIG))
    return (tot + 4 - const) % p == 0


def triple_by_pairs(indE, indPh):
    n = indE.shape[0]
    sol = np.argwhere(indE)
    tot = 0
    for a in sol:
        d = (a - sol) % n
        tot += int(indPh[d[:, 0], d[:, 1], d[:, 2], d[:, 3]].sum())
    return tot


def triple_by_correlation(indE, indPh):
    F = np.fft.rfftn(indE.astype(np.float64))
    corr = np.fft.irfftn(F * np.conj(F), s=indE.shape)
    err = np.abs(corr - np.round(corr)).max()
    return int(np.round(corr)[indPh].sum()), err


def line(p, const):
    """g(c) modulo p for the line M' - S, M' = 4 - const, S = -u0 + u1 + u2 + u3 as steps on the periodic mesh."""
    n, Mp = p - 1, (4 - const) % p
    inv = pow(Mp, -1, p)
    v = np.zeros((n,) * 4, dtype=np.int64); v[0, 0, 0, 0] = 1
    acc, w = v.copy(), 1
    for _ in range(1, p):
        v = sum(-s * (np.roll(v, 1, i) + np.roll(v, -1, i)) for i, s in enumerate(SIG)) % p
        w = w * inv % p
        acc = (acc + w * v) % p
    return acc


if __name__ == "__main__":
    m2 = 1
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 43
    print("electron m^2 = 1; photon without mass; signature (+, -, -, -)")
    print("   p      N_E     N_Ph              T_p   pairs  T_p mod p   N_E^2 N_Ph - sum g g g (mod p)   T_p (p-1)^4 / (N_E^2 N_Ph)")
    rows = []
    for p in primes(5, top):
        indE, indPh = indicator(p, -m2), indicator(p, 0)
        NE, NPh = int(indE.sum()), int(indPh.sum())
        T, err = triple_by_correlation(indE, indPh)
        assert err < 1e-3, err
        chk = "same" if p <= 13 and triple_by_pairs(indE, indPh) == T else ("DIFFER" if p <= 13 else "-")
        if p <= 31 and (4 + m2) % p:                       # the paths need 1/M', M' = 4 + m^2 for the electron
            gE, gPh = line(p, -m2), line(p, 0)
            gEm = gE[tuple(np.ix_(*[(-np.arange(p - 1)) % (p - 1)] * 4))]
            ggg = int((gE * gEm % p * gPh % p).sum() % p)
            ggg0 = int(gE[0, 0, 0, 0] ** 2 * gPh[0, 0, 0, 0] % p)
            assert (1 - int(gE[0, 0, 0, 0])) % p == NE % p and (1 - int(gPh[0, 0, 0, 0])) % p == NPh % p
            rhs = str((NE * NE * NPh - (ggg - ggg0)) % p)
        else:
            rhs = "-"
        rows.append((p, NE, NPh, T))
        print(f"{p:4d} {NE:8d} {NPh:8d} {T:16d} {chk:>7s} {T % p:10d} {rhs:>24s} {T * (p - 1) ** 4 / (NE * NE * NPh):32.6f}")
