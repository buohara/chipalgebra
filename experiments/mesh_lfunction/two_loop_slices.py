"""The two-loop count of two_loop_count.py cut into slices, one for each wave Z of the photon.

    T_p = sum over photon waves Z of n(Z),      n(Z) = number of electron waves X with X and X/Z both allowed.

A slice is the electron in one fixed wave of A, to second order in e. Electron: u0 - u1 - u2 - u3 = -5 (m^2 = 1);
photon: w0 - w1 - w2 - w3 = -4; u = x + 1/x, w = z + 1/z.

A. The slices add up to T_p.
B. Photon along one space direction, Z = (z, z, 1, 1). The difference of the two electron equations factors,
       (x0 - x1)(x0 x1 + z) = 0,
   so the slice is two parts (minus their overlap):
       plane part   x1 = x0:       x0 free and u2 + u3 = 5: the plane with mass, the same for every z
       3D part      x0 x1 = -z:    L (s + 1/s) + u2 + u3 = 5,  L = y + 1/y, y^2 = z, s = x0 / y
   At z = -1, L = 0 and the slice is the plane curve alone.
C. The 3D part counted over p, p^2, ..., p^K elements (z a whole number modulo p). Tested form:
       count = q^2 + N q + 5 + (sum of the k-th powers of four numbers of size p),    q = p^k,
   N a small whole number that may differ for odd and even k. The four numbers come in pairs r, p^2/r, so two
   counts fix them and the remaining K - 2 counts are the test.
D. General photon waves (no step factor equal to 1): how much (n(Z) - p^2)/p varies from wave to wave.

Usage: python3 two_loop_slices.py [--more]      (about a minute; --more adds p = 17, 19 to C)
"""
import itertools
import random
import sys

import numpy as np

SIG = (1, -1, -1, -1)
CE, CPH = -5, -4


def engine(p):
    """count(Z) = n(Z), by a convolution over the pairs (x + 1/x, x/z + z/x) of the four directions"""
    inv = np.array([0] + [pow(x, -1, p) for x in range(1, p)])
    x = np.arange(1, p)
    u = (x + inv[x]) % p
    FT = {}
    for z in range(1, p):
        v = (x * inv[z] + z * inv[x]) % p
        for s in (1, -1):
            W = np.zeros((p, p))
            np.add.at(W, ((s * u) % p, (s * v) % p), 1)
            FT[z, s] = np.fft.fft2(W)

    def count(Z):
        F = FT[Z[0], 1] * FT[Z[1], -1] * FT[Z[2], -1] * FT[Z[3], -1]
        return int(round(np.fft.ifft2(F).real[CE % p, CE % p]))
    return count, [int(a) for a in inv]


def photon_waves(p, inv):
    """one wave of each kind (the count is the same for z -> 1/z and for permuted space directions), with how many"""
    w = [(z + inv[z]) % p for z in range(p)]
    kinds = {}
    for Z in itertools.product(range(1, p), repeat=4):
        if sum(s * w[z] for s, z in zip(SIG, Z)) % p == CPH % p:
            key = (w[Z[0]], tuple(sorted(w[z] for z in Z[1:])))
            kinds.setdefault(key, [Z, 0])[1] += 1
    return list(kinds.values())


def plane(p):
    """A2[r] = number of (x2, x3) with u2 + u3 = r"""
    g = np.zeros(p)
    for x in range(1, p):
        g[(x + pow(x, -1, p)) % p] += 1
    F = np.fft.fft(g)
    return np.rint(np.fft.ifft(F * F).real).astype(np.int64)


def axis_parts(p, z, A2, inv):
    a, b = (1 + inv[z]) % p, (1 + z) % p
    plane_part = (p - 1) * int(A2[5 % p])
    part_3d = sum(int(A2[(5 + a * x + b * inv[x]) % p]) for x in range(1, p))
    overlap = sum(1 for x in range(1, p) if (x * x + z) % p == 0) * int(A2[5 % p])
    return plane_part, part_3d, overlap


def factor(n):
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    return out + ([n] if n > 1 else [])


def matpow(M, e, p):
    R = np.eye(len(M), dtype=np.int64)
    while e:
        if e & 1:
            R = R @ M % p
        M, e = M @ M % p, e >> 1
    return R


def field(p, k):
    """digits (q - 1, k) of the powers of a generator of the number system with q = p^k elements"""
    q, rng = p ** k, random.Random(1)
    if k == 1:
        g = next(g for g in range(2, p) if all(pow(g, (p - 1) // r, p) != 1 for r in factor(p - 1)))
        out = np.ones(p - 1, dtype=np.int64)
        for i in range(1, p - 1):
            out[i] = out[i - 1] * g % p
        return out[:, None]
    I = np.eye(k, dtype=np.int64)
    while True:
        f = [rng.randrange(p) for _ in range(k)]                    # x^k = -(f0 + f1 x + ...)
        X = np.zeros((k, k), dtype=np.int64)
        for j in range(k - 1):
            X[j + 1, j] = 1
        X[:, k - 1] = [(-c) % p for c in f]
        G, P = np.zeros((k, k), dtype=np.int64), I.copy()
        for j in range(k):
            G, P = (G + rng.randrange(p) * P) % p, P @ X % p
        if not np.array_equal(matpow(G, q - 1, p), I) or any(np.array_equal(matpow(G, (q - 1) // r, p), I) for r in factor(q - 1)):
            continue
        seq = np.zeros((q - 1, k), dtype=np.int64)
        seq[0, 0] = 1
        n, Gp = 1, G.copy()
        while n < q - 1:
            m = min(n, q - 1 - n)
            seq[n:n + m] = seq[:m] @ Gp.T % p
            n, Gp = n + m, Gp @ Gp % p
        return seq


def counts_3d(p, K, zs):
    """the 3D part of the axis slice for each z, over p, p^2, ..., p^K elements"""
    out = {z: [] for z in zs}
    for k in range(1, K + 1):
        q, seq = p ** k, field(p, k)
        n = q - 1
        inv = seq[(-np.arange(n)) % n]
        pw = p ** np.arange(k)
        g = np.bincount(((seq + inv) % p) @ pw, minlength=q).astype(np.float64).reshape((p,) * k)
        F = np.fft.fftn(g)
        A2 = np.rint(np.fft.ifftn(F * F).real).astype(np.int64).ravel()
        for z in zs:
            r = ((1 + pow(z, -1, p)) * seq + (1 + z) * inv) % p
            r[:, 0] = (r[:, 0] + 5) % p
            out[z].append(int(A2[r @ pw].sum()))
    return out


def four_numbers(p, B, nmax=6):
    """all (N_odd, N_even, t, e) with B_k = q^2 + N q + 5 + P_k, P_k the power sums of the roots of
    x^4 - t x^3 + e x^2 - p^2 t x + p^4; the first two counts fix t and e, the others must agree exactly"""
    K, out = len(B), []
    for No in range(-nmax, nmax + 1):
        for Ne in range(-nmax, nmax + 1):
            P = [None] + [B[k - 1] - p ** (2 * k) - (No if k % 2 else Ne) * p ** k - 5 for k in range(1, K + 1)]
            t = P[1]
            if (t * t - P[2]) % 2:
                continue
            e = (t * t - P[2]) // 2
            e3, e4 = p * p * t, p ** 4
            pred = [None, t, P[2], t * P[2] - e * t + 3 * e3]
            pred.append(t * pred[3] - e * pred[2] + e3 * t - 4 * e4)
            for k in range(5, K + 1):
                pred.append(t * pred[k - 1] - e * pred[k - 2] + e3 * pred[k - 3] - e4 * pred[k - 4])
            r = np.roots([1, -t, e, -e3, e4])
            if pred[1:K + 1] == P[1:] and np.allclose(abs(r), p, rtol=1e-6):
                out.append((No, Ne, t, e, int(sum(min(abs(x - p), abs(x + p)) > 1e-6 * p for x in r))))
    return out


if __name__ == "__main__":
    known = {7: 4180, 11: 107872, 13: 203441}
    print("A. the slices add up to the three-line count")
    for p in (7, 11, 13):
        count, inv = engine(p)
        tot = sum(m * count(Z) for Z, m in photon_waves(p, inv))
        print(f"   p = {p}: sum over photon waves {tot},  T_p {known[p]},  equal: {tot == known[p]}")

    print("B. photon along one space direction, Z = (z, z, 1, 1)")
    for p in (7, 11, 13, 17, 19):
        count, inv = engine(p)
        A2 = plane(p)
        parts = {z: axis_parts(p, z, A2, inv) for z in range(2, p)}
        two = all(count((z, z, 1, 1)) == a + b - c for z, (a, b, c) in parts.items())
        form = True
        for y in range(2, p - 1):                                   # z = y^2: the 3D part as L (s + 1/s) + u2 + u3 = 5
            z, L = y * y % p, (y + inv[y]) % p
            if z != 1:
                form &= parts[z][1] == sum(int(A2[(5 - L * (s + inv[s])) % p]) for s in range(1, p))
        print(f"   p = {p}: plane part + 3D part - overlap = slice for every z: {two};  3D part = L (s + 1/s) + u2 + u3 = 5: {form};"
              f"  z = -1: slice {count((p - 1, p - 1, 1, 1))} = 2 (p - 2) x plane count {2 * (p - 2) * int(A2[5 % p])}")

    print("C. the 3D part: q^2 + N q + 5 + power sums of four numbers of size p")
    for p, K in ((7, 7), (11, 6)) + (((17, 5), (19, 5)) if "--more" in sys.argv else ()):
        zs = list(range(2, p - 1))
        res = counts_3d(p, K, zs)
        fits = {z: four_numbers(p, res[z]) for z in zs}
        new = [min(f[4] for f in fits[z]) for z in zs if fits[z]]
        print(f"   p = {p}, counts over p .. p^{K}: {sum(bool(fits[z]) for z in zs)} of {len(zs)} slices fit;"
              f"  of the four numbers, not equal to +-p: {sorted(set(new))} (slices: {[new.count(v) for v in sorted(set(new))]})")
        z = zs[0]
        print(f"      z = {z}: counts {res[z][:4]} ..., (N odd, N even, t, e, numbers not +-p) = {fits[z]}")

    print("D. general photon waves (no step factor equal to 1): (n(Z) - p^2) / p")
    for p in (17, 23, 31):
        count, inv = engine(p)
        vals = np.array([((count(Z) - p * p) / p, m) for Z, m in photon_waves(p, inv) if 1 not in Z])
        mean = np.average(vals[:, 0], weights=vals[:, 1])
        spread = np.sqrt(np.average((vals[:, 0] - mean) ** 2, weights=vals[:, 1]))
        inside = np.average(abs(vals[:, 0] - mean) < 4, weights=vals[:, 1])
        print(f"   p = {p}: {len(vals)} kinds of wave; mean {mean:.2f}, spread {spread:.2f}; within 4 of the mean: {100 * inside:.1f}%")
