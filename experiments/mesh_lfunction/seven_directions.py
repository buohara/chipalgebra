"""The free field on a mesh of 7 directions, counted exactly: a test of the rules that tie geometry to the card.

Equation. On a mesh of n directions the second difference is sum_i (X_i + 1/X_i - 2) on every kind of cell
(ga.py). A free field with mass m has a wave where

    u_1 + ... + u_7 = M,      u_i = X_i + 1/X_i,      M = 14 + m^2.

Check of sign and limit: the uniform wave X_i = 1 solves it at M = 14, the field without mass.

The row predicted from the meshes of 2 to 5 directions (NOTES.md, "The geometry of the system against the features
of the card"; the 5D agent wrote the same row before its own count, mining/cga-5d/seven_prediction.py):

    1. seven numbers per prime, each of size p^3, at every M that is not special;
    2. special values M = 14, 10, 6, 2, -2, -6, -10, -14, where every X_i is 1 or -1;
    3. six numbers at a prime where M meets one special value, so the bad primes divide M - 2(7 - 2k);
    4. an orthogonal group: one of the seven numbers is s p^3 with s = 1 or -1;
    5. s = ((M^2 - 196)(M^2 - 100)(M^2 - 36)(M^2 - 4) / p), the character of all special values (5D agent);
    6. at M = 14, six numbers, with bad primes exactly 2, 3, 5 and 7.
    7. behind the seven numbers, eight numbers whose sum squared is T / p^6, with T = d t^2 and the class d fixed by
       which of M^2 - 196, M^2 - 100, M^2 - 36 are squares modulo p (5D agent).

Count. As in free_ladder.py: c(u) is the number of X with X + 1/X = u over a field of q = p^k elements, and
g(b) = -(transform of c)(b). The piece that is new in n directions is

    B_n(M) = (-1 - sum over b != 0 of S_n(g(b)) e(-b M)) / q,    S_0 = 1, S_1 = g, S_(j+1) = g S_j - q S_(j-1).

free_ladder.py and the 5D agent used extended-precision transforms, which lose the last digits once 7 q^4 passes
about 10^19. Here every transform is exact: it is taken modulo four primes l = 1 mod p below 2^30, where a p-th
root of 1 exists, and B is rebuilt from its four remainders. Fields up to 19^7 = 893,871,739 elements are used.

Run:  python3 seven_directions.py count     the counts, kept in seven_directions.json (about 10 minutes, 6 GB)
      python3 seven_directions.py           the tests, from the kept counts (seconds)
"""
import itertools
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
KEPT = os.path.join(HERE, "seven_directions.json")
NMAX = 7
PLAN = {3: 8, 5: 8, 7: 8, 11: 8, 13: 8, 17: 7, 19: 7, 23: 6, 29: 5, 31: 5}      # prime: largest k
SPECIAL = [14 - 4 * j for j in range(8)]


# ---------------------------------------------------------------------------------------------- the exact count

def irreducible(p, k):
    """f_0 .. f_(k-1) of a monic irreducible polynomial x^k + f_(k-1) x^(k-1) + ... + f_0 modulo p"""
    if k == 1:
        return [0]
    x = sp.Symbol("x")
    for rest in itertools.product(range(p), repeat=k - 1):
        for c0 in range(1, p):
            tail = (c0,) + rest[::-1]
            if sp.Poly(x ** k + sum(c * x ** j for j, c in enumerate(tail)), x, modulus=p).is_irreducible:
                return list(tail)


def kernels():
    from numba import njit, prange

    @njit(inline="always")
    def square_index(y, p, k, f, d, prod):
        t = y
        for i in range(k):
            d[i] = t % p
            t //= p
        for i in range(2 * k - 1):
            prod[i] = 0
        for i in range(k):
            di = d[i]
            if di:
                for j in range(k):
                    prod[i + j] += di * d[j]
        for m in range(2 * k - 2, k - 1, -1):
            top = prod[m] % p
            if top:
                for j in range(k):
                    prod[m - k + j] -= top * f[j]
        idx = 0
        for i in range(k - 1, -1, -1):
            idx = idx * p + prod[i] % p
        return idx

    @njit(parallel=True, cache=True)
    def build_c(p, k, f, nch):
        """c(u) = number of X != 0 with X + 1/X = u: 1 + (is u^2 - 4 a square), for every u of the field"""
        q = p ** k
        mark = np.zeros(q, np.uint8)
        for ch in prange(nch):
            d = np.empty(k, np.int64)
            prod = np.empty(2 * k - 1, np.int64)
            for y in range(1 + ch * (q - 1) // nch, 1 + (ch + 1) * (q - 1) // nch):
                mark[square_index(y, p, k, f, d, prod)] = 1
        c = np.empty(q, np.uint8)
        for ch in prange(nch):
            d = np.empty(k, np.int64)
            prod = np.empty(2 * k - 1, np.int64)
            for u in range(ch * q // nch, (ch + 1) * q // nch):
                s = square_index(u, p, k, f, d, prod)
                low = s % p
                w = s - low + (low - 4) % p
                c[u] = 1 if w == 0 else (2 if mark[w] else 0)
        return c

    @njit(parallel=True, cache=True)
    def transform_axis(a, p, stride, W, ell, nch):
        """a(b) -> sum over the digit m of a(.., m, ..) w^(j m), along the axis of the given stride, modulo ell"""
        q = a.shape[0]
        lines = q // p
        block = stride * p
        for ch in prange(nch):
            buf = np.empty(p, np.uint64)
            for L in range(ch * lines // nch, (ch + 1) * lines // nch):
                base = (L // stride) * block + L % stride
                for m in range(p):
                    buf[m] = a[base + m * stride]
                for j in range(p):
                    acc = np.uint64(0)
                    for m in range(p):
                        acc += buf[m] * W[j, m]
                        if m & 7 == 7:
                            acc %= ell
                    a[base + j * stride] = acc % ell
        return a

    @njit(parallel=True, cache=True)
    def plane_sums(a, p, ell, qm, nmax, nch):
        """A[n, t] = sum over b != 0 with lowest digit t of S_n(g(b)) modulo ell, g = -a"""
        q = a.shape[0]
        rows = q // p
        acc = np.zeros((nch, nmax + 1, p), np.uint64)
        mq = ell - qm
        for ch in prange(nch):
            for row in range(ch * rows // nch, (ch + 1) * rows // nch):
                for t in range(p):
                    b = row * p + t
                    if b == 0:
                        continue
                    g = (ell - np.uint64(a[b])) % ell
                    s_prev = np.uint64(1)
                    s = g
                    acc[ch, 1, t] += s
                    for n in range(2, nmax + 1):
                        s_new = (g * s + mq * s_prev) % ell
                        s_prev = s
                        s = s_new
                        acc[ch, n, t] += s
                if row & 1023 == 0:
                    for n in range(1, nmax + 1):
                        for t in range(p):
                            acc[ch, n, t] %= ell
        out = np.zeros((nmax + 1, p), np.uint64)
        for ch in range(nch):
            for n in range(1, nmax + 1):
                for t in range(p):
                    out[n, t] = (out[n, t] + acc[ch, n, t]) % ell
        return out

    return build_c, transform_axis, plane_sums


def moduli(p, how_many=4):
    """primes l = 1 mod p below 2^30, each with an element w of order p"""
    out = []
    ell = (2 ** 30 // (2 * p)) * 2 * p + 1
    while len(out) < how_many:
        ell -= 2 * p
        if ell < 2 ** 30 and sp.isprime(ell):
            g = 2
            while pow(g, (ell - 1) // p, ell) == 1:
                g += 1
            out.append((ell, pow(g, (ell - 1) // p, ell)))
    return out


def pieces(p, k, K, nmax=NMAX):
    """{n: [B_n(M) for M = 0 .. p-1]} over the field of p^k elements, n = 1 .. nmax, exact"""
    build_c, transform_axis, plane_sums = K
    q = p ** k
    nch = 64
    how_many = 4                                               # enough primes l for numbers of size (nmax + 1) q^((nmax-1)/2)
    while 2 ** (29 * how_many) < 4 * (nmax + 1) * q ** (nmax // 2):
        how_many += 1
    c = build_c(p, k, np.array(irreducible(p, k), dtype=np.int64), nch)
    assert int(c.sum(dtype=np.int64)) == q - 1
    rem = []
    for ell, w in moduli(p, how_many):
        W = np.array([[pow(w, j * m, ell) for m in range(p)] for j in range(p)], dtype=np.uint64)
        a = c.astype(np.uint32)
        for axis in range(k):
            transform_axis(a, p, p ** axis, W, np.uint64(ell), nch)
        A = plane_sums(a, p, np.uint64(ell), np.uint64(q % ell), nmax, nch)
        del a
        qinv = pow(q, -1, ell)
        rem.append({n: [(-1 - sum(int(A[n, t]) * pow(w, (-t * M) % p, ell) for t in range(p))) * qinv % ell
                        for M in range(p)] for n in range(1, nmax + 1)})
    ells = [e for e, _ in moduli(p, how_many)]
    out = {}
    for n in range(1, nmax + 1):
        row = []
        for M in range(p):
            value, modulus = sp.ntheory.modular.crt(ells, [r[n][M] for r in rem])
            value = int(value) if value <= modulus // 2 else int(value) - int(modulus)
            assert abs(value) <= (n + 1) * q ** ((n - 1) / 2) + 1, (p, k, n, M, value)   # numbers of size q^((n-1)/2)
            row.append(value)
        out[n] = row
    return out


def count():
    K = kernels()
    kept = json.load(open(KEPT)) if os.path.exists(KEPT) else {}
    jobs = sorted(((p ** k, p, k) for p, kmax in PLAN.items() for k in range(1, kmax + 1)))
    for q, p, k in jobs:
        key = f"{p},{k}"
        if key in kept:
            continue
        t0 = time.time()
        kept[key] = {str(n): v for n, v in pieces(p, k, K).items()}
        json.dump(kept, open(KEPT, "w"))
        print(f"p = {p}, k = {k}: {q} elements, {time.time() - t0:.0f} s", flush=True)


# --------------------------------------------------------------------------------------------------- the tests

def newton(sums):
    """e_1 .. e_r of x^r - e_1 x^(r-1) + e_2 x^(r-2) - ... from the power sums P_1 .. P_r"""
    e = [Fraction(1)]
    for k in range(1, len(sums) + 1):
        e.append(sum((-1) ** (i - 1) * e[k - i] * sums[i - 1] for i in range(1, k + 1)) / k)
    return e[1:]


def power_sums(e, K):
    """P_1 .. P_K of the roots of x^r - e_1 x^(r-1) + ..."""
    r = len(e)
    P = []
    for k in range(1, K + 1):
        s = sum((-1) ** (i - 1) * e[i - 1] * P[k - i - 1] for i in range(1, min(k, r + 1)))
        if k <= r:
            s += (-1) ** (k - 1) * k * e[k - 1]
        P.append(s)
    return P


def sizes(e, p, weight):
    """every root of x^r - e_1 x^(r-1) + ... has size p^(weight/2); factored first, so repeated roots do no harm"""
    x = sp.Symbol("x")
    r = len(e)
    poly = sp.Poly(x ** r + sum((-1) ** (i + 1) * sp.Rational(e[i].numerator, e[i].denominator) * x ** (r - 1 - i)
                                for i in range(r)), x)
    size = sp.Float(p, 40) ** sp.Rational(weight, 2)
    return all(abs(abs(z) - size) < sp.Float(10) ** -15 * size for f, _ in poly.factor_list()[1] for z in f.nroots(n=40))


def free_fit(P, r, p, weight=6):
    """r numbers with nothing assumed: the first r sums fix the equation, the later sums test it.
    Returns (passes, equation); needs at least r + 1 sums."""
    if len(P) < r + 1:
        return None, None
    e = newton(P[:r])
    ok = all(v.denominator == 1 for v in e) and power_sums(e, len(P)) == list(P) and sizes(e, p, weight)
    return ok, e


def mirror_fit(P, r, p, weight=6):
    """r numbers of size p^(weight/2) with a whole equation. Such a set is closed under z -> p^weight / z, so
    e_(r-j) = s p^(weight (r - 2j)/2) e_j with s = 1 or -1. The first r // 2 sums fix e, and the later sums test it.
    Returns the list of (s, equation) that pass, or None where too few sums were counted to test r numbers."""
    h = r // 2
    if len(P) < h + 2:
        return None
    head = newton(P[:h])
    if any(v.denominator != 1 for v in head):
        return []
    found = []
    for s in (1, -1):
        e = [Fraction(1)] + head + [Fraction(0)] * (r - h)
        for j in range(h + 1):
            target = s * Fraction(p) ** (weight * (r - 2 * j) // 2) * e[j]
            if r - j == j and e[j] != target:
                break
            e[r - j] = target
        else:
            if power_sums(e[1:], len(P)) == list(P) and sizes(e[1:], p, weight):
                found.append((s, e[1:]))
    return found


def sqfree(n):
    r = 1
    for q, e in sp.factorint(abs(n)).items():
        if e % 2:
            r *= q
    return r if n > 0 else -r


def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def show(e):
    r = len(e)
    out = f"x^{r}"
    for i, v in enumerate(e):
        v = (-1) ** (i + 1) * int(v)
        deg = r - 1 - i
        out += f" {'-' if v < 0 else '+'} {abs(v)}" + (f" x^{deg}" if deg > 1 else " x" if deg == 1 else "")
    return out


def tests():
    kept = json.load(open(KEPT))
    B = {(int(a), int(b)): {int(n): v for n, v in d.items()} for (a, b), d in ((key.split(","), d) for key, d in kept.items())}
    sums = lambda p, n, M: [B[(p, k)][n][M % p] for k in range(1, PLAN[p] + 1)]
    good = [p for p in PLAN if p > 7]

    # 0. the counts against other counts
    sys.path.insert(0, HERE)
    import free_ladder
    ok = total = 0
    for p in (11, 13):
        for M in range(p):
            total += 1
            ok += free_ladder.from_pieces(p, 7, M, B[(p, 1)]) == free_ladder.brute(p, 7, M)
    print(f"0. direct count N_p(M) on the 7-direction mesh = the count rebuilt from the pieces: {ok} of {total} (p = 11, 13; every M)")
    cache = os.path.join(HERE, "..", "..", "mining", "cga-5d", "cache")
    ok = total = 0
    for p in (11, 13, 17, 19):
        for k in (1, 2, 3, 4):
            path = os.path.join(cache, f"seven_{p}_{k}.json")
            if os.path.exists(path):
                total += 1
                ok += json.load(open(path)) == B[(p, k)][7]
    print(f"   the lists B_7 of the 5D agent (extended precision) = the exact lists: {ok} of {total} lists")

    # 1, 2, 3. seven numbers off the special values, six on them
    print()
    print("1-3. numbers per prime of size p^3: the equation is fixed by the first sums and must give every later sum")
    print("  p   sums   cases off the special values: pass with 5, 6, 7, 8, 9 numbers   cases on them: pass with 6, 7")
    tot = {r: 0 for r in (5, 6, 7, 8, 9)}
    tried = {r: 0 for r in (5, 6, 7, 8, 9)}
    tot_on = on6 = on7 = 0
    factor = {}
    for p in good:
        sp_res = {v % p for v in SPECIAL}
        off = [M for M in range(p) if M not in sp_res]
        on = sorted(sp_res)
        res = {r: 0 for r in (5, 6, 7, 8, 9)}
        for M in off:
            P = sums(p, 7, M)
            for r in res:
                fits = mirror_fit(P, r, p)
                if fits is None:
                    res[r] = None
                    continue
                res[r] += len(fits) > 0
                if r == 7 and len(fits) == 1:
                    factor[(p, M)] = fits[0]
        r6 = r7 = 0
        for M in on:
            P = sums(p, 7, M)
            r6 += len(mirror_fit(P, 6, p)) > 0
            r7 += len(mirror_fit(P, 7, p)) > 0
        for r in res:
            if res[r] is not None:
                tot[r] += res[r]
                tried[r] += len(off)
        tot_on += len(on); on6 += r6; on7 += r7
        print(f" {p:2d}   {PLAN[p]}      {len(off):2d} cases: " + "  ".join(" -" if res[r] is None else f"{res[r]:2d}" for r in res)
              + f"            {len(on)} cases: {r6}, {r7}")
    print(f" all: off the special values {tot[7]} of {tried[7]} cases pass with 7 numbers; with 5, 6, 8, 9 numbers "
          + ", ".join(f"{tot[r]} of {tried[r]}" for r in (5, 6, 8, 9)) + " pass")
    print(f"      on a special value {on6} of {tot_on} cases pass with 6 numbers and {on7} with 7")

    # the same with nothing assumed, where 8 sums were counted
    ok7 = ok6 = total = 0
    for p in (11, 13):
        for M in range(p):
            if M in {v % p for v in SPECIAL}:
                continue
            P = sums(p, 7, M)
            total += 1
            ok7 += bool(free_fit(P, 7, p)[0])
            ok6 += bool(free_fit(P, 6, p)[0])
    print(f"   nothing assumed (7 sums fix 7 numbers, the 8th sum tests them; p = 11, 13): {ok7} of {total} pass with 7 numbers, {ok6} with 6")

    # 4, 5. the orthogonal group and its sign
    sign = root = 0
    for (p, M), (s, e) in factor.items():
        sign += s == leg((M * M - 196) * (M * M - 100) * (M * M - 36) * (M * M - 4), p)
        x = sp.Symbol("x")
        root += sp.Poly(x ** 7 + sum((-1) ** (i + 1) * int(e[i]) * x ** (6 - i) for i in range(7)), x).eval(s * p ** 3) == 0
    print()
    print(f"4. one of the seven numbers is s p^3: {root} of {len(factor)} cases")
    print(f"5. s = ((M^2 - 196)(M^2 - 100)(M^2 - 36)(M^2 - 4) / p): {sign} of {len(factor)} cases")

    # 7. the rotor numbers: the square of the sum of eight hidden numbers
    seen, classes, tested = set(), 0, 0
    for (p, M), (s, e) in factor.items():
        T = p ** 6 + s * p ** 3 * int(e[0]) + int(e[1]) + s * int(e[2]) // p ** 3
        if T:
            tested += 1
            d = sqfree(T)
            seen.add(d)
            classes += d == sqfree(35 ** (leg(M * M - 196, p) < 0) * 5 ** (leg(M * M - 100, p) < 0) * 15 ** (leg(M * M - 36, p) < 0))
    print()
    print("7. with z_i = s (number i) / p^3 on the unit circle, T = p^6 (1 + e_1(z) + e_2(z) + e_3(z)) = p^6 (sum of the 8 rotor numbers)^2")
    print(f"   T = d t^2 with d = 35^[(M^2-196 / p) = -1] 5^[(M^2-100 / p) = -1] 15^[(M^2-36 / p) = -1] up to squares: {classes} of {tested} cases with T != 0")
    print(f"   classes d seen: {sorted(seen)}")

    # 6. the field without mass
    print()
    print("6. M = 14, the field without mass")
    six = 0
    for p in good:
        fits = mirror_fit(sums(p, 7, 14), 6, p)
        six += len(fits) == 1
        for s, e in fits:
            print(f"   p = {p:2d}:  {show(e)}")
    print(f"   six numbers of size p^3 at p = 11 .. 31: {six} of {len(good)} primes")
    ok = tot = 0
    for n, r, cls in ((3, 2, -6), (5, 4, 30), (7, 6, -35)):
        for p in good:
            fits = mirror_fit(sums(p, n, 2 * n)[:6], r, p, n - 1)
            if fits and len(fits) == 1:
                tot += 1
                ok += fits[0][0] == leg(cls, p)
    print(f"   the product of the numbers at M = 2n is s p^((n-1)^2/2) with s = ((-1)^((n-1)/2) n! / p), "
          f"which is (-6/p), (30/p), (-35/p) for n = 3, 5, 7: {ok} of {tot} cases")
    for p in (3, 5, 7):
        P = sums(p, 7, 14)
        passing = [r for r in (3, 4, 5, 6, 7) if mirror_fit(P, r, p)]
        hits = sum(1 for v in SPECIAL if (14 - v) % p == 0)
        print(f"   p = {p}: 14 meets {hits} special values modulo {p}; six numbers of size p^3: {6 in passing}; sums {P[:4]}")

    # examples
    print()
    print("examples at m^2 = 1 (M = 15)")
    for p in (11, 19):
        if (p, 15 % p) in factor:
            s, e = factor[(p, 15 % p)]
            print(f"   p = {p}:  {show(e)} = 0,  s = {s}")
    return factor


if __name__ == "__main__":
    if sys.argv[1:] == ["count"]:
        count()
    else:
        tests()
