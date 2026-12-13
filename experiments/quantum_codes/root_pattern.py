"""Root pattern of each published code: which waves (x, y) on the odd torus kill a, b, both."""
import re
from math import gcd
import numpy as np
from sympy import factorint
from codes_table import all_codes
from check_counts import poly_matrix, odd_part

def parse(s):
    terms = []
    for t in s.replace(" ", "").split("+"):
        i = j = 0
        if t != "1":
            for var, e in re.findall(r"([xy])(?:\^(\d+))?", t):
                e = int(e) if e else 1
                if var == "x": i += e
                else: j += e
        terms.append((i, j))
    return terms

def rank_gf2(M):
    M = M.copy()
    r = 0
    for c in range(M.shape[1]):
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0:
            continue
        p = r + nz[0]
        M[[r, p]] = M[[p, r]]
        mask = M[:, c].astype(bool); mask[r] = False
        M[mask] ^= M[r]
        r += 1
        if r == M.shape[0]:
            break
    return r

def k_brute(a, b, l, m):
    A, B = poly_matrix(a, l, m), poly_matrix(b, l, m)
    return 2 * l * m - rank_gf2(np.hstack([A, B])) - rank_gf2(np.hstack([B.T, A.T]))

# GF(2^r) with a found irreducible polynomial
def pmulmod(x, y, f, r):
    p = 0
    while y:
        if y & 1: p ^= x
        y >>= 1; x <<= 1
        if (x >> r) & 1: x ^= f
    return p

def ppowmod(x, e, f, r):
    p = 1
    while e:
        if e & 1: p = pmulmod(p, x, f, r)
        x = pmulmod(x, x, f, r); e >>= 1
    return p

def pgcd(a, b):
    while b:
        while a and a.bit_length() >= b.bit_length():
            a ^= b << (a.bit_length() - b.bit_length())
        a, b = b, a
    return a

def irreducible(r):
    for f in range((1 << r) | 1, 1 << (r + 1), 2):
        # x^(2^r) = x mod f, and gcd(x^(2^(r/q)) - x, f) = 1
        def frob(k):
            t = 2
            for _ in range(k): t = pmulmod(t, t, f, r)
            return t
        if frob(r) != 2: continue
        if all(pgcd(f, frob(r // q) ^ 2) == 1 for q in factorint(r)): return f
    raise ValueError

def order2(n):
    if n == 1: return 1
    r, t = 1, 2 % n
    while t != 1: t = t * 2 % n; r += 1
    return r

def root_of_unity(n, f, r):
    q = (1 << r) - 1
    for h in range(2, 1 << r):
        w = ppowmod(h, q // n, f, r)
        if all(ppowmod(w, n // p, f, r) != 1 for p in factorint(n)) and ppowmod(w, n, f, r) == 1:
            return w
    raise ValueError

def pattern(a, b, l, m):
    lo, _ = odd_part(l); mo, _ = odd_part(m)
    r = max(1, order2(lo * mo // gcd(lo, mo)) if lo * mo > 1 else 1)
    f = irreducible(r)
    wx = root_of_unity(lo, f, r) if lo > 1 else 1
    wy = root_of_unity(mo, f, r) if mo > 1 else 1
    xs = [ppowmod(wx, i, f, r) for i in range(lo)]
    ys = [ppowmod(wy, j, f, r) for j in range(mo)]
    def ev(terms, i, j):
        v = 0
        for (p, q) in terms:
            v ^= pmulmod(ppowmod(xs[i], p, f, r), ppowmod(ys[j], q, f, r), f, r)
        return v
    za = zb = zab = 0
    shared = []
    for i in range(lo):
        for j in range(mo):
            A0, B0 = ev(a, i, j) == 0, ev(b, i, j) == 0
            za += A0; zb += B0
            if A0 and B0: zab += 1; shared.append((i, j))
    return dict(N=lo * mo, Za=za, Zb=zb, Zab=zab, r=r, shared=shared, lo=lo, mo=mo)

if __name__ == "__main__":
    for c in all_codes():
        a, b = parse(c["a"]), parse(c["b"])
        kb = k_brute(a, b, c["l"], c["m"])
        p = pattern(a, b, c["l"], c["m"])
        print(f'{c["src"]:4s} {c["l"]:>3d}x{c["m"]:<3d} n={c["n"]:<4d} k={c["k"]:<3d} kb={kb:<3d}'
              f'{"" if kb == c["k"] else " K-MISMATCH"} d={c["d"]:<3d}{c["dk"]:5s} '
              f'N={p["N"]:<4d} Za={p["Za"]:<3d} Zb={p["Zb"]:<3d} Zab={p["Zab"]:<3d} r={p["r"]}', flush=True)
