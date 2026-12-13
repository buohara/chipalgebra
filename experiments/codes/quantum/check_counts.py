"""Reliable qubits on a periodic grid: brute-force rank vs counting shared solutions mod 2.

A check pattern is a pair of polynomials a(x, y), b(x, y) over GF(2) (x = one step right, y = one step up),
on an l x m torus (x^l = 1, y^m = 1). Qubits: two per grid point; checks: H_X = [A | B], H_Z = [B^T | A^T].

  brute force : k = n - rank H_X - rank H_Z            (mod 2)
  counting    : k = 2 * (shared solutions of a = b = 0 with x^l = 1, y^m = 1, counted with multiplicity)

Solutions live in GF(2^r). Write l = 2^s l', m = 2^t m' with l', m' odd. Then x^l - 1 = (x^l' - 1)^(2^s), so
x runs over the l'-th roots of unity, each repeated 2^s times; likewise y. The multiplicity of a shared
solution (z, w) is the size of the small ring GF(2^r)[u, v] / (u^(2^s), v^(2^t), a(z+u, w+v), b(z+u, w+v)).
"""
import numpy as np

# ---------- GF(2) brute force ----------

def shift_matrix(n, k):
    return np.roll(np.eye(n, dtype=np.uint8), k, axis=1)

def poly_matrix(terms, l, m):
    """terms: list of (i, j) meaning x^i y^j; matrix acting on functions on the l x m torus."""
    M = np.zeros((l * m, l * m), dtype=np.uint8)
    for i, j in terms:
        M ^= np.kron(shift_matrix(l, i), shift_matrix(m, j))
    return M

def rank_gf2(M):
    M = M.copy() % 2
    r = 0
    rows, cols = M.shape
    for c in range(cols):
        p = next((i for i in range(r, rows) if M[i, c]), None)
        if p is None:
            continue
        M[[r, p]] = M[[p, r]]
        for i in range(rows):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        r += 1
        if r == rows:
            break
    return r

def k_bruteforce(a, b, l, m):
    A, B = poly_matrix(a, l, m), poly_matrix(b, l, m)
    HX = np.hstack([A, B])
    HZ = np.hstack([B.T, A.T])
    return 2 * l * m - rank_gf2(HX) - rank_gf2(HZ)

# ---------- GF(2^r) arithmetic ----------

IRRED = {1: 0b11, 2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101, 6: 0b1000011,
         8: 0b100011011, 10: 0b10000001001, 12: 0b1000001010011}

class GF:
    def __init__(self, r):
        self.r, self.q, self.mod = r, 1 << r, IRRED[r]
    def mul(self, x, y):
        p = 0
        while y:
            if y & 1:
                p ^= x
            y >>= 1
            x <<= 1
            if x >> self.r:
                x ^= self.mod
        return p
    def pow(self, x, e):
        p = 1
        while e:
            if e & 1:
                p = self.mul(p, x)
            x = self.mul(x, x)
            e >>= 1
        return p
    def inv(self, x):
        return self.pow(x, self.q - 2)

def rank_gf(F, rows):
    rows = [list(r) for r in rows]
    rank, ncol = 0, len(rows[0]) if rows else 0
    for c in range(ncol):
        p = next((i for i in range(rank, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[rank], rows[p] = rows[p], rows[rank]
        iv = F.inv(rows[rank][c])
        rows[rank] = [F.mul(iv, v) for v in rows[rank]]
        for i in range(len(rows)):
            if i != rank and rows[i][c]:
                f = rows[i][c]
                rows[i] = [v ^ F.mul(f, w) for v, w in zip(rows[i], rows[rank])]
        rank += 1
    return rank

# ---------- counting ----------

def odd_part(n):
    s = 0
    while n % 2 == 0:
        n //= 2
        s += 1
    return n, s

def binom_mod2(n, k):
    return (k & ~n) == 0

def shifted(F, terms, z, w, S, T):
    """Coefficients of a(z+u, w+v) truncated to u^i v^j, i < S, j < T (S, T powers of 2)."""
    c = {}
    for i, j in terms:
        for di in range(min(i, S - 1) + 1):
            if not binom_mod2(i, di):
                continue
            for dj in range(min(j, T - 1) + 1):
                if not binom_mod2(j, dj):
                    continue
                coef = F.mul(F.pow(z, i - di), F.pow(w, j - dj))
                c[(di, dj)] = c.get((di, dj), 0) ^ coef
    return c

def local_mult(F, a, b, z, w, S, T):
    mons = [(i, j) for i in range(S) for j in range(T)]
    idx = {mn: n for n, mn in enumerate(mons)}
    rows = []
    for g in (shifted(F, a, z, w, S, T), shifted(F, b, z, w, S, T)):
        for (p, q) in mons:
            row = [0] * len(mons)
            for (i, j), cf in g.items():
                if i + p < S and j + q < T:
                    row[idx[(i + p, j + q)]] ^= cf
            rows.append(row)
    return len(mons) - rank_gf(F, rows)

def k_counting(a, b, l, m):
    lo, s = odd_part(l)
    mo, t = odd_part(m)
    r = 1
    while (2 ** r - 1) % lo or (2 ** r - 1) % mo:
        r += 1
    F = GF(r)
    xs = [z for z in range(1, F.q) if F.pow(z, lo) == 1]
    ys = [w for w in range(1, F.q) if F.pow(w, mo) == 1]
    def ev(terms, z, w):
        v = 0
        for i, j in terms:
            v ^= F.mul(F.pow(z, i), F.pow(w, j))
        return v
    sols = [(z, w) for z in xs for w in ys if ev(a, z, w) == 0 and ev(b, z, w) == 0]
    mults = [local_mult(F, a, b, z, w, 2 ** s, 2 ** t) for z, w in sols]
    return 2 * sum(mults), len(sols), mults, r

# ---------- the two checks ----------

CODES = {
    "toric (1+x, 1+y)": ([(0, 0), (1, 0)], [(0, 0), (0, 1)]),
    "IBM (x^3+y+y^2, y^3+x+x^2)": ([(3, 0), (0, 1), (0, 2)], [(0, 3), (1, 0), (2, 0)]),
}

if __name__ == "__main__":
    print(f"{'code':30s} {'l x m':>7s} {'n':>5s} {'k brute':>8s} {'k count':>8s} {'shared sol.':>11s} {'mult.':>12s} {'field':>7s}")
    for name, (a, b) in CODES.items():
        sizes = [(6, 6), (5, 7), (12, 6)] if name.startswith("toric") else [(12, 6), (6, 6), (9, 6), (12, 12), (15, 3), (7, 7)]
        for l, m in sizes:
            kb = k_bruteforce(a, b, l, m)
            kc, ns, mults, r = k_counting(a, b, l, m)
            flag = "" if kb == kc else "  MISMATCH"
            print(f"{name:30s} {l:>3d}x{m:<3d} {2*l*m:>5d} {kb:>8d} {kc:>8d} {ns:>11d} {str(mults):>12s} GF(2^{r}){flag}")

    # Grids of size L = 2^r - 1: x^L = 1 exactly when x is a nonzero element of GF(2^r), so the number of
    # shared solutions is N_r, the count that builds the factor of the L-function at 2.
    print("\nshared solutions N_r on the L x L grid, L = 2^r - 1")
    print(f"{'code':30s} " + " ".join(f"r={r}" for r in range(1, 7)))
    for name, (a, b) in CODES.items():
        print(f"{name:30s} " + " ".join(f"{k_counting(a, b, 2**r - 1, 2**r - 1)[1]:>3d}" for r in range(1, 7)))
