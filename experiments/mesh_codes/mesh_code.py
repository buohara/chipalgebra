"""Error-correcting codes whose symbol positions are the solutions of the mesh constraint.

Standard code (Reed-Solomon): a message is the coefficients of a polynomial; the stored symbols
are its values at the numbers of the field. Block length is at most the size of the field.

Mesh code: the stored symbols are the values of a function at the solutions of

    X + 1/X + Y + 1/Y = M

in the same field. In the coordinates x = -1/(XY), y = X x (x - 1) the constraint is the curve
y^2 + M x y = x (x - 1)^2, and the functions used are 1, x, y, x^2, xy, x^3, ... (each is a
polynomial in X, 1/X, Y, 1/Y). One solution "at infinity" is where these functions blow up, so it
is not a symbol position; the block length is (number of solutions) - 1.

Both codes are decoded the same way: find a function f that vanishes at the wrong symbols and a
function h with f * received = h at every position (one linear solve), drop the positions where
f vanishes, and read the message from the rest (a second linear solve).

Run:  python3 mesh_code.py
"""
import itertools
import sys

import mpmath as mp
import numpy as np

rng = np.random.default_rng(1)


# --- the two fields: whole numbers mod p, and bytes ------------------------------------------
class Fp:
    def __init__(self, p):
        self.q = p
        self.name = f"mod {p}"
        self._inv = np.array([0] + [pow(a, -1, p) for a in range(1, p)], dtype=np.int64)

    def add(self, a, b): return (a + b) % self.q
    def sub(self, a, b): return (a - b) % self.q
    def mul(self, a, b): return (np.asarray(a) * np.asarray(b)) % self.q
    def inv(self, a): return self._inv[a]


class Bytes:
    """The field with 256 elements: addition is xor, multiplication is by log tables."""
    def __init__(self):
        self.q = 256
        self.name = "bytes"
        self.exp = np.zeros(512, dtype=np.int64)
        self.log = np.zeros(256, dtype=np.int64)
        x = 1
        for i in range(255):
            self.exp[i] = x
            self.log[x] = i
            x <<= 1
            if x & 0x100:
                x ^= 0x11D
        self.exp[255:510] = self.exp[:255]

    def add(self, a, b): return np.bitwise_xor(a, b)
    def sub(self, a, b): return np.bitwise_xor(a, b)

    def mul(self, a, b):
        a, b = np.asarray(a), np.asarray(b)
        return np.where((a == 0) | (b == 0), 0, self.exp[self.log[a] + self.log[b]])

    def inv(self, a): return self.exp[255 - self.log[a]]


def power(F, x, e):
    r = np.ones_like(x)
    for _ in range(e):
        r = F.mul(r, x)
    return r


# --- linear algebra over a field ---------------------------------------------------------------
def reduce_rows(F, A):
    A = A.copy()
    rows, cols = A.shape
    pivots, r = [], 0
    for c in range(cols):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + nz[0]
        if i != r:
            A[[r, i]] = A[[i, r]]
        A[r] = F.mul(A[r], F.inv(A[r, c]))
        col = A[:, c].copy()
        col[r] = 0
        hit = np.nonzero(col)[0]
        if len(hit):
            A[hit] = F.sub(A[hit], F.mul(col[hit][:, None], A[r][None, :]))
        pivots.append(c)
        r += 1
        if r == rows:
            break
    return A, pivots


def kernel_vector(F, A):
    """A nonzero v with A v = 0, or None."""
    R, piv = reduce_rows(F, A)
    free = [c for c in range(A.shape[1]) if c not in set(piv)]
    if not free:
        return None
    v = np.zeros(A.shape[1], dtype=np.int64)
    v[free[0]] = 1
    for i, pc in enumerate(piv):
        v[pc] = F.sub(0, R[i, free[0]])
    return v


def solve(F, A, b):
    """x with A x = b, or None if there is none."""
    R, piv = reduce_rows(F, np.hstack([A, b[:, None]]))
    if A.shape[1] in piv:
        return None
    x = np.zeros(A.shape[1], dtype=np.int64)
    for i, pc in enumerate(piv):
        x[pc] = R[i, -1]
    return x


# --- the two families of codes -----------------------------------------------------------------
class Code:
    """Values of functions with pole order <= ell at the one point left out.
    genus 0: the line, functions 1, x, ..., x^ell.   genus 1: the mesh curve, pole orders 0, 2, 3, ..., ell."""
    def __init__(self, F, genus, k, M=None):
        self.F, self.g, self.k = F, genus, k
        q = F.q
        if genus == 0:
            self.x = np.arange(1, q, dtype=np.int64) if q == 256 else np.arange(q, dtype=np.int64)
            self.y = None
        else:
            xs, ys = np.meshgrid(np.arange(q, dtype=np.int64), np.arange(q, dtype=np.int64), indexing="ij")
            xm1 = F.sub(xs, 1)
            lhs = F.add(F.mul(ys, ys), F.mul(M % q, F.mul(xs, ys)))
            on = lhs == F.mul(xs, F.mul(xm1, xm1))
            self.x, self.y = xs[on], ys[on]
            self.M = M % q
        self.n = len(self.x)
        self.G = self.space(k - 1 + genus)
        assert self.G.shape[1] == k

    def space(self, ell):
        """Matrix whose columns are the basis functions of pole order <= ell, at every position."""
        if self.g == 0:
            return np.stack([power(self.F, self.x, a) for a in range(ell + 1)], axis=1)
        cols = [np.ones_like(self.x)]
        for o in range(2, ell + 1):
            xa = power(self.F, self.x, o // 2 if o % 2 == 0 else (o - 3) // 2)
            cols.append(xa if o % 2 == 0 else self.F.mul(xa, self.y))
        return np.stack(cols, axis=1)

    @property
    def t(self):
        """Errors this decoder corrects for certain."""
        return (self.n - self.k - 2 * self.g) // 2

    def encode(self, m):
        out = np.zeros(self.n, dtype=np.int64)
        for j in range(self.k):
            out = self.F.add(out, self.F.mul(m[j], self.G[:, j]))
        return out

    def decode(self, r):
        F, t = self.F, self.t
        a = t + self.g
        Fm = self.space(a)                          # error-locating function f
        Hm = self.space(self.k - 1 + self.g + a)    # h = f * message function
        A = np.hstack([F.mul(r[:, None], Fm), F.sub(0, Hm)])
        v = kernel_vector(F, A)
        if v is None:
            return None
        fvals = np.zeros(self.n, dtype=np.int64)
        for j in range(Fm.shape[1]):
            fvals = F.add(fvals, F.mul(v[j], Fm[:, j]))
        keep = fvals != 0
        if keep.sum() < self.k:
            return None
        m = solve(F, self.G[keep], r[keep])
        if m is None or int((self.encode(m) != r).sum()) > t:
            return None
        return m


def trial(code, errors, trials):
    F, ok = code.F, 0
    for _ in range(trials):
        m = rng.integers(0, F.q, code.k)
        r = code.encode(m)
        pos = rng.choice(code.n, errors, replace=False)
        r[pos] = F.add(r[pos], rng.integers(1, F.q, errors))
        got = code.decode(r)
        ok += got is not None and np.array_equal(got, m)
    return ok


def min_distance(code):
    """Exact, by listing every codeword whose first nonzero message symbol is 1."""
    q, k, best = code.F.q, code.k, code.n
    for lead in range(k):
        rest = k - lead - 1
        grid = np.array(list(itertools.product(range(q), repeat=rest)), dtype=np.int64).reshape(q ** rest, rest)
        words = np.tile(code.G[:, lead], (len(grid), 1))
        for j in range(rest):
            words = code.F.add(words, code.F.mul(grid[:, j][:, None], code.G[:, lead + 1 + j][None, :]))
        best = min(best, int((words != 0).sum(axis=1).min()))
    return best


def block_failure(n, t, p):
    """Chance that a block of n symbols has more than t wrong, each wrong with chance p."""
    p = mp.mpf(p)
    return 1 - mp.fsum(mp.binomial(n, i) * p ** i * (1 - p) ** (n - i) for i in range(t + 1))


if __name__ == "__main__":
    quick = "--quick" in sys.argv

    print("A. Symbols mod 11, mesh constraint with M = 5")
    F = Fp(11)
    mesh = Code(F, 1, 5, M=5)
    waves = []
    for x, y in zip(mesh.x, mesh.y):
        if x in (0, 1):
            waves.append("inf")
        else:
            d = int(F.inv(F.mul(x, F.sub(x, 1))))
            waves.append(f"({int(F.mul(y, d))},{int(F.sub(0, F.mul(F.add(y, F.mul(5, x)), d)))})")
    print(f"   positions: {mesh.n}  (waves (X,Y), 'inf' = a solution at infinity)")
    print("   " + " ".join(waves))
    print("     k   mesh code [15, k, d]   standard code [11, k, d]")
    for k in (3, 4, 5, 6):
        dm = min_distance(Code(F, 1, k, M=5))
        dr = min_distance(Code(F, 0, k))
        print(f"   {k:3d}        d = {dm:2d}                 d = {dr:2d}")
    for code, name in ((Code(F, 1, 5, M=5), "mesh [15,5]"), (Code(F, 0, 5), "standard [11,5]")):
        t = code.t
        print(f"   {name}: {t} errors -> {trial(code, t, 500)}/500 decoded;  {t + 1} errors -> {trial(code, t + 1, 500)}/500")

    print("\nB. Symbols are bytes, mesh constraint with M = 1")
    F = Bytes()
    trials = 5 if quick else 40
    std = Code(F, 0, 223)
    mesh = Code(F, 1, 251, M=1)
    for code, name in ((std, "standard"), (mesh, "mesh")):
        t = code.t
        print(f"   {name:8s} [{code.n}, {code.k}]  rate {code.k / code.n:.4f}:  "
              f"{t} errors -> {trial(code, t, trials)}/{trials} decoded;  {t + 1} errors -> {trial(code, t + 1, trials)}/{trials}")

    print("\nC. Computed from the decoding radius in B: a 4096-byte page, each stored byte wrong with chance p")
    print("   (blocks needed: standard 19, mesh 17; page fails if any block has too many wrong bytes)")
    print("        p      standard       mesh")
    for p in ("0.01", "0.02", "0.03", "0.04"):
        row = []
        for code in (std, mesh):
            blocks = -(-4096 // code.k)
            row.append(1 - (1 - block_failure(code.n, code.t, p)) ** blocks)
        print(f"     {p}    {mp.nstr(row[0], 3):>10s}   {mp.nstr(row[1], 3):>10s}")
