"""Mesh, multivector field, constraint, counter: one library for the mesh experiments.

    Mesh(n, time=())            cubic mesh in n dimensions (1 to 5); directions listed in `time`
                                square to -1. Per site: 2^n cells (vertex, edges, faces, ...), each
                                a basis k-vector (bitmask), each with a dual partner (times the
                                volume element).
    mesh.mv(s=2, e12=1)         a multivector with whole-number parts
    Constraint(mesh, mass=1, kind="scalar" | "volume")
                                flux conservation on the mesh and on the dual:
                                    K = interior + boundary + mass      (acting on a field psi)
                                kind "scalar": mass times psi; "volume": mass times (volume element) psi,
                                which ties each cell to its dual partner.
    count(constraint, p)        solutions modulo the prime p, over all patterns with steps in 1..p-1
    count(constraint, p, q)     EXPERIMENTAL, not valid as it stands: fields counted up to (anything) q.
                                Right multiplication by q does not commute with the constraint unless q
                                is built from 1 and the volume element, and even then it maps the mesh to
                                its dual (steps reversed, mass sign flipped). See NOTES.md.
    patterns(grid), Z(...)      patterns repeating on a straight or tilted grid, and the whole-number
                                product of the second-order constraint over them.

A solution is a pattern (one step factor per direction) together with a field psi, a multivector
on the cells of a site, with K psi = 0. `count` returns the number of patterns that carry a
solution and the total number of independent fields.
"""
import itertools

import numpy as np

from ga import sign_mul


class Mesh:
    def __init__(self, n, time=()):
        self.n = n
        self.sig = [-1 if i in time else 1 for i in range(n)]
        self.size = 2 ** n
        self.I = self.size - 1                                  # volume element

    # ---- cells -------------------------------------------------------------------------------
    def grade(self, a):
        return bin(a).count("1")

    def name(self, a):
        return "1" if a == 0 else "e" + "".join(str(i + 1) for i in range(self.n) if a >> i & 1)

    def cells(self, k=None):
        return [a for a in range(self.size) if k is None or self.grade(a) == k]

    def dual(self, a):
        """(sign, cell): the dual partner of cell a, a times the volume element"""
        return sign_mul(a, self.I, self.sig)

    # ---- multivectors --------------------------------------------------------------------------
    def mv(self, s=0, **parts):
        out = {0: s} if s else {}
        for key, v in parts.items():
            mask = sum(1 << (int(ch) - 1) for ch in key[1:])
            out[mask] = out.get(mask, 0) + v
        return out

    def mul(self, x, y):
        out = {}
        for a, va in x.items():
            for b, vb in y.items():
                s, c = sign_mul(a, b, self.sig)
                out[c] = out.get(c, 0) + s * va * vb
        return {k: v for k, v in out.items() if v}

    def reverse(self, x):
        return {a: v * (-1) ** (self.grade(a) * (self.grade(a) - 1) // 2) for a, v in x.items()}

    def norm(self, x):
        """x times its reverse; a whole number when x is a scale-and-turn"""
        return self.mul(x, self.reverse(x))

    def show(self, x):
        return " + ".join(f"{v}" if a == 0 else f"{v} {self.name(a)}" for a, v in sorted(x.items())) or "0"

    # ---- arrays acting on a field (a column of 2^n parts) --------------------------------------
    def left(self, x):
        M = np.zeros((self.size, self.size), dtype=np.int64)
        for a, v in x.items():
            for b in range(self.size):
                s, c = sign_mul(a, b, self.sig)
                M[c, b] += s * v
        return M

    def right(self, x):
        M = np.zeros((self.size, self.size), dtype=np.int64)
        for a, v in x.items():
            for b in range(self.size):
                s, c = sign_mul(b, a, self.sig)
                M[c, b] += s * v
        return M

    def interior(self, i):
        """e_i wedge: from a cell to the cells it bounds (k -> k + 1)"""
        M = self.left({1 << i: 1})
        M[:, [b for b in range(self.size) if b >> i & 1]] = 0
        return M

    def boundary(self, i):
        """e_i contracted in: from a cell to its boundary (k -> k - 1)"""
        M = self.left({1 << i: 1})
        M[:, [b for b in range(self.size) if not b >> i & 1]] = 0
        return M


class Constraint:
    """K(X) = sum_i interior_i (X_i - 1) + boundary_i (1 - 1/X_i) + mass term"""

    def __init__(self, mesh, mass=0, kind="scalar"):
        self.mesh, self.mass, self.kind = mesh, mass, kind
        self.W = [mesh.interior(i) for i in range(mesh.n)]
        self.C = [mesh.boundary(i) for i in range(mesh.n)]
        unit = np.eye(mesh.size, dtype=np.int64) if kind == "scalar" else mesh.left({mesh.I: 1})
        self.M = mass * unit

    def K(self, X, Xinv, p=None):
        """arrays K for a batch of patterns: X, Xinv of shape (batch, n)"""
        out = np.broadcast_to(self.M, (len(X),) + self.M.shape).astype(X.dtype).copy()
        for i in range(self.mesh.n):
            out += self.W[i] * (X[:, i] - 1)[:, None, None] + self.C[i] * (1 - Xinv[:, i])[:, None, None]
            if p:
                out %= p
        return out

    def square(self):
        """K^2 at a sample pattern, as (is it a number times 1?, description) -- checked symbolically"""
        import sympy as sp
        n = self.mesh.n
        X = sp.symbols(f"x1:{n + 1}")
        K = sp.Matrix(self.M)
        for i in range(n):
            K += sp.Matrix(self.W[i]) * (X[i] - 1) + sp.Matrix(self.C[i]) * (1 - 1 / X[i])
        K2 = (K * K).applyfunc(sp.simplify)
        scalar = sp.simplify(K2[0, 0])
        return K2 == scalar * sp.eye(self.mesh.size), sp.factor(scalar), X


# ---- arithmetic modulo p --------------------------------------------------------------------------
def rank_mod(A, p):
    """ranks of a batch of square arrays modulo p"""
    A = A.copy() % p
    b, r, c = A.shape
    rank = np.zeros(b, dtype=np.int64)
    inv = np.array([0] + [pow(a, -1, p) for a in range(1, p)], dtype=np.int64)
    rows = np.arange(b)
    for col in range(c):
        sub = A[:, :, col].copy()
        sub[np.arange(r)[None, :] < rank[:, None]] = 0          # only rows at or below the current rank
        piv = np.argmax(sub != 0, axis=1)
        has = sub[rows, piv] != 0
        if not has.any():
            continue
        tgt = np.minimum(rank, r - 1)
        tmp = A[rows, piv].copy()                                # swap pivot row into place
        A[rows[has], piv[has]] = A[rows[has], tgt[has]]
        A[rows[has], tgt[has]] = tmp[has]
        prow = (A[rows, tgt] * inv[A[rows, tgt, col]][:, None]) % p
        fac = A[:, :, col].copy()
        fac[rows, tgt] = 0
        fac[~has] = 0
        A = (A - fac[:, :, None] * prow[:, None, :]) % p
        rank += has
    return rank


def rref_mod(M, p):
    M = [[int(v) % p for v in row] for row in np.array(M)]
    piv, r = [], 0
    for c in range(len(M[0]) if M else 0):
        k = next((i for i in range(r, len(M)) if M[i][c]), None)
        if k is None:
            continue
        M[r], M[k] = M[k], M[r]
        iv = pow(M[r][c], -1, p)
        M[r] = [v * iv % p for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    return np.array(M[:r], dtype=np.int64).reshape(r, -1), piv


def quotient_maps(mesh, q, p):
    """T (onto the fields counted up to (anything) q) and a right inverse, modulo p"""
    R = mesh.right(q) % p
    size = mesh.size
    basis, piv = rref_mod(R.T, p)                                # row space of R^T = image of R
    free = [c for c in range(size) if c not in piv]
    T = np.zeros((len(free), size), dtype=np.int64)              # rows t with t . image = 0
    for j, f in enumerate(free):
        T[j, f] = 1
        for r_, pc in enumerate(piv):
            T[j, pc] = (-basis[r_, f]) % p
    Tr, tp = rref_mod(T, p)
    Tinv = np.zeros((size, len(Tr)), dtype=np.int64)
    for j, pc in enumerate(tp):
        Tinv[pc, j] = 1
    assert ((Tr @ Tinv) % p == np.eye(len(Tr), dtype=np.int64)).all() and not ((Tr @ R) % p).any()
    return Tr, Tinv


def all_patterns(n, p):
    g = np.stack(np.meshgrid(*[np.arange(1, p)] * n, indexing="ij"), -1).reshape(-1, n).astype(np.int64)
    inv = np.array([0] + [pow(a, -1, p) for a in range(1, p)], dtype=np.int64)
    return g, inv[g]


def count(con, p, q=None):
    """solutions of K psi = 0 modulo p (or modulo the multivector q of norm p)

    returns dict: patterns = number of patterns with a solution, fields = total independent fields,
    parts = number of parts of psi that are counted (2^n, fewer modulo q)"""
    X, Xi = all_patterns(con.mesh.n, p)
    K = con.K(X, Xi, p)
    dim = con.mesh.size
    if q is not None:
        T, Tinv = quotient_maps(con.mesh, q, p)
        K = (T[None] @ K % p) @ Tinv[None] % p
        dim = len(T)
    null = dim - rank_mod(K, p) if dim else np.zeros(len(X), dtype=np.int64)
    return {"patterns": int((null > 0).sum()), "fields": int(null.sum()), "parts": dim}


# ---- patterns on a grid (whole-number products) -----------------------------------------------------
def patterns(grid, N):
    """phases s/N of the patterns that repeat on the rows of `grid` (N: a period of the grid)"""
    B = np.array(grid, dtype=np.int64)
    n = B.shape[1]
    g = np.stack(np.meshgrid(*[np.arange(N)] * n, indexing="ij"), -1).reshape(-1, n)
    return g[((g @ B.T) % N == 0).all(1)]


def Z(mesh, c, grid, N, skip_flat=False):
    """product over the grid's patterns of c - sum_i sig_i (x_i + 1/x_i)"""
    import mpmath as mp
    S = patterns(grid, N)
    mp.mp.dps = int(len(S) * 1.4) + 60
    tot = mp.mpf(1)
    for s in S:
        if skip_flat and not s.any():
            continue
        tot *= c - sum(sg * 2 * mp.cos(2 * mp.pi * int(t) / N) for sg, t in zip(mesh.sig, s))
    return int(mp.nint(tot))


def primes(a, b):
    return [p for p in range(a, b) if p > 1 and all(p % d for d in range(2, int(p ** 0.5) + 1))]


def scale_turns(mesh, p, grades=(0, 2)):
    """multivectors with whole-number parts on the given grades whose norm is the number p"""
    cells = [a for a in range(mesh.size) if mesh.grade(a) in grades]
    r = int(p ** 0.5) + 1
    out = []
    for vals in itertools.product(range(-r, r + 1), repeat=len(cells)):
        x = {a: v for a, v in zip(cells, vals) if v}
        if x and mesh.norm(x) == {0: p}:
            out.append(x)
    return out


# ---- fast pattern counts and averages (plain mass) ------------------------------------------------
# For K = nabla + m (kind "scalar"): (nabla + m)(nabla - m) = nabla^2 - m^2 and nabla^2 = sum_i sig_i (u_i - 2)
# (checked symbolically in meshga_check.py, A). So K has a solution exactly where
#     sum_i sig_i u_i = 2 sum_i sig_i + m^2,       u_i = x_i + 1/x_i.
# count_fast counts those patterns modulo p by convolving the distribution of u; compare.py checks it
# against the field count `count` (rank of K) at small primes.

def dispersion_constant(con):
    assert con.kind == "scalar"
    m2 = con.mass ** 2
    return 2 * sum(con.mesh.sig) + (round(m2) if abs(m2 - round(m2)) < 1e-9 else m2)


def count_fast(con, p):
    """number of patterns (x_i in 1..p-1) on which K has a solution, modulo p"""
    g = np.zeros(p, dtype=object)
    for x in range(1, p):
        g[(x + pow(x, -1, p)) % p] += 1
    acc = np.zeros(p, dtype=object)
    acc[0] = 1
    for s in con.mesh.sig:
        gi = g if s == 1 else np.roll(g[::-1], 1)               # distribution of -u
        new = np.zeros(p, dtype=object)
        for a in range(p):
            if acc[a]:
                new += acc[a] * np.roll(gi, a)
        acc = new
    return int(acc[dispersion_constant(con) % p])


def mesh_average(con, L, what="log"):
    """average over the L^n patterns x_j = exp(2 pi i (j + 1/2)/L) of log D or 1/D, D = c - sum sig_i u_i"""
    n = con.mesh.n
    th = (np.arange(L) + 0.5) * 2 * np.pi / L
    u = 2 * np.cos(th)
    D = np.full((1,), float(dispersion_constant(con)))
    for s in con.mesh.sig:
        D = (D[:, None] - s * u[None, :]).reshape(-1)
    return float(np.mean(np.log(D))) if what == "log" else float(np.mean(1 / D))


def bessel_average(con, what="log", dps=30):
    """the same averages on the infinite mesh, all sig = +1, from  avg e^(-t D) = e^(-t c) (e^(2t)... ) via Bessel"""
    import mpmath as mp
    assert all(s == 1 for s in con.mesh.sig)
    mp.mp.dps = dps + 10
    n, c = con.mesh.n, dispersion_constant(con)
    m2 = c - 2 * n
    h = lambda t: (mp.besseli(0, 2 * t) * mp.exp(-2 * t)) ** n * mp.exp(-m2 * t)     # avg e^(-t D)
    if what == "inv":
        return mp.quad(h, [0, 1, 10, 100, mp.inf])
    return mp.quad(lambda t: (mp.exp(-t) - h(t)) / t, [0, 1, 10, 100, mp.inf])        # avg log D
