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
from fractions import Fraction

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


# ---- gauge fields: a rotor on every edge -------------------------------------------------------------
# A gauge field puts a turn on each edge: a rotor of an internal algebra, stored as its four even parts
# (1, e23, e31, e12) of Cl(3). U(1) uses rotors in the e12 plane only, SU(2) all unit rotors.
# The flux through a face is the product of the rotors around it (the "plaquette"); the Wilson action is
#     S = beta * sum over faces of (scalar part of the face rotor),   weight e^S.

_EVEN = [0b000, 0b110, 0b101, 0b011]                    # 1, e23, e31, e12 as bitmasks of Cl(3)
_TAB = np.zeros((4, 4, 4))
for _i, _a in enumerate(_EVEN):
    for _j, _b in enumerate(_EVEN):
        _s, _c = sign_mul(_a, _b, [1, 1, 1])
        _TAB[_i, _j, _EVEN.index(_c)] = _s


def rmul(a, b):
    """geometric product of arrays of rotors (..., 4)"""
    return np.einsum("...i,...j,ijk->...k", a, b, _TAB)


def rrev(a):
    return a * np.array([1, -1, -1, -1])


def random_rotor(shape, group, rng, size=None):
    """random rotors; with size, rotors within angle about `size` of 1 (for small steps)"""
    if group == "U1":
        th = rng.uniform(-np.pi, np.pi, shape) if size is None else rng.uniform(-size, size, shape)
        out = np.zeros(shape + (4,))
        out[..., 0], out[..., 3] = np.cos(th), np.sin(th)
        return out
    if size is None:
        v = rng.normal(size=shape + (4,))
    else:
        v = np.concatenate([np.ones(shape + (1,)), rng.normal(scale=size / 2, size=shape + (3,))], -1)
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


class GaugeField:
    def __init__(self, mesh, L, group, rng=None):
        self.mesh, self.L, self.group = mesh, L, group
        self.rng = rng or np.random.default_rng(0)
        self.U = np.zeros((mesh.n,) + (L,) * mesh.n + (4,))
        self.U[..., 0] = 1                                         # start with no flux

    def shift(self, a, mu, k=1):
        return np.roll(a, -k, axis=mu)

    def face(self, mu, nu):
        """rotor around the face spanned by e_mu, e_nu at every site"""
        U = self.U
        return rmul(rmul(U[mu], self.shift(U[nu], mu)), rmul(rrev(self.shift(U[mu], nu)), rrev(U[nu])))

    def plaquette(self):
        n = self.mesh.n
        vals = [self.face(mu, nu)[..., 0].mean() for mu in range(n) for nu in range(mu + 1, n)]
        return float(np.mean(vals))

    def staples(self, mu):
        U, S = self.U, np.zeros_like(self.U[0])
        for nu in range(self.mesh.n):
            if nu == mu:
                continue
            S += rmul(rmul(self.shift(U[nu], mu), rrev(self.shift(U[mu], nu))), rrev(U[nu]))
            b = lambda a: self.shift(a, nu, -1)
            S += rmul(rmul(rrev(b(self.shift(U[nu], mu))), rrev(b(U[mu]))), b(U[nu]))
        return S

    def sweep(self, beta, step=0.8, hits=3):
        """Metropolis on every edge; edges of one direction and one checkerboard colour at a time"""
        n, L = self.mesh.n, self.L
        colour = np.indices((L,) * n).sum(0) % 2
        acc = 0
        for mu in range(n):
            for c in (0, 1):
                mask = colour == c
                for _ in range(hits):
                    S = self.staples(mu)
                    old = self.U[mu]
                    new = rmul(random_rotor(old.shape[:-1], self.group, self.rng, step), old)
                    dS = beta * (rmul(new, S)[..., 0] - rmul(old, S)[..., 0])
                    ok = mask & (self.rng.random(mask.shape) < np.exp(np.minimum(dS, 0)))
                    self.U[mu][ok] = new[ok]
                    acc += ok.sum()
        self.U /= np.linalg.norm(self.U, axis=-1, keepdims=True)
        return acc


def plaquette_average(n, L, group, beta, sweeps=1500, burn=300, seed=0):
    """(mean, error) of the scalar part of the face rotor, Monte Carlo on an L^n periodic mesh"""
    g = GaugeField(Mesh(n), L, group, np.random.default_rng(seed))
    vals = []
    for s in range(sweeps):
        g.sweep(beta)
        if s >= burn:
            vals.append(g.plaquette())
    v = np.array(vals)
    nb = 20
    blocks = v[: len(v) // nb * nb].reshape(nb, -1).mean(1)
    return float(v.mean()), float(blocks.std(ddof=1) / np.sqrt(nb))


# ---- the constraint in a gauge background (for counting) ---------------------------------------------
class GaugeConstraint(Constraint):
    """K = sum_i interior_i (x) (X_i U_i - 1) + boundary_i (x) (1 - (X_i U_i)^-1) + mass, with U_i fixed
    whole-number turns (d x d) on the edges of direction i, the same at every site (a background field)."""

    def __init__(self, mesh, turns, mass=0):
        self.mesh, self.mass, self.kind = mesh, mass, "scalar"
        self.turns = [np.array(t, dtype=np.int64) for t in turns]
        d = self.turns[0].shape[0]
        self.d = d
        self.Ti = [np.rint(np.linalg.inv(t)).astype(np.int64) for t in self.turns]
        assert all((t @ ti == np.eye(d, dtype=np.int64)).all() for t, ti in zip(self.turns, self.Ti))
        self.W = [mesh.interior(i) for i in range(mesh.n)]
        self.C = [mesh.boundary(i) for i in range(mesh.n)]
        self.M = mass * np.eye(mesh.size * d, dtype=np.int64)

    def K(self, X, Xinv, p=None):
        b, d, size = len(X), self.d, self.mesh.size
        out = np.broadcast_to(self.M, (b, size * d, size * d)).astype(np.int64).copy()
        I = np.eye(d, dtype=np.int64)
        for i in range(self.mesh.n):
            fw = X[:, i, None, None] * self.turns[i][None] - I[None]
            bw = I[None] - Xinv[:, i, None, None] * self.Ti[i][None]
            out += np.einsum("ab,zcd->zacbd", self.W[i], fw).reshape(b, size * d, size * d)
            out += np.einsum("ab,zcd->zacbd", self.C[i], bw).reshape(b, size * d, size * d)
            if p:
                out %= p
        return out


def count_gauge(con, p):
    X, Xi = all_patterns(con.mesh.n, p)
    K = con.K(X, Xi, p)
    null = K.shape[1] - rank_mod(K, p)
    return {"patterns": int((null > 0).sum()), "fields": int(null.sum())}


# ---- mesh and dual as two fields, mass as the coupling between them (plane) -----------------------------
# Mesh points at whole positions n, dual points at the cell centres n + (1/2, 1/2). Each carries a multivector
# (4 parts). Flux conservation acts on each separately (the library operator N on both). The mass couples them:
#   "neighbour": each mesh cell to the four dual cells of the same kind half a diagonal away;
#                dual -> mesh factor g (1 + 1/x)(1 + 1/y), mesh -> dual g (1 + x)(1 + y)
#   "partner":   each mesh cell to its dual partner (cell times the volume element) at the same place;
#                factors 1/(xy) (point <-> dual face round it), 1/y and 1/x (edges), 1 (face <-> dual point)
# Field order: 4 mesh parts, then 4 dual parts (dual parts labelled by their own cell type).

class DualPair:
    def __init__(self, g, coupling):
        self.mesh, self.g, self.coupling = Mesh(2), g, coupling
        self.base = Constraint(self.mesh, 0)

    def blocks(self, x, y, xi, yi, num):
        """N (mesh), C (dual -> mesh), D (mesh -> dual) as functions of a pattern; num = number type helpers"""
        one, zero = num
        N = [[zero] * 4 for _ in range(4)]
        for i, (X, Xi) in enumerate(((x, xi), (y, yi))):
            for r in range(4):
                for c in range(4):
                    w, b = int(self.base.W[i][r, c]), int(self.base.C[i][r, c])
                    if w:
                        N[r][c] = N[r][c] + w * (X - one)
                    if b:
                        N[r][c] = N[r][c] + b * (one - Xi)
        C = [[zero] * 4 for _ in range(4)]
        D = [[zero] * 4 for _ in range(4)]
        if self.coupling == "neighbour":
            for a in range(4):
                C[a][a] = (one + xi) * (one + yi)
                D[a][a] = (one + x) * (one + y)
        else:
            fac = {0: (xi * yi, x * y), 1: (yi, y), 2: (xi, x), 3: (one, one)}   # mesh cell -> where its partner sits
            for a in range(4):
                s, b = self.mesh.dual(a)
                to_mesh, to_dual = fac[a]
                C[a][b] = s * to_mesh                                  # dual cell b feeds mesh cell a
                D[b][a] = s * to_dual                                  # mesh cell a feeds dual cell b
        return N, C, D

    def matrix_sym(self):
        import sympy as sp
        x, y = sp.symbols("x y")
        N, C, D = self.blocks(x, y, 1 / x, 1 / y, (sp.Integer(1), sp.Integer(0)))
        g = sp.nsimplify(self.g)
        top = [N[r] + [g * C[r][c] for c in range(4)] for r in range(4)]
        bot = [[g * D[r][c] for c in range(4)] + N[r] for r in range(4)]
        return sp.Matrix(top + bot), x, y

    def count(self, p):
        from fractions import Fraction
        gf = Fraction(self.g).limit_denominator(1000)
        g = gf.numerator * pow(gf.denominator, -1, p) % p
        X, Xi = all_patterns(2, p)
        x, y, xi, yi = X[:, 0], X[:, 1], Xi[:, 0], Xi[:, 1]
        one, zero = np.ones(len(X), dtype=np.int64), np.zeros(len(X), dtype=np.int64)
        N, C, D = self.blocks(x, y, xi, yi, (one, zero))
        K = np.zeros((len(X), 8, 8), dtype=np.int64)
        for r in range(4):
            for c in range(4):
                K[:, r, c] = N[r][c] % p
                K[:, 4 + r, 4 + c] = N[r][c] % p
                K[:, r, 4 + c] = g * (C[r][c] % p) % p
                K[:, 4 + r, c] = g * (D[r][c] % p) % p
        null = 8 - rank_mod(K, p)
        return {"patterns": int((null > 0).sum()), "fields": int(null.sum())}


class DualPairN:
    """Mesh and dual as two fields in n dimensions, mass = coupling of each cell to its dual partner.

    Mesh cell a (directions in a) at site n has its centre at n + (1/2) sum_{i in a} e_i. Its partner is the dual
    cell b = a times the volume element (the other directions), anchored at the dual site n - sum_{i in b} e_i
    + (1/2, ..., 1/2), which puts its centre at the same place. Factors: dual -> mesh prod_{i in b} 1/x_i,
    mesh -> dual prod_{i in b} x_i, with the sign of a I. Both meshes use the library operator."""

    def __init__(self, n, g, time=()):
        self.mesh, self.g = Mesh(n, time), g
        self.base = Constraint(self.mesh, 0)

    def K(self, X, Xi, p):
        n, size, b = self.mesh.n, self.mesh.size, len(X)
        N = self.base.K(X, Xi, p) % p
        out = np.zeros((b, 2 * size, 2 * size), dtype=np.int64)
        out[:, :size, :size] = N
        out[:, size:, size:] = N
        for a in range(size):
            s, c = self.mesh.dual(a)
            to_mesh = np.ones(b, dtype=np.int64)
            to_dual = np.ones(b, dtype=np.int64)
            for i in range(n):
                if c >> i & 1:
                    to_mesh = to_mesh * Xi[:, i] % p
                    to_dual = to_dual * X[:, i] % p
            out[:, a, size + c] = s * self.g * to_mesh % p
            out[:, size + c, a] = s * self.g * to_dual % p
        return out % p

    def count(self, p):
        X, Xi = all_patterns(self.mesh.n, p)
        null = 2 * self.mesh.size - rank_mod(self.K(X, Xi, p), p)
        return {"patterns": int((null > 0).sum()), "fields": int(null.sum())}


class NeighbourPairN:
    """Mesh and dual as two fields in n dimensions; each cell linked to the 2^n dual cells of its kind half a
    diagonal away (offsets +-1/2 in every direction), averaged: strength g = 1/2^n by default.
    Factors: dual -> mesh prod_i (1 + 1/x_i), mesh -> dual prod_i (1 + x_i)."""

    def __init__(self, n, g=None, time=()):
        self.mesh = Mesh(n, time)
        self.g = g if g is not None else Fraction(1, 2 ** n)
        self.base = Constraint(self.mesh, 0)

    def K(self, X, Xi, p):
        size, b = self.mesh.size, len(X)
        g = Fraction(self.g)
        gp = g.numerator * pow(g.denominator, -1, p) % p
        N = self.base.K(X, Xi, p) % p
        c = np.ones(b, dtype=np.int64)
        d = np.ones(b, dtype=np.int64)
        for i in range(self.mesh.n):
            c = c * (1 + Xi[:, i]) % p
            d = d * (1 + X[:, i]) % p
        out = np.zeros((b, 2 * size, 2 * size), dtype=np.int64)
        out[:, :size, :size] = N
        out[:, size:, size:] = N
        idx = np.arange(size)
        out[:, idx, size + idx] = (gp * c % p)[:, None]
        out[:, size + idx, idx] = (gp * d % p)[:, None]
        return out

    def count(self, p):
        X, Xi = all_patterns(self.mesh.n, p)
        null = 2 * self.mesh.size - rank_mod(self.K(X, Xi, p), p)
        return {"patterns": int((null > 0).sum()), "fields": int(null.sum())}

    def count_fast(self, p):
        """patterns with  sum_i sig_i (u_i - 2) = g^2 prod_i (2 + u_i)  (the reduced equation), over the u grid"""
        assert all(s == 1 for s in self.mesh.sig)
        g = Fraction(self.g)
        g2 = g.numerator ** 2 * pow(g.denominator ** 2, -1, p) % p
        mult = np.zeros(p, dtype=np.int64)
        for x in range(1, p):
            mult[(x + pow(x, -1, p)) % p] += 1
        uu = np.arange(p, dtype=np.int64)
        S = np.zeros(1, dtype=np.int64)            # running sum of (u_i - 2)
        Pr = np.ones(1, dtype=np.int64)            # running product of (2 + u_i)
        W = np.ones(1, dtype=np.int64)             # multiplicity
        for _ in range(self.mesh.n):
            S = ((S[:, None] + uu[None, :] - 2) % p).reshape(-1)
            Pr = ((Pr[:, None] * (2 + uu[None, :])) % p).reshape(-1)
            W = (W[:, None] * mult[None, :]).reshape(-1)
        return int(W[(S - g2 * Pr) % p == 0].sum())
