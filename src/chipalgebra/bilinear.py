"""Multiplication schemes for algebras, with an exact checker.

The product of an n-dimensional algebra is a table T[i][j][k]: the coefficient of basis element k
in (basis element i) * (basis element j). The textbook way to multiply two elements uses one
scalar multiplication for every nonzero entry. A *scheme* does it with fewer:

    m_t = (sum_i U[t][i] a_i) * (sum_j V[t][j] b_j)        for t = 1 .. rank
    c_k = (sum_t W[k][t] m_t) / D

with integer U, V, W and a denominator D that is a power of two. The scheme is correct for every
input exactly when   sum_t U[t][i] V[t][j] W[k][t] = D * T[i][j][k]   for all i, j, k, which is a
finite integer check (`Scheme.proves`). Nothing about how a scheme was found needs to be trusted.

Wrap-around integers: a scheme with D = 2^s computes the product modulo 2^w if its arithmetic is
done modulo 2^(w+s) and the result is shifted right by s. (The numerator is D times an integer,
so reducing it modulo 2^(w+s) and dividing by 2^s gives that integer modulo 2^w.)

`clifford_scheme` derives schemes automatically for any Clifford algebra Cl(p, q, r) or its even
subalgebra, by splitting the algebra into small commuting factors (see `decompose`).
"""
from __future__ import annotations

import itertools
import random
from dataclasses import dataclass, field
from fractions import Fraction

import numpy as np

from .families.clifford import blade_sign


@dataclass
class Scheme:
    U: np.ndarray            # rank x n
    V: np.ndarray            # rank x n
    W: np.ndarray            # n x rank
    D: int = 1
    how: str = ""
    parts: list | None = None     # factor schemes, when the scheme is a product of small ones
    Q: np.ndarray | None = None   # signed permutation from the algebra's basis to the factors'

    @property
    def rank(self) -> int:
        return self.U.shape[0]

    @property
    def extra_bits(self) -> int:
        assert self.D & (self.D - 1) == 0, "denominator must be a power of two"
        return self.D.bit_length() - 1

    def tensor(self) -> np.ndarray:
        return np.einsum("ti,tj,kt->ijk", self.U, self.V, self.W)

    def proves(self, T: np.ndarray) -> bool:
        """True exactly when the scheme computes the product with table T for every input."""
        return self.tensor().shape == T.shape and bool(np.array_equal(self.tensor(), self.D * T))

    def additions(self) -> int:
        """Additions and subtractions, counted naively (no sharing of common subexpressions)."""
        pre = sum(int(np.count_nonzero(row)) - 1 for m in (self.U, self.V) for row in m)
        post = sum(max(int(np.count_nonzero(row)) - 1, 0) for row in self.W)
        return pre + post

    def staged_additions(self) -> int:
        """Additions when the factor transforms are applied one after another (as the generated
        hardware does) instead of as one large matrix."""
        if not self.parts:
            return self.additions()

        def cost(mats, sizes_in, sizes_out):
            total = 0
            for f, m in enumerate(mats):
                per = sum(max(int(np.count_nonzero(row)) - 1, 0) for row in m)
                done = int(np.prod(sizes_out[:f], dtype=object)) if f else 1
                todo = int(np.prod(sizes_in[f + 1:], dtype=object)) if f + 1 < len(mats) else 1
                total += per * done * todo
            return total

        dims = [p.U.shape[1] for p in self.parts]
        ranks = [p.rank for p in self.parts]
        return (cost([p.U for p in self.parts], dims, ranks) + cost([p.V for p in self.parts], dims, ranks)
                + cost([p.W for p in self.parts], ranks, dims))

    def apply(self, a, b, width: int | None = None):
        """Run the scheme on integer vectors. With `width`, use wrap-around arithmetic of
        width + extra_bits bits and return the product modulo 2^width."""
        a, b = [int(x) for x in a], [int(x) for x in b]
        mod = None if width is None else 1 << (width + self.extra_bits)
        products = []
        for u, v in zip(self.U, self.V):
            x = sum(int(c) * ai for c, ai in zip(u, a) if c)
            y = sum(int(c) * bi for c, bi in zip(v, b) if c)
            products.append(x * y % mod if mod else x * y)
        out = []
        for row in self.W:
            s = sum(int(c) * m for c, m in zip(row, products) if c)
            if mod is None:
                assert s % self.D == 0
                out.append(s // self.D)
            else:
                out.append((s % mod) // self.D)
        return out


def textbook(T: np.ndarray) -> Scheme:
    n = T.shape[0]
    terms = [(i, j) for i in range(n) for j in range(n) if T[i, j].any()]
    U = np.zeros((len(terms), n), dtype=np.int64)
    V = np.zeros((len(terms), n), dtype=np.int64)
    W = np.zeros((n, len(terms)), dtype=np.int64)
    for t, (i, j) in enumerate(terms):
        U[t, i] = V[t, j] = 1
        W[:, t] = T[i, j]
    return Scheme(U, V, W, 1, "textbook")


def kron(s1: Scheme, s2: Scheme) -> Scheme:
    """Scheme for the tensor product of two algebras (basis index i1 * n2 + i2)."""
    return Scheme(np.kron(s1.U, s2.U), np.kron(s1.V, s2.V), np.kron(s1.W, s2.W),
                  s1.D * s2.D, f"{s1.how} x {s2.how}")


def change_basis(s: Scheme, Q: np.ndarray) -> Scheme:
    """Given a scheme in a basis e'_m = sum_i Q[m][i] e_i, with Q a signed permutation,
    return the scheme in the basis e."""
    return Scheme(s.U @ Q, s.V @ Q, Q.T @ s.W, s.D, s.how)


# ---- small building blocks ---------------------------------------------------------------
def _scheme(U, V, W, D, how) -> Scheme:
    return Scheme(np.array(U, dtype=np.int64), np.array(V, dtype=np.int64),
                  np.array(W, dtype=np.int64), D, how)


# 2x2 matrices, entries ordered a11 a12 a21 a22: Strassen's seven products
STRASSEN = _scheme(
    [[1, 0, 0, 1], [0, 0, 1, 1], [1, 0, 0, 0], [0, 0, 0, 1], [1, 1, 0, 0], [-1, 0, 1, 0], [0, 1, 0, -1]],
    [[1, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, -1], [-1, 0, 1, 0], [0, 0, 0, 1], [1, 1, 0, 0], [0, 0, 1, 1]],
    [[1, 0, 0, 1, -1, 0, 1], [0, 0, 1, 0, 1, 0, 0], [0, 1, 0, 1, 0, 0, 0], [1, -1, 1, 0, 0, 1, 0]],
    1, "Strassen")


def _two_dimensional(T: np.ndarray) -> list[Scheme]:
    """Candidates for an algebra with basis (1, z), by the value of z*z."""
    square = int(T[1, 1, 0])
    out = [textbook(T)]
    if square == -1:   # complex numbers: three products
        out.append(_scheme([[1, 0], [0, 1], [1, 1]], [[1, 0], [0, 1], [1, 1]],
                           [[1, -1, 0], [-1, -1, 1]], 1, "Karatsuba"))
    if square == 1:    # splits into two copies of the scalars: two products
        out.append(_scheme([[1, 1], [1, -1]], [[1, 1], [1, -1]], [[1, 1], [1, -1]], 2, "split"))
    return out


def _matrix_schemes(T: np.ndarray) -> list[Scheme]:
    """If the 4-dimensional algebra with basis (1, x, y, xy) is the 2x2 real matrices, use
    Strassen. Found by trying small integer matrices for x and y."""
    small = [np.array(m, dtype=np.int64).reshape(2, 2) for m in itertools.product((-1, 0, 1), repeat=4)]
    eye = np.eye(2, dtype=np.int64)
    for X in small:
        if not np.array_equal(X @ X, int(T[1, 1, 0]) * eye):
            continue
        for Y in small:
            if not (np.array_equal(Y @ Y, int(T[2, 2, 0]) * eye) and np.array_equal(X @ Y, -(Y @ X))):
                continue
            E = np.stack([m.reshape(4) for m in (eye, X, Y, X @ Y)], axis=1)   # entries = E . coeffs
            if round(abs(np.linalg.det(E))) == 0:
                continue
            inv = _integer_inverse(E)
            if inv is None:
                continue
            dec, D = inv
            return [Scheme(STRASSEN.U @ E, STRASSEN.V @ E, dec @ STRASSEN.W, D, "Strassen")]
    return []


def _integer_inverse(E: np.ndarray):
    """(M, D) with M @ E = D * identity, D a power of two, or None."""
    n = E.shape[0]
    rows = [[Fraction(int(x)) for x in row] + [Fraction(int(i == r)) for i in range(n)]
            for r, row in enumerate(E)]
    for col in range(n):
        piv = next((r for r in range(col, n) if rows[r][col] != 0), None)
        if piv is None:
            return None
        rows[col], rows[piv] = rows[piv], rows[col]
        rows[col] = [x / rows[col][col] for x in rows[col]]
        for r in range(n):
            if r != col and rows[r][col] != 0:
                rows[r] = [x - rows[r][col] * y for x, y in zip(rows[r], rows[col])]
    inv = [row[n:] for row in rows]
    D = 1
    for x in itertools.chain.from_iterable(inv):
        D = max(D, x.denominator)
    if D & (D - 1) or any((x * D).denominator != 1 for x in itertools.chain.from_iterable(inv)):
        return None
    return np.array([[int(x * D) for x in row] for row in inv], dtype=np.int64), D


def _transform_schemes(T: np.ndarray) -> list[Scheme]:
    """For a 4-dimensional algebra whose basis elements multiply to plus or minus basis
    elements: one Walsh-Hadamard transform handles every pair whose sign fits the pattern
    alpha_i * beta_j * gamma_(i xor j), in four products; each remaining pair costs one more.
    All sign patterns are tried. This yields eight products for the quaternions."""
    n = 4
    sign = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            if T[i, j, i ^ j] == 0 or np.count_nonzero(T[i, j]) != 1:
                return []
            sign[i, j] = T[i, j, i ^ j]
    H = np.array([[(-1) ** bin(i & j).count("1") for j in range(n)] for i in range(n)], dtype=np.int64)
    best = None
    for alpha in itertools.product((1, -1), repeat=n):
        for beta in itertools.product((1, -1), repeat=n):
            for gamma in itertools.product((1, -1), repeat=n):
                bad = [(i, j) for i in range(n) for j in range(n)
                       if sign[i, j] != alpha[i] * beta[j] * gamma[i ^ j]]
                if best is None or len(bad) < len(best[3]):
                    best = (alpha, beta, gamma, bad)
    alpha, beta, gamma, bad = best
    r = n + len(bad)
    U = np.zeros((r, n), dtype=np.int64)
    V = np.zeros((r, n), dtype=np.int64)
    W = np.zeros((n, r), dtype=np.int64)
    U[:n] = H * np.array(alpha)
    V[:n] = H * np.array(beta)
    W[:, :n] = (H.T * np.array(gamma)[:, None])
    for t, (i, j) in enumerate(bad, start=n):
        U[t, i] = V[t, j] = 1
        W[i ^ j, t] = 2 * n * sign[i, j]
    return [Scheme(U, V, W, n, "transform + corrections")]


_SMALL_CACHE: dict = {}


def best_small_scheme(T: np.ndarray) -> Scheme:
    """Cheapest verified scheme among the constructions known for a 2- or 4-dimensional algebra."""
    key = (T.shape, T.tobytes())
    if key not in _SMALL_CACHE:
        _SMALL_CACHE[key] = _best_small_scheme(T)
    return _SMALL_CACHE[key]


def _best_small_scheme(T: np.ndarray) -> Scheme:
    n = T.shape[0]
    candidates = [textbook(T)]
    if n == 2:
        candidates += _two_dimensional(T)
    elif n == 4:
        candidates += _matrix_schemes(T) + _transform_schemes(T)
    proven = [s for s in candidates if s.proves(T)]
    return min(proven, key=lambda s: (s.rank, s.D, s.additions()))


# ---- Clifford algebras -------------------------------------------------------------------
@dataclass
class CliffordProduct:
    """The product of Cl(p, q, r), or of its even subalgebra, in the basis of products of
    distinct generators (bit masks)."""
    p: int
    q: int
    r: int = 0
    even: bool = False
    elems: list = field(init=False)     # masks of the basis elements, in order
    T: np.ndarray = field(init=False)

    def __post_init__(self):
        n = self.p + self.q + self.r
        self.neg = ((1 << self.q) - 1) << self.p
        self.zero = ((1 << self.r) - 1) << (self.p + self.q)
        self.elems = [m for m in range(1 << n) if not self.even or bin(m).count("1") % 2 == 0]
        index = {m: i for i, m in enumerate(self.elems)}
        d = len(self.elems)
        self.T = np.zeros((d, d, d), dtype=np.int64)
        for i, a in enumerate(self.elems):
            for j, b in enumerate(self.elems):
                self.T[i, j, index[a ^ b]] = self.sign(a, b)
        self.generators = ([1 << k for k in range(n)] if not self.even
                           else [1 | (1 << k) for k in range(1, n)])

    @property
    def name(self) -> str:
        sig = f"{self.p},{self.q}" + (f",{self.r}" if self.r else "")
        return ("even part of " if self.even else "") + f"Cl({sig})"

    def sign(self, a: int, b: int) -> int:
        return blade_sign(a, b, self.neg, self.zero)

    def mul(self, x, y):
        """Product of signed basis elements (sign, mask)."""
        return (x[0] * y[0] * self.sign(x[1], y[1]), x[1] ^ y[1])


def _anticommute(a: int, b: int) -> bool:
    pa, pb, shared = bin(a).count("1"), bin(b).count("1"), bin(a & b).count("1")
    return (pa * pb - shared) % 2 == 1


def decompose(gens: list[int]) -> list[list[int]]:
    """Split independent generators (as masks; products are xor) into factors that commute
    with each other: pairs of anticommuting elements, then single central elements."""
    gens = list(gens)
    factors = []
    while True:
        pair = next(((a, b) for a in gens for b in gens if a < b and _anticommute(a, b)), None)
        if pair is None:
            break
        x, y = pair
        rest = []
        for g in gens:
            if g in pair:
                continue
            if _anticommute(g, x):
                g ^= y
            if _anticommute(g, y):
                g ^= x
            rest.append(g)
        factors.append([x, y])
        gens = rest
    return factors + [[g] for g in gens]


def _factor_basis(alg: CliffordProduct, factor: list[int]):
    one = (1, 0)
    if len(factor) == 1:
        return [one, (1, factor[0])]
    x, y = (1, factor[0]), (1, factor[1])
    return [one, x, y, alg.mul(x, y)]


def _factor_tensor(alg: CliffordProduct, basis) -> np.ndarray | None:
    n = len(basis)
    T = np.zeros((n, n, n), dtype=np.int64)
    for i, u in enumerate(basis):
        for j, v in enumerate(basis):
            s, mask = alg.mul(u, v)
            k = next((k for k, w in enumerate(basis) if w[1] == mask), None)
            if k is None or basis[k][0] == 0:
                return None
            T[i, j, k] = s * basis[k][0]
    return T


def scheme_from_factors(alg: CliffordProduct, factors: list[list[int]]) -> Scheme | None:
    """Combine the best scheme of each factor; None if the factors do not give a basis."""
    index = {m: i for i, m in enumerate(alg.elems)}
    bases = [_factor_basis(alg, f) for f in factors]
    scheme, parts = None, []
    for basis in bases:
        T = _factor_tensor(alg, basis)
        if T is None:
            return None
        part = best_small_scheme(T)
        parts.append(part)
        scheme = part if scheme is None else kron(scheme, part)
    d = len(alg.elems)
    Q = np.zeros((d, d), dtype=np.int64)
    for m, choice in enumerate(itertools.product(*bases)):
        elem = (1, 0)
        for e in choice:
            elem = alg.mul(elem, e)
        if elem[0] == 0 or elem[1] not in index:
            return None
        Q[m, index[elem[1]]] = elem[0]
    if round(abs(np.linalg.det(Q))) != 1:
        return None
    scheme = change_basis(scheme, Q)
    scheme.parts, scheme.Q = parts, Q
    return scheme if scheme.proves(alg.T) else None


def clifford_scheme(alg: CliffordProduct, tries: int = 300, seed: int = 0) -> Scheme:
    """Search over ways of splitting the algebra into commuting factors, and return the proven
    scheme with the fewest multiplications. Falls back to the textbook scheme."""
    rng = random.Random(seed)
    best = textbook(alg.T)
    k = len(alg.generators)
    for attempt in range(tries):
        gens = list(alg.generators)
        if attempt:   # a random change of generators: an invertible mix over xor
            rng.shuffle(gens)
            for _ in range(2 * k):
                i, j = rng.sample(range(k), 2) if k > 1 else (0, 0)
                if i != j:
                    gens[i] ^= gens[j]
        scheme = scheme_from_factors(alg, decompose(gens))
        if scheme is not None and (scheme.rank, scheme.D) < (best.rank, best.D):
            best = scheme
    return best
