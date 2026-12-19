"""Counting toolkit: fast counts of solutions over fields of p^k elements, and the numbers at each prime.

Plain enumeration of n step factors costs p^(kn) and stops early. The tools here are the ways round it that
have been checked in this repository. COUNTING.md says when to use each.

    Field(p, k)        the field of q = p^k elements with tables: every operation is a table lookup on arrays
    Field.c            c[u] = number of X != 0 with X + 1/X = u         (work in u, not in X)
    Field.chi          chi[a] = 1, -1, 0: is a a square
    Field.sqrt(a)      one square root, for arrays
    value_counts       how often a function of one step factor takes each value
    convolve           number of ways to reach each total with independent pieces (one Fourier transform)
    convolve_product   the same for a product of independent pieces (one transform over the powers of a generator)
    numbers_at_prime   the equation of the numbers at p, from counts over p, p^2, ...: half the counts fix it
                       through the mirror symmetry of the numbers, and every further count tests it
    euler_factor       the earlier form of numbers_at_prime, kept for the scripts that use it; it cannot test itself
    torus_count        plain enumeration in chunks, for checking the fast routes at small p
    ap_table           a_p(t) for every t modulo p of a family of genus-one curves, from PARI, with no enumeration

Elements of the field are the whole numbers 0 .. q-1: the element c_0 + c_1 theta + ... is c_0 + c_1 p + ...,
so 0 .. p-1 are the numbers modulo p inside the larger field.
"""
import itertools
from fractions import Fraction

import numpy as np
import scipy.fft
import sympy as sp

LD = np.longdouble


def _irreducible(p, k):
    x = sp.Symbol("x")
    for tail in itertools.product(range(p), repeat=k):
        if tail[0] and sp.Poly(x ** k + sum(c * x ** j for j, c in enumerate(tail)), x, modulus=p).is_irreducible:
            return list(tail)
    raise ValueError("no irreducible polynomial found")


class Field:
    def __init__(self, p, k=1):
        if p == 2:
            raise ValueError("odd primes only")
        self.p, self.k, self.q = p, k, p ** k
        q = self.q
        self.f = _irreducible(p, k) if k > 1 else [0]
        self.weights = p ** np.arange(k, dtype=np.int64)
        self.digits = (np.arange(q, dtype=np.int64)[:, None] // self.weights) % p
        self._tables()

    # ---- arithmetic on coefficient rows, used only to build the tables
    def _polymul(self, a, b):
        k, p = self.k, self.p
        prod = np.zeros((max(a.shape[0], b.shape[0]), 2 * k - 1), dtype=np.int64)
        for i in range(k):
            for j in range(k):
                prod[:, i + j] += a[:, i] * b[:, j]
        prod %= p
        for m in range(2 * k - 2, k - 1, -1):
            top = prod[:, m].copy()
            for j in range(k):
                prod[:, m - k + j] = (prod[:, m - k + j] - top * self.f[j]) % p
        return prod[:, :k]

    def _tables(self):
        p, k, q = self.p, self.k, self.q
        rng = np.random.default_rng(p * 1000 + k)
        one = np.zeros((1, k), dtype=np.int64)
        one[0, 0] = 1
        for attempt in range(200):
            g = rng.integers(0, p, size=(1, k)).astype(np.int64)
            if k > 1 and attempt < p:
                g = np.zeros((1, k), dtype=np.int64)
                g[0, 0], g[0, 1] = attempt, 1                 # theta + a first
            if not g.any():
                continue
            powers, step = one.copy(), g.copy()               # powers = g^0 .. g^(m-1), step = g^m
            while powers.shape[0] < q - 1:
                powers = np.concatenate([powers, self._polymul(powers, step)])
                step = self._polymul(step, step)
            exp = powers[:q - 1] @ self.weights
            if len(np.unique(exp)) == q - 1:                  # g generates every element but 0
                break
        else:
            raise ValueError("no generator found")
        self.exp = exp.astype(np.int64)
        self.log = np.zeros(q, dtype=np.int64)
        self.log[self.exp] = np.arange(q - 1)
        self.chi = np.where(self.log % 2 == 0, 1, -1).astype(np.int64)
        self.chi[0] = 0
        x = np.arange(1, q)
        self.c = np.bincount(self.add(x, self.inv(x)), minlength=q).astype(np.int64)

    # ---- arithmetic on arrays of elements
    def add(self, a, b):
        return ((self.digits[a] + self.digits[b]) % self.p) @ self.weights

    def neg(self, a):
        return ((-self.digits[a]) % self.p) @ self.weights

    def sub(self, a, b):
        return ((self.digits[a] - self.digits[b]) % self.p) @ self.weights

    def mul(self, a, b):
        a, b = np.asarray(a), np.asarray(b)
        out = self.exp[(self.log[a] + self.log[b]) % (self.q - 1)]
        return np.where((a == 0) | (b == 0), 0, out)

    def inv(self, a):
        return self.exp[(-self.log[a]) % (self.q - 1)]

    def pow(self, a, e):
        a = np.asarray(a)
        out = self.exp[(self.log[a] * (e % (self.q - 1))) % (self.q - 1)]
        return np.where(a == 0, 0 if e else 1, out)

    def sqrt(self, a):
        """one square root where chi = 1 (0 for 0); meaningless where chi = -1"""
        a = np.asarray(a)
        return np.where(a == 0, 0, self.exp[(self.log[a] // 2) % (self.q - 1)])

    def num(self, n):
        """the whole number n as an element (n modulo p)"""
        return int(n) % self.p

    def frac(self, t):
        """the fraction t as an element; its denominator must be prime to p"""
        t = Fraction(t)
        return t.numerator * pow(t.denominator, -1, self.p) % self.p

    # ---- transforms over the additive group
    def shape(self):
        return (self.p,) * self.k                             # axis 0 is c_(k-1), the last axis is c_0


def value_counts(F, func):
    """d[v] = number of X != 0 with func(X) = v; func takes and returns arrays of elements"""
    x = np.arange(1, F.q)
    return np.bincount(func(x), minlength=F.q).astype(np.int64)


def _round(rest, total, n):
    """whole numbers rest + total / n, with the plain average total / n kept exact"""
    a0, a1 = divmod(total, n)
    x = rest + LD(a1) / LD(n)
    near = np.rint(x)
    if abs(a0) > 2 ** 62 or float(np.max(np.abs(x))) > 2.0 ** 62 or float(np.max(np.abs(x - near))) > 0.1:
        raise ValueError("transform lost precision; use a smaller field or split the sum")
    return near.astype(np.int64) + a0


def convolve(F, pieces):
    """N[v] = number of ways to choose one value from each piece with total v, weighted by the pieces' counts.
    pieces: arrays of length q (for example F.c). Exact: the average is carried as a whole number, the rest is
    rounded, and the rounding is checked. Pieces that are not whole numbers are transformed as they are."""
    arrays = [np.asarray(d) for d in pieces]
    whole = all(np.issubdtype(d.dtype, np.integer) for d in arrays)
    hat, total = None, 1
    for d in arrays:
        h = scipy.fft.fftn(d.astype(LD).reshape(F.shape()))
        hat = h if hat is None else hat * h
        total = total * int(d.sum()) if whole else 0
    if whole:
        hat[(0,) * F.k] = 0
    return _round(scipy.fft.ifftn(hat).real.reshape(-1), total, F.q)


def convolve_product(F, pieces):
    """N[v] = number of ways to choose one value from each piece with PRODUCT v, for an equation such as
    u1 u2 u3 = t. The nonzero elements are the powers of one generator, so a product is a sum of exponents and one
    transform of length q - 1 gives every t at once. N[0] counts the choices with at least one zero."""
    arrays = [np.asarray(d) for d in pieces]
    hat, total, nonzero = None, 1, 1
    for d in arrays:
        h = scipy.fft.fft(d[F.exp].astype(LD))
        hat = h if hat is None else hat * h
        total *= int(d.sum())
        nonzero *= int(d[1:].sum())
    hat[0] = 0
    N = np.zeros(F.q, dtype=np.int64)
    N[F.exp] = _round(scipy.fft.ifft(hat).real, nonzero, F.q - 1)
    N[0] = total - nonzero
    return N


def euler_factor(sums, degree, weight, p):
    """The equation x^d - e_1 x^(d-1) + e_2 x^(d-2) - ... = 0 whose roots are the d numbers at p.

    Kept for the scripts that use it. Its 'checks' has nothing to test when the number of sums is between d / 2
    and d, and a wrong degree then passes the size test more often than not. New work uses numbers_at_prime.

    sums: the sums of the first, second, ... powers of the numbers (from counts over p, p^2, ...). At least
    ceil(d / 2) of them are needed: the numbers are mirrored (x and p^weight / x both occur), which fixes the other
    half of the coefficients up to one sign. Returns the list of candidates {'e': [e_1..e_d], 'sign': s,
    'sizes': all roots have size p^(weight/2), 'whole': whole coefficients, 'checks': further sums reproduced}."""
    d, m = degree, len(sums)
    if 2 * m < d:
        raise ValueError(f"need at least {(d + 1) // 2} power sums")
    e = [Fraction(1)]
    for k in range(1, min(m, d) + 1):
        e.append(sum((-1) ** (i - 1) * e[k - i] * sums[i - 1] for i in range(1, k + 1)) / k)
    out = []
    for sign in ((1,) if m >= d else (1, -1)):
        full = list(e) + [None] * (d - len(e) + 1)
        ok = True
        for i in range(0, d + 1):
            j = d - i
            if full[j] is None and i < len(e) and full[i] is not None:
                if (weight * (d - 2 * i)) % 2:
                    ok = False
                    break
                # e_(d-i) = (sign of e_d) p^(weight (d - 2i) / 2) e_i, with e_d = s p^(weight d / 2)
                full[j] = sign * Fraction(p) ** (weight * (d - 2 * i) // 2) * full[i]
        if not ok or any(v is None for v in full):
            continue
        poly = [float((-1) ** i * v) for i, v in enumerate(full)]
        roots = np.roots(poly)
        size = p ** (weight / 2)
        sizes = bool(np.all(np.abs(np.abs(roots) - size) < 1e-6 * size))
        checks = True
        P = [None] + [Fraction(s) for s in sums]
        for k in range(1, m + 1):                             # Newton's rule for every given sum, with e_j = 0 past d
            lhs = sum((-1) ** (i - 1) * (full[k - i] if k - i <= d else 0) * P[i] for i in range(1, k + 1))
            rhs = k * full[k] if k <= d else 0
            checks &= lhs == rhs
        out.append({"e": [int(v) if v.denominator == 1 else v for v in full[1:]], "sign": sign, "sizes": sizes,
                    "whole": all(v.denominator == 1 for v in full), "checks": bool(checks)})
    return out


def numbers_at_prime(sums, degree, weight, p):
    """The equation of the d numbers at p, with a test. Use this in place of euler_factor.

    The first floor(d / 2) sums and the mirror symmetry (x and p^weight / x both occur) fix the equation up to one
    sign. Every further sum is then tested against it. Returns the candidates {'e': [e_1..e_d], 'sign', 'whole',
    'sizes', 'tested': number of further sums, 'checks': all of them reproduced, or None when there were none}.
    A candidate with 'checks' None is not a result: a wrong degree passes the other tests more often than not."""
    d, m, h = degree, len(sums), degree // 2
    if m < max(h, 1):
        raise ValueError(f"need at least {max(h, 1)} power sums")
    P = [Fraction(x) for x in sums]
    e = [Fraction(1)]
    for k in range(1, h + 1):
        e.append(sum((-1) ** (i - 1) * e[k - i] * P[i - 1] for i in range(1, k + 1)) / k)
    out = []
    for sign in (1, -1):
        full = list(e)
        for j in range(h + 1, d + 1):
            i = d - j
            if (weight * (d - 2 * i)) % 2:
                full = None
                break
            full.append(sign * Fraction(p) ** (weight * (d - 2 * i) // 2) * full[i])
        if full is None or (d % 2 == 0 and sign == -1 and full[h] != 0):
            continue
        pred = []                                             # the sums the candidate gives, by Newton's rule
        for k in range(1, m + 1):
            x = k * (full[k] if k <= d else 0)
            x -= sum((-1) ** (i - 1) * (full[k - i] if k - i <= d else 0) * pred[i - 1] for i in range(1, k))
            pred.append((-1) ** (k - 1) * x)
        tested = m - h
        roots = np.roots([float((-1) ** i * v) for i, v in enumerate(full)])
        size = p ** (weight / 2)
        out.append({"e": [int(v) if v.denominator == 1 else v for v in full[1:]], "sign": sign,
                    "whole": all(v.denominator == 1 for v in full),
                    "sizes": bool(np.all(np.abs(np.abs(roots) - size) < 1e-3 * size)), "tested": tested,
                    "checks": all(pred[k] == P[k] for k in range(h, m)) if tested else None})
    return out


def torus_count(f, p, n, chunk=1 << 22):
    """number of (X_1..X_n), all nonzero modulo p, with f(X_1, ..., X_n) = 0 modulo p. f takes n int64 arrays and
    returns an int64 array (it must reduce modulo p itself). Plain enumeration: (p-1)^n evaluations."""
    side = p - 1
    total, count = side ** n, 0
    for start in range(0, total, chunk):
        idx = np.arange(start, min(start + chunk, total), dtype=np.int64)
        xs = [(idx // side ** j) % side + 1 for j in range(n)]
        count += int(np.count_nonzero(f(*xs) % p == 0))
    return count


def ap_table(ell, p, var="t"):
    """a_p of the curve at every t modulo p for a family of genus-one curves given by its PARI a-invariants in t
    (Family.ell). Entries are None where the curve is singular modulo p. No enumeration: PARI's point count."""
    import cypari
    pari = cypari.pari
    out = []
    for t in range(p):
        try:
            E = pari(f"ellinit(subst({ell}, {var}, Mod({t}, {p})))")
            out.append(int(pari.ellap(E)) if len(E) > 5 else None)
        except Exception:
            out.append(None)
    return out
