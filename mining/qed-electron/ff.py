"""Lean tables for a field of q = p^k elements, for fields too large for route.count.Field (no digit table).

Elements are the whole numbers 0 .. q-1 (the element c_0 + c_1 theta + ... is c_0 + c_1 p + ...), as in
route.count. Kept: exp and log to a generator (int32) and the square sign chi (int8). Memory is about 9 bytes per
element; the transform needs 24 more per element while it runs. Checked against route.count.Field in
`python3 mining/qed-electron/ff.py` (a few seconds).

    Lean(p, k)
    .chi[a]            1, -1, 0: is a a square
    .sq(a)             a^2
    .addc(a, c)        a + c for a whole number c (an element of the prime field)
    .mulc(a, c)        a c for a whole number c prime to p
    .c()               c[u] = number of X != 0 with X + 1/X = u  =  1 + chi(u^2 - 4)
    .conv(d1, d2)      sum over a + b = v of d1[a] d2[b], for every v (one transform; rounded and checked)
    newton_fit(...)    the equation of the numbers at p from the first d/2 power sums, tested on the further sums
"""
import os
import sys
from fractions import Fraction

import numpy as np
import scipy.fft
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from route.count import _irreducible                               # noqa: E402


class Lean:
    def __init__(self, p, k, block=1 << 19):
        self.p, self.k, self.q = p, k, p ** k
        q = self.q
        self.f = _irreducible(p, k) if k > 1 else [0]
        self.weights = p ** np.arange(k, dtype=np.int64)
        factors = list(sp.factorint(q - 1))
        g = None
        for cand in range(1, q):
            v = [(cand // p ** i) % p for i in range(k)]
            if k > 1 and not any(v[1:]):
                continue
            if all(self._pow_single(v, (q - 1) // r) != [1] + [0] * (k - 1) for r in factors):
                g = v
                break
        if g is None:
            raise ValueError("no generator found")
        B = min(block, q - 1)
        base = np.zeros((1, k), dtype=np.int64)
        base[0, 0] = 1
        step = np.array([g], dtype=np.int64)
        while base.shape[0] < B:                                    # base = g^0 .. g^(B-1)
            base = np.concatenate([base, self._polymul(base, step)])
            step = self._polymul(step, step)
        base = base[:B]
        gB = np.array([self._pow_single(g, B)], dtype=np.int64)
        self.exp = np.empty(q - 1, dtype=np.int32)
        mult = np.zeros((1, k), dtype=np.int64)
        mult[0, 0] = 1
        for start in range(0, q - 1, B):
            n = min(B, q - 1 - start)
            self.exp[start:start + n] = (self._polymul(base[:n], mult) @ self.weights).astype(np.int32)
            mult = self._polymul(mult, gB)
        self.log = np.full(q, -1, dtype=np.int32)
        self.log[self.exp] = np.arange(q - 1, dtype=np.int32)
        if (self.log[1:] < 0).any():
            raise ValueError("generator table is wrong")
        self.chi = (1 - 2 * (self.log & 1)).astype(np.int8)          # +1 for even log, -1 for odd
        self.chi[0] = 0

    # ---- single elements as coefficient lists (set-up only)
    def _mul_single(self, a, b):
        k, p = self.k, self.p
        prod = [0] * (2 * k - 1)
        for i in range(k):
            for j in range(k):
                prod[i + j] += a[i] * b[j]
        for m in range(2 * k - 2, k - 1, -1):
            top = prod[m] % p
            for j in range(k):
                prod[m - k + j] -= top * self.f[j]
        return [v % p for v in prod[:k]]

    def _pow_single(self, a, e):
        out = [1] + [0] * (self.k - 1)
        while e:
            if e & 1:
                out = self._mul_single(out, a)
            a = self._mul_single(a, a)
            e >>= 1
        return out

    def _polymul(self, a, b):
        k, p = self.k, self.p
        n = max(a.shape[0], b.shape[0])
        prod = np.zeros((n, 2 * k - 1), dtype=np.int64)
        for i in range(k):
            for j in range(k):
                prod[:, i + j] += a[:, i] * b[:, j]
        prod %= p
        for m in range(2 * k - 2, k - 1, -1):
            top = prod[:, m].copy()
            for j in range(k):
                prod[:, m - k + j] = (prod[:, m - k + j] - top * self.f[j]) % p
        return prod[:, :k]

    # ---- arithmetic on arrays of elements
    def sq(self, a):
        a = np.asarray(a)
        out = self.exp[(2 * self.log[a].astype(np.int64)) % (self.q - 1)]
        return np.where(a == 0, 0, out)

    def addc(self, a, c):
        a = np.asarray(a, dtype=np.int64)
        d0 = a % self.p
        return a - d0 + (d0 + c) % self.p

    def mulc(self, a, c):
        a = np.asarray(a)
        c %= self.p
        if c == 0:
            return np.zeros_like(a)
        out = self.exp[(self.log[a].astype(np.int64) + int(self.log[c])) % (self.q - 1)]
        return np.where(a == 0, 0, out)

    def c(self):
        out = np.empty(self.q, dtype=np.int8)
        for start in range(0, self.q, 1 << 22):                     # in pieces, to keep the working arrays small
            u = np.arange(start, min(start + (1 << 22), self.q), dtype=np.int64)
            out[start:start + len(u)] = 1 + self.chi[self.addc(self.sq(u), -4)]
        return out

    def conv(self, d1, d2=None, as_float=False):
        """sum over a + b = v of d1[a] d2[b] for every v (d2 = d1 when left out). Whole numbers; the rounding is
        checked. as_float=True returns the rounded float array itself (no second copy)."""
        shape = (self.p,) * self.k
        h = scipy.fft.rfftn(np.asarray(d1, dtype=np.float64).reshape(shape), overwrite_x=True)
        if d2 is None:
            h *= h
        else:
            h *= scipy.fft.rfftn(np.asarray(d2, dtype=np.float64).reshape(shape), overwrite_x=True)
        out = scipy.fft.irfftn(h, s=shape, overwrite_x=True).reshape(-1)
        del h
        worst = 0.0
        for start in range(0, self.q, 1 << 22):
            piece = out[start:start + (1 << 22)]
            near = np.rint(piece)
            worst = max(worst, float(np.max(np.abs(piece - near))))
            piece[:] = near
        if worst > 0.2:
            raise ValueError("transform lost precision")
        return out if as_float else out.astype(np.int64)


def newton_fit(sums, degree, weight, p):
    """Fit the equation x^d - e_1 x^(d-1) + ... = 0 of d numbers of size p^(weight/2) to power sums.

    Only the first d/2 sums are used (with the mirror rule e_(d-i) = s p^(weight (d - 2i)/2) e_i, s = +1 or -1);
    every further sum is then predicted and compared. Returns for each sign s a dict with
    'e', 'whole', 'sizes', 'predicted' (the further sums the equation gives), 'tested' (how many further sums were
    given) and 'reproduced' (how many of them the equation reproduces)."""
    d, h = degree, degree // 2
    if d % 2 or len(sums) < h:
        raise ValueError("even degree and at least d/2 sums")
    e = [Fraction(1)]
    for k in range(1, h + 1):
        e.append(sum((-1) ** (i - 1) * e[k - i] * sums[i - 1] for i in range(1, k + 1)) / k)
    out = []
    for sign in (1, -1):
        if (weight * d) % 2:
            continue
        full = list(e) + [None] * h
        ok = True
        for i in range(0, h):
            if (weight * (d - 2 * i)) % 2:
                ok = False
                break
            full[d - i] = sign * Fraction(p) ** (weight * (d - 2 * i) // 2) * full[i]
        if not ok:
            continue
        if sign == -1 and full[h] != 0:
            continue                                               # the middle coefficient must mirror itself
        roots = np.roots([float((-1) ** i * v) for i, v in enumerate(full)])
        size = p ** (weight / 2)
        sizes = bool(np.all(np.abs(np.abs(roots) - size) < 1e-5 * size))
        P = [Fraction(d)]
        for k in range(1, len(sums) + 1):                           # Newton: every power sum from the equation
            s = sum((-1) ** (i - 1) * full[i] * P[k - i] for i in range(1, min(k, d + 1))) if k > 1 else Fraction(0)
            s += (-1) ** (k - 1) * k * full[k] if k <= d else 0
            P.append(s)
        further = list(range(h + 1, len(sums) + 1))
        out.append({"e": [int(v) if v.denominator == 1 else str(v) for v in full[1:]], "sign": sign,
                    "whole": all(v.denominator == 1 for v in full), "sizes": sizes,
                    "tested": len(further), "reproduced": sum(P[k] == sums[k - 1] for k in further),
                    "predicted": [int(P[k]) if P[k].denominator == 1 else str(P[k]) for k in further]})
    return out


def accepted(fits):
    """rule 3 of COUNTING.md: whole coefficients, sizes, and at least one further count reproduced (all given)"""
    return [f for f in fits if f["whole"] and f["sizes"] and f["tested"] >= 1 and f["reproduced"] == f["tested"]]


def show(e):
    """the equation as text from e_1 .. e_d"""
    d = len(e)
    terms = [f"x^{d}"]
    for i, v in enumerate(e, start=1):
        coef = (-1) ** i * v
        if coef == 0:
            continue
        power = d - i
        terms.append(("+ " if coef > 0 else "- ") + f"{abs(coef)}" + ("" if power == 0 else " x" if power == 1 else f" x^{power}"))
    return " ".join(terms) + " = 0"


if __name__ == "__main__":
    from route import count
    for p, k in ((5, 1), (5, 3), (7, 2), (11, 2), (3, 5)):
        F, G = count.Field(p, k), Lean(p, k)
        a = np.arange(F.q)
        # the two fields may use different generators; compare what does not depend on it
        ok = (F.chi == G.chi).all() and (F.c == G.c()).all()
        ok &= (F.mul(a, a) == G.sq(a)).all() and (F.add(a, np.full(F.q, 3 % p)) == G.addc(a, 3)).all()
        ok &= (F.mul(a, np.full(F.q, 2)) == G.mulc(a, 2)).all()
        ok &= (count.convolve(F, [F.c, F.c]) == G.conv(G.c(), G.c())).all()
        print(f"p = {p}, k = {k}: lean tables agree with route.count.Field: {bool(ok)}")
    # newton_fit on a made-up case: numbers 2 +- i sqrt(3) (size sqrt 7, weight 1) and their mirror
    r = [complex(2, 3 ** 0.5), complex(2, -3 ** 0.5), complex(-1, 6 ** 0.5), complex(-1, -6 ** 0.5)]
    sums = [round(sum(x ** j for x in r).real) for j in range(1, 6)]
    print("newton_fit recovers a made-up degree-4 case:", [(f["e"], f["whole"], f["sizes"], f["reproduced"], f["tested"]) for f in newton_fit(sums, 4, 1, 7)])
