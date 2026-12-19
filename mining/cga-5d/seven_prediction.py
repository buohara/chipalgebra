"""A prediction read from the rows of the 3D and 5D meshes, checked on the 7D mesh.

The 3D and 5D rows (null_cells.py part 3, free_row.py parts 3 and 7) share three regularities on a mesh of n
dimensions, n odd, with special values v = 2n - 4j (j minus signs among the n directions):
    (a) the product of the n numbers is s p^(n(n-1)/2), s = (prod over special values of (M - v) / p), and
        s p^((n-1)/2) is one of the numbers;
    (b) a hidden set of 2^((n-1)/2) numbers lies behind them: T = (sum over k <= (n-1)/2 of the k-th elementary
        symmetric function of the twisted, normalised numbers), scaled to a whole number, is d t^2;
    (c) the class d is the product over the pairs +-v with ((M^2 - v^2) / p) = -1 of j! (n - j)!, up to squares.
        3D: 3! = 6 and 1! 2! = 2.   5D: 5! = 30, 1! 4! = 6, 2! 3! = 3 (up to squares).

Prediction for n = 7, written before the count was run: special values +-14, +-10, +-6, +-2; seven numbers of size
p^3 at every other M; product s p^21 with s = ((M^2-196)(M^2-100)(M^2-36)(M^2-4) / p); s p^3 among them;
T = p^6 + s p^3 e1 + e2 + s e3 / p^3 = d t^2 with d = 35^[..196..] 5^[..100..] 15^[..36..] 1^[..4..] up to squares
(7! = 35, 1! 6! = 5, 2! 5! = 15, 3! 4! = 1 up to squares).

Count: the piece that is new in 7 dimensions, B7 = (-1 - sum over b != 0 of S7(g(b)) e(-bM)) / q, over p, .., p^4.
Four counts fix e1 .. e4; the mirror symmetry gives the rest up to the sign s, and e4 = s p^3 e3 is a check that the
fourth count did not have to satisfy.

Run:  python3 mining/cga-5d/seven_prediction.py      about 10 seconds
"""
import json
import os

import numpy as np
import scipy.fft
import sympy as sp

import engine
from engine import count

SP7 = engine.special(7)


def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def sqfree(n):
    r = 1
    for q, e in sp.factorint(abs(n)).items():
        if e % 2:
            r *= q
    return r if n > 0 else -r


def sizes_exact(e, p, weight):
    """all roots of x^d - e1 x^(d-1) + ... have size p^(weight/2): factor first, so that repeated roots do no harm.
    count.euler_factor tests the sizes with numpy.roots, which loses accuracy on repeated roots (7D, M = 0)."""
    x = sp.Symbol("x")
    d = len(e)
    poly = sp.Poly(x ** d + sum((-1) ** (i + 1) * e[i] * x ** (d - 1 - i) for i in range(d)), x)
    size = sp.Float(p) ** (sp.Rational(weight, 2))
    return all(abs(abs(r) - size) < 1e-9 * size for f, k in poly.factor_list()[1] for r in f.nroots(n=30))


def b7(p, k):
    path = os.path.join(engine.CACHE, f"seven_{p}_{k}.json")
    if os.path.exists(path):
        return json.load(open(path))
    F = engine.field(p, k)
    q = F.q
    g = engine._g(F)
    S = [np.ones_like(g), g.copy()]
    for n in range(2, 8):
        S.append(g * S[-1] - q * S[-2])
    T = S[7].copy()
    T[(0,) * k] = 0
    v = T.sum(axis=tuple(range(k - 1))) if k > 1 else T
    B = (-1 - scipy.fft.fft(v).real) / q
    if float(np.max(np.abs(B - np.rint(B)))) > 1e-2:
        raise ValueError(f"p = {p}, k = {k}: transform lost precision")
    out = [int(t) for t in np.rint(B)]
    json.dump(out, open(path, "w"))
    return out


def main():
    cases = fits = signs = roots = classes = tested = 0
    seen = set()
    used = []
    for p in (11, 13, 17, 19):
        try:
            B = [b7(p, k) for k in (1, 2, 3, 4)]
        except ValueError as err:
            print(f"   {err}; prime left out")
            continue
        used.append(p)
        for M in range(p):
            if any((M - v) % p == 0 for v in SP7):
                continue
            cases += 1
            P = [B[k][M] for k in range(4)]
            c = [c for c in count.euler_factor(P, 7, 6, p) if c["whole"] and c["e"][3] == c["sign"] * p ** 3 * c["e"][2]
                 and (c["sizes"] or sizes_exact(c["e"], p, 6))]
            if len(c) != 1:
                continue
            fits += 1
            e, s = c[0]["e"], c[0]["sign"]
            k14, k10, k6, k2 = (leg(M * M - v * v, p) for v in (14, 10, 6, 2))
            signs += s == k14 * k10 * k6 * k2
            x = sp.Symbol("x")
            poly = sp.Poly(x ** 7 + sum((-1) ** (i + 1) * e[i] * x ** (6 - i) for i in range(7)), x)
            roots += poly.eval(s * p ** 3) == 0
            assert e[2] % p ** 3 == 0
            T = p ** 6 + s * p ** 3 * e[0] + e[1] + s * e[2] // p ** 3
            if T:
                tested += 1
                d = sqfree(T)
                seen.add(d)
                classes += d == sqfree(35 ** (k14 < 0) * 5 ** (k10 < 0) * 15 ** (k6 < 0))
    print(f"seven numbers of size p^3 with whole coefficients and e4 = s p^3 e3: {fits} of {cases} good cases (p = {used})")
    print(f"s = ((M^2-196)(M^2-100)(M^2-36)(M^2-4) / p): {signs} of {fits};  s p^3 is one of the seven: {roots} of {fits}")
    print(f"T = d t^2 with d = 35^[(M^2-196 / p) = -1] 5^[(M^2-100 / p) = -1] 15^[(M^2-36 / p) = -1] up to squares: {classes} of {tested} cases with T != 0")
    print(f"classes d seen: {sorted(seen)}")


if __name__ == "__main__":
    main()
