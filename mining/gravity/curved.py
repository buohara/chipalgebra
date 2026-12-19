"""A field on the mesh {N,3} x square net: the equation, the count modulo p, and the pieces.

The field sits on the cells of (mesh of constant curvature) x (flat square net with step factors X3, X4).
Equation on a cell of the curved mesh of dimension k:   u3 + u4 = c + mu,   u = X + 1/X,   c = 4 + m^2,
with mu an eigenvalue of the operator L_k = (grad + div)^2 on the k-cells of the curved mesh (meshes.py).

    kernel_count    the plain count: sum over (X3, X4) modulo p of the number of independent fields
    formula_count   the same from the pieces: sum over eigenvalues mu modulo p of (multiplicity) x N2(c + mu)
    piece_sums      for a pair of conjugate eigenvalues: the sums of powers of the four numbers at p, from counts
                    over p, p^2, p^3

Run time: 1 minute.   python3 curved.py
"""
import json, os, sys
from fractions import Fraction
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
from route import count          # noqa: E402
import meshes                    # noqa: E402

_F = {}


def field(p, k=1):
    if (p, k) not in _F:
        F = count.Field(p, k)
        _F[(p, k)] = (F, count.convolve(F, [F.c] * 2))        # N2[t] = number of (X, Y) with u + v = t
    return _F[(p, k)]


def nullity(A, p):
    """dimension of the kernel of the whole-number matrix A modulo p"""
    A = A.copy() % p
    n, r = A.shape[1], 0
    for col in range(n):
        piv = np.nonzero(A[r:, col])[0]
        if not len(piv):
            continue
        i = r + piv[0]
        A[[r, i]] = A[[i, r]]
        A[r] = (A[r] * pow(int(A[r, col]), -1, p)) % p
        rows = np.nonzero(A[:, col])[0]
        rows = rows[rows != r]
        A[rows] = (A[rows] - np.outer(A[rows, col], A[r])) % p
        r += 1
        if r == A.shape[0]:
            break
    return n - r


def kernel_count(L, c, p):
    """sum over (X3, X4) of dim ker (L - (u3 + u4 - c)) modulo p: every field on the mesh, counted plainly"""
    F, N2 = field(p)
    one = np.eye(L.shape[0], dtype=np.int64)
    return sum(int(N2[s]) * nullity(L - ((s - c) % p) * one, p) for s in range(p) if N2[s])


def roots_mod(poly, F):
    """roots in F of x^2 + b x + c0 or x + b, as elements"""
    if len(poly) == 2:
        return [F.num(-poly[1])]
    _, b, c0 = poly
    D = F.num(b * b - 4 * c0)
    if D == 0:
        return [F.num(-b * pow(2, -1, F.p))]
    if F.chi[D] != 1:
        return []
    s = int(F.sqrt(np.array([D]))[0])
    half = F.num(pow(2, -1, F.p))
    return [int(F.mul(F.add(F.num(-b), s), half)), int(F.mul(F.sub(F.num(-b), s), half))]


def factors(L):
    """[(coefficients of an irreducible factor of the characteristic equation, multiplicity)]"""
    x = sp.Symbol("x")
    cp = sp.Matrix(L.tolist()).charpoly(x).as_expr()
    return [([int(v) for v in sp.Poly(f, x).all_coeffs()], int(m)) for f, m in sp.factor_list(cp)[1]]


def formula_count(fac, c, p):
    F, N2 = field(p)
    total = 0
    for poly, mult in fac:
        for r in roots_mod(poly, F):
            total += mult * int(N2[(c + r) % p])
    return total


def piece_sums(poly, c, p, kmax=3):
    """sums of the first kmax powers of the four numbers at p of the pair of curves u3 + u4 = c + mu, mu a root
    of poly = [1, b, c0]. Count over q = p^k: (roots in the field) x (q - 3) - (solutions)."""
    out = []
    for k in range(1, kmax + 1):
        F, N2 = field(p, k)
        rs = roots_mod(poly, F)
        out.append(len(rs) * (F.q - 3) - sum(int(N2[F.add(F.num(c), r)]) for r in rs))
    return out


if __name__ == "__main__":
    res = {"kernel_check": {}, "pieces": {}}
    # ---- A. the plain count against the pieces, on vertices, edges and faces
    for N in (4, 5, 7):
        m = meshes.mesh(N)
        for kind, L in zip(("vertices", "edges", "faces"), meshes.laplacians(m)):
            fac = factors(L)
            good = bad = 0
            fails = {}
            for p in (3, 5, 7, 11, 13, 17, 19, 23):
                for c in range(p):
                    a, b = kernel_count(L, c, p), formula_count(fac, c, p)
                    if a == b:
                        good += 1
                    else:
                        bad += 1
                        fails.setdefault(p, []).append((c, a, b))
            res["kernel_check"][f"N={N} {kind}"] = dict(equal=good, differ=bad, primes_that_differ=sorted(fails),
                                                        examples={p: v[:3] for p, v in fails.items()})
            print(f"N = {N} {kind}: plain count = pieces in {good} of {good + bad}; differs at p in {sorted(fails)}")
            sys.stdout.flush()
    # ---- B. the four numbers of each pair of conjugate eigenvalues, with one further count as the test
    for name, poly in (("sqrt5: mu^2 - 6 mu + 4 (dodecahedron vertices)", [1, -6, 4]),
                       ("sqrt5: mu^2 - 10 mu + 20 (dodecahedron faces)", [1, -10, 20]),
                       ("sqrt2: mu^2 - 4 mu + 2 (Klein, vertices)", [1, -4, 2]),
                       ("sqrt2: mu^2 - 6 mu + 7 (Klein, vertices)", [1, -6, 7]),
                       ("sqrt17: mu^2 - 7 mu + 8 (Klein, vertices)", [1, -7, 8]),
                       ("sqrt7: mu^2 - 14 mu + 42 (Klein, faces)", [1, -14, 42])):
        passed = tried = 0
        rows = []
        for p in (7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
            for c in (4, 5, 6):
                sums = piece_sums(poly, c, p)
                cands = [x for x in count.numbers_at_prime(sums, 4, 1, p) if x["whole"] and x["sizes"]]
                ok = [x for x in cands if x["checks"]]
                tried += 1
                passed += bool(ok)
                rows.append(dict(p=p, c=c, sums=sums, equation=(ok[0]["e"] if ok else None)))
        res["pieces"][name] = dict(passed=passed, tried=tried, rows=rows)
        print(f"{name}: four numbers of size sqrt p, tested on the count over p^3: {passed} of {tried}")
        print("   not passed:", [(r["p"], r["c"]) for r in rows if r["equation"] is None])
        sys.stdout.flush()
    json.dump(res, open(os.path.join(HERE, "curved.json"), "w"), indent=1)
