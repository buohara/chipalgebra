"""Three curved directions and one flat: (a regular mesh of the 3-sphere) x (the line of time steps).

Vertex field on the product: one flat step factor X, u = X + 1/X, and the equation u = c1 + mu, c1 = 2 + m^2,
mu an eigenvalue of (degree - adjacency) on the vertices of the curved mesh. The count modulo p is
    sum over eigenvalues mu modulo p of  (multiplicity) x (1 + chi((c1 + mu)^2 - 4)),
so a shell with whole mu gives one number of size 1 per prime (a square test), and a pair of conjugate shells
gives two numbers of size 1.

    meshes: 5-cell, 16-cell, 8-cell (tesseract), 24-cell, 600-cell (its vertices are the 120 rotors of the
            binary icosahedral group, and an edge joins two rotors that differ by a turn of 36 degrees)
    for the conjugate shells of the 600-cell: the two numbers at p from counts over p and p^2, the conductor,
    whether the piece is of the holomorphic kind, and its label in the LMFDB

Run time: 1 minute.   python3 sphere3.py
"""
import itertools, json, os, sys
import numpy as np
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import cypari                        # noqa: E402
pari = cypari.pari
pari.allocatemem(10 ** 9)
from route import count, identify    # noqa: E402

PHI = (1 + 5 ** 0.5) / 2


def even_perms(v):
    out = []
    for perm in itertools.permutations(range(4)):
        inversions = sum(perm[i] > perm[j] for i in range(4) for j in range(i + 1, 4))
        if inversions % 2 == 0:
            out.append(tuple(v[i] for i in perm))
    return out


def vertices(name):
    if name == "5-cell":
        return np.eye(5)                                       # the 5 corners of a simplex
    if name == "16-cell":
        return np.vstack([np.eye(4), -np.eye(4)])
    cube = np.array(list(itertools.product((-1, 1), repeat=4)), dtype=float)
    if name == "8-cell":
        return cube
    c24 = np.vstack([np.eye(4), -np.eye(4), cube / 2])
    if name == "24-cell":
        return c24
    pts = set()
    for signs in itertools.product((-1, 1), repeat=3):
        for q in even_perms((signs[0] * PHI / 2, signs[1] / 2, signs[2] / (2 * PHI), 0.0)):
            pts.add(tuple(round(x, 9) for x in q))
    return np.vstack([c24, np.array(sorted(pts))])


def adjacency(V):
    G = V @ V.T
    np.fill_diagonal(G, -9)
    return (np.abs(G - G.max()) < 1e-6).astype(np.int64)


def shells(A):
    """[(eigenvalue of degree - A as a + b sqrt(5), multiplicity)], checked exactly on the whole-number matrix"""
    deg = int(A[0].sum())
    L = deg * np.eye(len(A), dtype=np.int64) - A
    w = np.linalg.eigvalsh(L.astype(float))
    out, i = [], 0
    while i < len(w):
        j = i
        while j < len(w) and abs(w[j] - w[i]) < 1e-7:
            j += 1
        out.append((float(w[i]), j - i))
        i = j
    quads, used = [], set()
    for a, (x, mx) in enumerate(out):
        if a in used:
            continue
        if abs(x - round(x)) < 1e-7:
            quads.append(([1, -int(round(x))], mx)); used.add(a); continue
        for b, (z, mz) in enumerate(out):
            if b > a and b not in used and mz == mx and abs(x + z - round(x + z)) < 1e-7 and abs(x * z - round(x * z)) < 1e-6:
                quads.append(([1, -int(round(x + z)), int(round(x * z))], mx)); used |= {a, b}; break
    prod = np.eye(len(A), dtype=object)
    Lo = L.astype(object)
    for poly, _ in quads:
        f = Lo + poly[1] * np.eye(len(A), dtype=object) if len(poly) == 2 else Lo @ Lo + poly[1] * Lo + poly[2] * np.eye(len(A), dtype=object)
        prod = prod @ f
    exact = not prod.any() and sum(m * (len(p) - 1) for p, m in quads) == len(A)
    return deg, quads, exact


def roots_p(poly, F):
    import curved
    return curved.roots_mod(poly, F)


def numbers(poly, c1, p):
    """sums of the first and second powers of the numbers at p of the shells with mu a root of poly:
    (solutions X over the field of p^k elements) - (number of roots mu in it)"""
    out = []
    for k in (1, 2):
        F = count.Field(p, k)
        rs = roots_p(poly, F)
        out.append(sum(int(F.c[F.add(F.num(c1), r)]) for r in rs) - len(rs))
    return out


if __name__ == "__main__":
    res = {}
    for name in ("5-cell", "16-cell", "8-cell", "24-cell", "600-cell"):
        A = adjacency(vertices(name))
        deg, quads, exact = shells(A)
        res[name] = dict(vertices=len(A), degree=deg, shells=[dict(equation_of_mu=q, multiplicity=m) for q, m in quads],
                         exact=bool(exact))
        print(name, len(A), "vertices, degree", deg, "| shells (equation of mu, multiplicity):", quads, "| exact:", exact)
    # ---- the conjugate shells of the 600-cell along c1
    pieces = {}
    for label, poly in (("2 x 2 and 2' x 2' (4 + 4)", [1, -18, 36]), ("3 x 3 and 3' x 3' (9 + 9)", [1, -20, 80])):
        rows = []
        for c1 in range(-9, 7):
            b, c0 = poly[1], poly[2]
            # X^2 - (c1 + mu) X + 1 over both roots mu: the equation of X over the rationals
            f = f"polresultant(X^2 - ({c1} + m)*X + 1, m^2 + ({b})*m + ({c0}), m)"
            fac = pari(f"factor({f})")
            if int(pari(f"#factor({f})[,1]")) > 1 or int(pari(f"poldegree(factor({f})[1,1])")) < 4:
                rows.append(dict(c1=c1, note="the equation of X splits over the rationals"))
                continue
            D, r1 = pari(f"K = nfinit({f}); [K.disc, K.r1]")
            cond = abs(int(D)) // 5
            kind = {4: "even (both shells outside their bands)", 0: "even (both shells inside their bands)",
                    2: "odd: holomorphic, weight 1 (inside the band of one shell only)"}[int(r1)]
            eul, ok = {}, True
            for p in (7, 11, 13, 17, 19, 23, 29, 31):
                if cond % p == 0 or p == 5:
                    continue
                s1, s2 = numbers(poly, c1, p)
                e2 = (s1 * s1 - s2) // 2
                ok &= abs(e2) == 1 and (s1 * s1 - s2) % 2 == 0
                eul[p] = [1, -s1, e2]
            look = identify.lfunctions(2, 0, {p: eul[p] for p in list(eul)[:3]}, conductor=cond) if cond < 10 ** 5 else None
            rows.append(dict(c1=c1, conductor=cond, real_embeddings=int(r1), kind=kind, factors=eul, size_one=bool(ok),
                             lmfdb=look))
            print(f"  600-cell {label}, c1 = {c1:2d}: conductor {cond}, {kind}, numbers of size 1: {ok}, LMFDB: "
                  f"{[(x['label'], x['instances'][:1]) for x in look] if look else look}")
            sys.stdout.flush()
        pieces[label] = rows
    res["600-cell conjugate shells"] = pieces
    json.dump(res, open(os.path.join(HERE, "sphere3.json"), "w"), indent=1)
