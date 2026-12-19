"""A shell of degree 3: six numbers of size sqrt p, from counts, against a curve over a cubic field.

    N = 9, vertices: the three shells that are roots of one cubic (multiplicity 12 each), field of discriminant 564
    Klein's surface, spin 1: the shells mu^3 - 14 mu^2 + 49 mu - 49 = 0 (multiplicity 3 each), field of
    discriminant 49; the three roots together are the spin-1 shell and its two conjugates in other spin sectors

Counts over p, p^2, p^3 fix the six numbers through the mirror symmetry, and the count over p^4 tests them.
PARI gives the same sums from the curve y^2 = x^3 + (t^2 - 8) x^2 + 16 x over the cubic field, t = c + mu.

Run time: 2 minutes.   python3 cubic.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import cypari                        # noqa: E402
pari = cypari.pari
pari.allocatemem(2 * 10 ** 9)
from route import count, identify    # noqa: E402

for _d in (
    """mk3(g, c) = { my(r = polredabs(g, 1), h = r[1], K = nfinit(h), t = c + r[2]); [K, ellinit([0, t^2 - 8, 0, 16, 0], K), h]; }""",
    """sums3(g, c, p, kmax) = { my(v = mk3(g, c), K = v[1], E = v[2], P = idealprimedec(K, p), s = vector(kmax), a, f, q, al);
  for (i = 1, #P, f = P[i].f; a = ellap(E, P[i]); q = p^f; al = polroots(x^2 - a*x + q);
    for (k = 1, kmax, if (k % f == 0, s[k] += f * round(real(al[1]^(k/f) + al[2]^(k/f))))));
  s; }""",
    """info3(g, c) = { my(v = mk3(g, c), K = v[1], E = v[2], N = ellglobalred(E)[1], fa = idealfactor(K, N), j = lift(E.j));
  [idealnorm(K, N), vector(matsize(fa)[1], i, [fa[i,1].p, fa[i,1].f, fa[i,2]]), ellrootno(E), K.disc, v[3],
   vector(3, i, polcoef(j, i - 1))]; }""",
):
    pari(_d.replace(chr(10), ' '))

_F = {}


def field(p, k):
    if (p, k) not in _F:
        F = count.Field(p, k)
        _F[(p, k)] = (F, count.convolve(F, [F.c] * 2))
    return _F[(p, k)]


def roots(F, g):
    """roots in F of x^3 + g2 x^2 + g1 x + g0 (g = [1, g2, g1, g0]), by evaluation at every element"""
    x = np.arange(F.q)
    v = F.add(F.mul(F.add(F.mul(F.add(x, F.num(g[1])), x), F.num(g[2])), x), F.num(g[3]))
    return np.nonzero(v == 0)[0]


def sums(g, c, p, kmax=4):
    out = []
    for k in range(1, kmax + 1):
        F, N2 = field(p, k)
        rs = roots(F, g)
        out.append(len(rs) * (F.q - 3) - int(sum(int(N2[F.add(F.num(c), int(r))]) for r in rs)))
    return out


if __name__ == "__main__":
    res = {}
    cases = {"N = 9, vertices, three conjugate shells (x12 each)": [1, -9, 21, -8],
             "Klein, spin 1 and its conjugates (x3 each)": [1, -14, 49, -49]}
    lad = json.load(open(os.path.join(HERE, "ladder.json")))
    cub9 = [f["factor"] for f in lad["9"]["vertices"] if f["degree"] == 3][0]
    co = [int(v) for v in pari(f"Vec({cub9})")]
    cases["N = 9, vertices, three conjugate shells (x12 each)"] = co
    for name, g in cases.items():
        gs = f"x^3 + ({g[1]})*x^2 + ({g[2]})*x + ({g[3]})"
        ok = tried = eq = 0
        rows = []
        for p in (7, 11, 13, 17, 19, 23, 29, 31):
            for c in (4, 5):
                N, bad, sign, disc, h, j = pari(f"info3({gs}, {c})")
                if int(N) % p == 0 or int(disc) % p == 0:
                    continue
                s = sums(g, c, p)
                cands = [x for x in count.numbers_at_prime(s, 6, 1, p) if x["whole"] and x["sizes"] and x["checks"]]
                tried += 1
                ok += bool(cands)
                eq += [int(v) for v in pari(f"sums3({gs}, {c}, {p}, 4)")] == s
                rows.append(dict(p=p, c=c, sums=s, equation=cands[0]["e"] if cands else None))
        strip = []
        for c in range(-8, 9):
            N, bad, sign, disc, h, j = pari(f"info3({gs}, {c})")
            strip.append(dict(c=c, conductor_norm=int(N), bad=[[int(v) for v in b] for b in bad], sign=int(sign)))
        res[name] = dict(cubic=g, field_disc=int(disc), field_polynomial=str(h), six_numbers_pass=f"{ok} of {tried}",
                         counts_equal_curve=f"{eq} of {tried}", rows=rows, strip=strip)
        print(f"{name}: cubic {gs}, field disc {int(disc)} ({h}); six numbers of size sqrt p pass the count over p^4 at {ok} of {tried}; "
              f"counts over p..p^4 = curve over the cubic field at {eq} of {tried}")
        print("   strip (c, norm, sign):", [(r["c"], r["conductor_norm"], r["sign"]) for r in strip])
        sys.stdout.flush()
    json.dump(res, open(os.path.join(HERE, "cubic.json"), "w"), indent=1)
