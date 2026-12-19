"""The pieces of the count that are identified, checked against counts.json (Langlands, Galois, Fourier).

The count for block c at mass M is N = sum_j binom(3, j) (T[j][0] + T[j][1](M)) (su2count.py). This script checks,
at every prime 5 <= p < 3000 that is good for the piece (p < 400 for the genus-3 curve) and over fields of p^k
elements (the list in collect.py), the formulas below. chi is the square test, a_q(E) the number of a curve, f the weight-4 form 96.4.a.b.

Block A, c = 12 (the vertex doublet, and half of the real field):
  T[0][0]    = q^3 - q                                                   the quadric itself
  T[1][0]    = -q^2 - q - q a(E1)                    E1: y^2 = (x^2-4)(x^2-12)                       96.a
  T[2][0]    = -chi(-1)(q+1) - 2q a(Ea) - chi(-1) q a(Eb)
                                                     Ea: y^2 = x(x-4)(x-8)                           32.a
                                                     Eb: y^2 = x(x-4)(x-8)(x-12)                     24.a
  T[3][0]    = q^2 - 8q - 1 - 3chi(-1)(q+1) - 2q a(E32) - a(f)
                                                     E32: y^2 = x^3 - 6x^2 + x                       32.a
                                                     f: weight 4, level 96                           96.4.a.b
  T[0][1](M) = -q^2 - q - q a(E_M)                   E_M: y^2 = ((x-M)^2-4)(x^2-48)                  1872.d at M = 8
  T[1][1](M) = -chi(-3)(q+1) - q chi(-3) t(C_M)      C_M: y^2 = -(t^4-30t^2+9)((M+4)t^2-12t+3M-24)((M+8)t^2-12t+3M-12)
                                                     genus 3, six numbers of size sqrt p
  T[2][1](M), T[3][1](M)                             not identified: the new pieces
Block B, c = 20 (the other half of the real field):
  T[0][0], T[1][0], T[2][0], T[0][1] as above with 12 -> 20 (and 8 -> 16, 48 -> 80)      40.a, 48.a, 15.a, 4400.c
  T[3][0]    = -1 - q - 3q a(E') - 3chi(-1)(q+1) - 3chi(-1) q a(E'') - 2chi(-1) q a(E48) - (four numbers W)
               E': y^2 = x(x-4)(x-12) (96.a), E'': y^2 = x(x-4)(x-12)(x-16) (48.a), E48: y^2 = x^3-14x^2+x (48.a)
               W: four numbers of size p^(3/2) at each prime; their equation is printed.

Where the formulas come from: sum over one variable at a time on the quadric. A plane section of a quadric
is a quadric, so each sum over a section is q^n plus a square test, and what remains is a curve. For T[3][0] the
substitution v = u^2 turns the sum into a fourfold additive sum, which is a third moment of Kloosterman sums
twisted by chi; the moment splits as Sym^3 plus 2q times the sum itself.

Run:  python3 mining/su2-background/pieces.py            (about 1 minute; needs counts.json from collect.py)
      python3 mining/su2-background/pieces.py --lmfdb    (adds the LMFDB lookups, about 1 minute more)
"""
import json
import os
import sys

import cypari

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import su2count as S  # noqa: E402
from route import count, identify  # noqa: E402

pari = cypari.pari
pari.allocatemem(10 ** 9)
DB = json.load(open(os.path.join(HERE, "counts.json")))
WINDOW = list(range(-12, 13))
G3_LIMIT = 400


def chi(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def power_sums(a, n, K):
    """sums of k-th powers of the two numbers with sum a and product n, k = 1..K"""
    s = [2, a]
    for _ in range(2, K + 1):
        s.append(a * s[-1] - n * s[-2])
    return s[1:]


class Curve:
    def __init__(self, eq):
        self.E = pari(f"ellminimalmodel(ellinit(ellfromeqn({eq})))")
        self.N = int(pari.ellglobalred(self.E)[0])
        self.ainvs = [int(self.E[i]) for i in range(5)]

    def a(self, p, k=1):
        return power_sums(int(pari.ellap(self.E, p)), p, k)[k - 1]

    def good(self, p):
        return self.N % p != 0


def curve_M(M, c):
    return Curve(f"y^2-((x-({M}))^2-4)*(x^2-{4 * c})")


def genus3_poly(M):
    return f"-(t^4-30*t^2+9)*(({M}+4)*t^2-12*t+3*({M})-24)*(({M}+8)*t^2-12*t+3*({M})-12)"


def genus3_sums(M, p, K):
    """sums of k-th powers of the six numbers of C_M at p, or None at a bad prime"""
    try:
        cp = pari(f"hyperellcharpoly(Mod(1,{p})*({genus3_poly(M)}))")
    except Exception:
        return None
    if int(pari.poldegree(cp)) != 6:
        return None
    e = [(-1) ** i * int(pari.polcoef(cp, 6 - i)) for i in range(7)]       # elementary symmetric functions
    P = []
    for k in range(1, K + 1):
        v = sum((-1) ** (i - 1) * (e[i] if i <= 6 else 0) * P[k - i - 1] for i in range(1, k))
        v += (-1) ** (k - 1) * k * (e[k] if k <= 6 else 0)
        P.append(v)
    return P


# ---- the weight-4 form: the newform of level 96 with a_5 = 2, a_7 = -12
pari("mf96 = mfinit([96,4],0); B96 = mfeigenbasis(mf96);")
nforms = int(pari("#B96"))
F96 = None
for i in range(1, nforms + 1):
    co = pari(f"mfcoefs(B96[{i}], 3000)")
    try:
        if int(co[5]) == 2 and int(co[7]) == -12 and int(co[11]) == -60:
            F96 = [int(x) for x in co]
    except Exception:
        pass
assert F96 is not None


def a_f96(p, k=1):
    return power_sums(F96[p], p ** 3, k)[k - 1]


E1 = {12: Curve("y^2-(x^2-4)*(x^2-12)"), 20: Curve("y^2-(x^2-4)*(x^2-20)")}
EA = {12: Curve("y^2-x*(x-4)*(x-8)"), 20: Curve("y^2-x*(x-4)*(x-16)")}
EB = {12: Curve("y^2-x*(x-4)*(x-8)*(x-12)"), 20: Curve("y^2-x*(x-4)*(x-20)*(x-16)")}
E32 = Curve("y^2-(x^3-6*x^2+x)")
E48 = Curve("y^2-(x^3-14*x^2+x)")
EP = Curve("y^2-x*(x-4)*(x-12)")
EPP = Curve("y^2-x*(x-4)*(x-16)*(x-12)")


def formulas(c, p, k, M):
    """predicted values {name: number or None (bad prime)} over the field of p^k elements"""
    q = p ** k
    m1, m3 = chi(-1, p) ** k, chi(-3, p) ** k
    out = {"T00": q ** 3 - q if (c % p) else None}
    out["T10"] = -q * q - q - q * E1[c].a(p, k) if E1[c].good(p) else None
    ok = EA[c].good(p) and EB[c].good(p)
    out["T20"] = -m1 * (q + 1) - 2 * q * EA[c].a(p, k) - m1 * q * EB[c].a(p, k) if ok else None
    if c == 12:
        out["T30"] = q * q - 8 * q - 1 - 3 * m1 * (q + 1) - 2 * q * E32.a(p, k) - a_f96(p, k) if p > 3 else None
    EM = curve_M(M, c)
    out["T01"] = -q * q - q - q * EM.a(p, k) if EM.good(p) else None
    if c == 12 and p < G3_LIMIT:                                           # PARI's count for genus 3 costs about p
        g = genus3_sums(M, p, k)
        out["T11"] = -m3 * (q + 1) - q * m3 * g[k - 1] if g is not None else None
    return out


def W20(p, k, T30):
    """the four numbers of block B: minus their k-th power sum, from the measured T[3][0]"""
    q = p ** k
    m1 = chi(-1, p) ** k
    return T30 + 1 + q + 3 * q * EP.a(p, k) + 3 * m1 * (q + 1) + 3 * m1 * q * EPP.a(p, k) + 2 * m1 * q * E48.a(p, k)


if __name__ == "__main__":
    print("the curves")
    names = (("E1 (c = 12)", E1[12]), ("Ea (c = 12)", EA[12]), ("Eb (c = 12)", EB[12]), ("E32", E32),
             ("E_M, M = 8 (c = 12)", curve_M(8, 12)), ("E1 (c = 20)", E1[20]), ("Ea (c = 20)", EA[20]),
             ("Eb (c = 20)", EB[20]), ("E'", EP), ("E''", EPP), ("E48", E48), ("E_M, M = 8 (c = 20)", curve_M(8, 20)))
    for name, E in names:
        line = f"   {name:22s} conductor {E.N:5d}  minimal model {E.ainvs}"
        if "--lmfdb" in sys.argv:
            r = identify.curve(E.ainvs, E.N)
            line += f"  LMFDB {r.get('label')}  cm {r.get('cm')}"
        print(line)

    print("formulas at the primes 5 <= p < 3000, M = 8 (and M = 3, 5 for the pieces that depend on M)")
    primes = sorted(int(p) for p in DB["12"])
    for c in (12, 20):
        tally = {}
        for p in primes:
            rec = DB[str(c)][str(p)]
            for M in (8, 3, 5):
                pred = formulas(c, p, 1, M)
                got = {"T00": rec["T0"][0], "T10": rec["T0"][1], "T20": rec["T0"][2], "T30": rec["T0"][3],
                       "T01": rec["T1"][0][WINDOW.index(M)], "T11": rec["T1"][1][WINDOW.index(M)]}
                for name, v in pred.items():
                    if M != 8 and name not in ("T01", "T11"):
                        continue
                    key = name if name not in ("T01", "T11") else f"{name}(M={M})"
                    t = tally.setdefault(key, [0, 0, []])
                    if v is None:
                        t[2].append(p)
                    else:
                        t[1] += 1
                        t[0] += v == got[name]
        print(f"   block c = {c}:")
        for key, (ok, tried, bad) in tally.items():
            print(f"      {key:10s} holds at {ok} of {tried} primes; left out as bad: {bad}")

    print("the same over fields of p^k elements (M = 8)")
    for c in (12, 20):
        ok = tried = 0
        for key, rec in sorted(DB["powers"].items()):
            p, k = (int(x) for x in key.split("^"))
            pred = formulas(c, p, k, 8)
            got = {"T00": rec[str(c)]["T0"][0], "T10": rec[str(c)]["T0"][1], "T20": rec[str(c)]["T0"][2],
                   "T30": rec[str(c)]["T0"][3], "T01": rec[str(c)]["T1"][0], "T11": rec[str(c)]["T1"][1]}
            for name, v in pred.items():
                if v is not None:
                    tried += 1
                    ok += v == got[name]
                    if v != got[name]:
                        print("      differs:", c, key, name, v, got[name])
        print(f"   block c = {c}: {ok} of {tried} values agree (fields {sorted(DB['powers'], key=lambda s: tuple(map(int, s.split('^'))))[-1]} and smaller)")

    print("block B: the four numbers W of T[3][0] at each prime (sums over p, p^2 fix the equation; p^3.. are checks)")
    eulers = {}
    for p in (7, 11, 13, 17, 19, 23):
        ks = sorted(int(key.split("^")[1]) for key in DB["powers"] if key.split("^")[0] == str(p))
        sums = [-W20(p, k, DB["powers"][f"{p}^{k}"]["20"]["T0"][3]) for k in ks]
        cands = [r for r in count.euler_factor(sums, 4, 3, p) if r["sizes"] and r["whole"] and r["checks"]]
        best = count.euler_factor(sums[:2], 4, 3, p)
        best = [r for r in best if r["sizes"] and r["whole"]]
        agree = [r["e"] for r in best] == [r["e"] for r in cands]
        e = cands[0]["e"] if cands else None
        eulers[p] = e
        print(f"   p = {p}: x^4 - ({e[0]}) x^3 + ({e[1]}) x^2 - ({e[2]}) x + {e[3]} = 0; sizes p^(3/2): True;"
              f" fixed by the first two sums and reproduces the {len(sums) - 2} further: {agree}")
    print("block A at these primes: T[3][0] has the two numbers of 96.4.a.b in place of the four (table above)")

    print("genus-3 curve C_8: its six numbers do not split over the rationals")
    for p in (7, 11, 17, 19, 31):
        cp = pari(f"hyperellcharpoly(Mod(1,{p})*({genus3_poly(8)}))")
        print(f"   p = {p}: {cp}   irreducible: {int(pari.polisirreducible(cp)) == 1}")

    if "--lmfdb" in sys.argv:
        print("LMFDB")
        rows = identify.newforms(4, 96)
        for r in rows or []:
            hit = r["traces"][4] == 2 and r["traces"][6] == -12 and r["traces"][10] == -60
            print(f"   {r['label']}: a_5, a_7, a_11, a_13 = {r['traces'][4]}, {r['traces'][6]}, {r['traces'][10]},"
                  f" {r['traces'][12]}" + ("   <- the form in T[3][0], c = 12" if hit else ""))
        fac = lambda e: [1, -e[0], e[1], -e[2], e[3]]
        res = identify.lfunctions(4, 3, {7: fac(eulers[7]), 11: fac(eulers[11])})
        print("   four numbers W of block B (degree 4, weight 3), searched by the factors at 7 and 11:", res)
        g7 = pari(f"hyperellcharpoly(Mod(1,7)*({genus3_poly(8)}))")
        g11 = pari(f"hyperellcharpoly(Mod(1,11)*({genus3_poly(8)}))")
        f7 = [int(pari.polcoef(g7, 6 - i)) * chi(-3, 7) ** i for i in range(7)]
        f11 = [int(pari.polcoef(g11, 6 - i)) * chi(-3, 11) ** i for i in range(7)]
        res = identify.lfunctions(6, 1, {7: f7, 11: f11})
        print("   six numbers of the genus-3 curve twisted by -3 (degree 6, weight 1), factors at 7 and 11:", res)
