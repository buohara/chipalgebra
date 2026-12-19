"""Task 3: the three numbers at each prime for the pcu, bcu and fcu families, what they are built from, and the
conductor part.

Split of the count. Over the field of q = p^k elements, with chi the square test of q,

    pcu   N = q^2 + (-3 + 2 chi(t^2-4) + chi((t^2-4)(t^2-36))) q + 5 + c_q
    bcu   N = q^2 + (-5 - 3 chi(-1) + chi(t^2-64) + 3 chi(-(t^2-64))) q + 13 + 12 chi(-1) + c_q      (half steps)
    fcu   N = q^2 + (-4 + 3 chi(t(t+4)) + chi(t(t-12))) q + 11 + c_q

where c_q is the sum of two numbers x^k and (p^2 / x)^k of size q. The third number of the prime is +-p, and it
cannot be told apart from the terms in q by counting. The split was found by fitting on p <= 23 and is tested
here: |c_p| <= 2p, and the counts over p^2 and p^3 elements are predicted from the count over p elements.

What the numbers are built from. A curve with numbers a, b at a prime (a b = p, a + b = a_p) has a^2 + b^2 =
a_p^2 - 2p. The tests:

    bcu   the curve over the rationals with j = (t^2 - 16)^3 / t^2:   c_p = chi_p(t^2 - 64) (a_p^2 - 2p)
    fcu   the curve with j = j6(h) over the field of h,  h^2 + (12 + t) h + 36 + 9 t = 0
    pcu   the same curve over the field of h,  (h + 6)^2 (h + 12)^2 = t^2 h (h + 8)(h + 9)
          at a prime of that field over p:  |c_p| = |a^2 - 2p| if its residue field has p elements, |a| if p^2
    j6(h) = (h + 6)^3 (h^3 + 18 h^2 + 84 h + 24)^3 / (h (h + 8)^3 (h + 9)^2)

The two relations in h say that pcu at t and fcu at t' are one family where t^2 = t' (12 - t') / (t' + 4); this
is tested over the fields of p elements for every t' where the right side is a square.

Run:  python3 mining/crystals-3d/per_prime.py        (about 12 seconds; a few LMFDB lookups on the first run)
"""
import json
import os
import sys
from fractions import Fraction

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
import counts as C  # noqa: E402
from route import identify  # noqa: E402
import cypari  # noqa: E402

pari = cypari.pari
pari.allocatemem(10 ** 9)

SPECIAL = {"pcu": (-6, -2, 2, 6), "bcu": (-8, 0, 8), "fcu": (-4, 0, 12)}
ORDINARY = {"pcu": (-6, -2, 2, 6), "bcu": (-8, 8), "fcu": (0, 12)}      # band edges and saddles at single waves
CUSPLIKE = {"pcu": (), "bcu": (0,), "fcu": (-4,)}                        # degenerate along lines of waves
LABELS = os.path.join(HERE, "lmfdb_cache.json")
_labels = json.load(open(LABELS)) if os.path.exists(LABELS) else {}


def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def pair_sums(fam, p, k=1):
    """c_q(t) for t = 0 .. p-1: the sum of the two numbers of size q that are not +-q"""
    F = C.field(p, k)
    q = F.q
    t = np.arange(p)
    ch = lambda v: F.chi[np.asarray(v) % p]
    if fam == "pcu":
        N = C.pcu(F)[:p]
        A = -3 + 2 * ch(t * t - 4) + ch((t * t - 4) * (t * t - 36))
        b = 5
    elif fam == "bcu":
        N = C.bcu_half(F)[:p]
        s = int(F.chi[(-1) % p])
        eta = ch(t * t - 64)
        A = -5 - 3 * s + eta + 3 * s * eta
        b = 13 + 12 * s
    else:
        d = C.fcu(F, range(p))
        N = np.array([d[i] for i in range(p)])
        A = -4 + 3 * ch(t * (t + 4)) + ch(t * (t - 12))
        b = 11
    return [int(N[i]) - q * q - int(A[i]) * q - b for i in range(p)]


def good(fam, t, p):
    return all((t - s) % p for s in SPECIAL[fam])


def check_split():
    out = {}
    for fam in ("pcu", "bcu", "fcu"):
        size = two = three = n = n3 = 0
        for p in sp.primerange(5, 48):
            c1, c2 = pair_sums(fam, p, 1), pair_sums(fam, p, 2)
            c3 = pair_sums(fam, p, 3) if p <= 19 else None
            for t in range(p):
                if not good(fam, t, p):
                    continue
                n += 1
                size += abs(c1[t]) <= 2 * p
                two += c2[t] == c1[t] ** 2 - 2 * p * p
                if c3:
                    n3 += 1
                    three += c3[t] == c1[t] ** 3 - 3 * p * p * c1[t]
        out[fam] = {"cases (prime, t)": n, "size": size, "count over p^2 predicted": two,
                    "cases with p <= 19": n3, "count over p^3 predicted": three}
        print(f"{fam}: |c_p| <= 2p in {size} of {n}; count over p^2 predicted in {two} of {n}; over p^3 in {three} of {n3}")
    return out


def label(ainvs, N):
    key = ",".join(map(str, ainvs))
    if key not in _labels:
        _labels[key] = identify.curve(ainvs, N)
        json.dump(_labels, open(LABELS, "w"), indent=0, sort_keys=True)
    return _labels[key]


def minimal_twist(j):
    """the curve over the rationals with this j and the least conductor among its twists: (ainvs, N, PARI curve)"""
    E = pari(f"ellinit(ellfromj({j}))")
    D = pari.ellminimaltwist(E, 1)                    # 1: least conductor
    Em = pari("ellminimalmodel")(pari.ellinit(pari.elltwist(E, D)))
    return [int(a) for a in list(Em)[:5]], int(pari.ellglobalred(Em)[0]), Em


def odd_part_primes(n):
    """odd primes dividing n to an odd power"""
    return sorted(int(q) for q, e in sp.factorint(abs(int(n))).items() if q > 2 and e % 2)


def rule(fam, t, lowest=5):
    """primes >= lowest: where t meets a special value (plain rule), and the refined rule (a special value at
    single waves counts only when met to odd order)"""
    t = Fraction(t)
    plain, refined = set(), set()
    for s in SPECIAL[fam]:
        d = t - s
        for q, e in sp.factorint(abs(d.numerator)).items():
            if q >= lowest:
                plain.add(int(q))
    for q in plain:
        cusp = any((t - s).numerator % q == 0 for s in CUSPLIKE[fam])
        order = sum(sp.multiplicity(q, (t - s).numerator) for s in ORDINARY[fam] if (t - s).numerator % q == 0)
        if cusp or order % 2:
            refined.add(q)
    for q in sp.factorint(t.denominator):
        if q >= lowest:
            plain.add(int(q))
            refined.add(int(q))
    return sorted(plain), sorted(refined)


# ---------------------------------------------------------------------------------------------- bcu
def bcu_rows(tab, primes, ts):
    rows = []
    for t in ts:
        j = Fraction((t * t - 16) ** 3, t * t)
        ainvs, N, Em = minimal_twist(j)
        ok = n = 0
        for p in primes:
            if not good("bcu", t, p) or N % p == 0:
                continue
            n += 1
            ap = int(pari.ellap(Em, p))
            ok += tab["bcu"][p][t % p] == leg(t * t - 64, p) * (ap * ap - 2 * p)
        lab = label(ainvs, N)
        D = int(pari.coredisc(t * t - 64))               # the field of the square root of t^2 - 64
        bad = sorted(set(int(q) for q in sp.factorint(N)) | set(int(q) for q in sp.factorint(abs(D)) if D != 1))
        plain, refined = rule("bcu", t, lowest=3)
        rows.append({"t": t, "where": "inside the band" if abs(t) < 8 else "outside the band",
                     "j": str(j), "curve": ainvs, "conductor of the curve": N, "label": lab.get("label"),
                     "L-function of the curve": lab.get("L-function"), "cm": lab.get("cm"),
                     "twist": f"chi_D with D = {D}" if D != 1 else "none",
                     "numbers match": [ok, n], "bad primes of the degree-3 L-function": bad,
                     "primes >= 3 where t meets a special value": plain,
                     "refined rule": refined, "plain rule holds": [q for q in bad if q >= 3] == plain,
                     "refined rule holds": [q for q in bad if q >= 3] == refined})
        print(f"bcu t = {t:3d}: j = {str(j):>16}  curve {lab.get('label')}  twist D = {D:5d}  numbers {ok}/{n}  bad {bad}  "
              f"meeting {plain}  refined {refined}")
    return rows


# ---------------------------------------------------------------------------------------------- fcu, pcu
pari("""j6(h) = (h+6)^3*(h^3+18*h^2+84*h+24)^3/(h*(h+8)^3*(h+9)^2);""")
pari("""qcurve(pol, P, extra) = { my(nf, h, E, out, dec, pr, lr, loc);
  nf = nfinit(pol); h = Mod(y, pol);
  E = ellinit(ellfromj(j6(h)), nf); out = List();
  forprime(p = 5, P, dec = idealprimedec(nf, p); pr = dec[1];
     if(pr.e > 1, listput(out, [p, 0, 0, 0]); next);
     lr = elllocalred(E, pr);
     listput(out, [p, pr.f, lr[2], if(lr[2] == 1, ellap(E, pr), 0)]));
  loc = List();
  for(i = 1, #extra, dec = idealprimedec(nf, extra[i]);
     listput(loc, [extra[i], vector(#dec, k, dec[k].e), vector(#dec, k, elllocalred(E, dec[k])[2])]));
  [Vec(out), Vec(loc), nf.disc] }""")


def h_polynomial(fam, t):
    y = sp.Symbol("y")
    t = sp.Rational(t)
    if fam == "fcu":
        pol = y ** 2 + (12 + t) * y + 36 + 9 * t
    else:
        pol = (y + 6) ** 2 * (y + 12) ** 2 - t * t * y * (y + 8) * (y + 9)
    pol = sp.Poly(sp.numer(sp.together(pol)), y)
    fac = sorted(sp.factor_list(pol.as_expr())[1], key=lambda f: sp.degree(f[0], y))
    return sp.Poly(fac[0][0], y)


def field_rows(fam, tab, primes, ts):
    y = sp.Symbol("y")
    rows = []
    for t in ts:
        pol = h_polynomial(fam, t)
        deg = pol.degree()
        plain, refined = rule(fam, t)
        candidates = sorted(set(plain) | {2, 3})
        where = "inside the band" if SPECIAL[fam][0] < t < SPECIAL[fam][-1] else "outside the band"
        row = {"t": t, "where": where, "field degree": deg}
        if deg == 1:
            h = sp.solve(pol.as_expr(), y)[0]
            j = (h + 6) ** 3 * (h ** 3 + 18 * h ** 2 + 84 * h + 24) ** 3 / (h * (h + 8) ** 3 * (h + 9) ** 2)
            ainvs, N, Em = minimal_twist(j)
            ok = n = 0
            for p in primes:
                if not good(fam, t, p) or N % p == 0:
                    continue
                n += 1
                ap = int(pari.ellap(Em, p))
                ok += abs(tab[fam][p][t % p]) == abs(ap * ap - 2 * p)
            lab = label(ainvs, N)
            row.update({"h": str(h), "j": str(j), "curve": ainvs, "conductor of the curve": N, "label": lab.get("label"),
                        "L-function of the curve": lab.get("L-function"), "cm": lab.get("cm"), "numbers match": [ok, n],
                        "bad primes >= 5": [int(q) for q in sp.factorint(N) if q >= 5]})
            print(f"{fam} t = {t:3d}: h = {h} is a fraction; curve {lab.get('label')}; numbers {ok}/{n}")
        else:
            res = pari(f"qcurve({str(pol.as_expr()).replace('**', '^')}, {primes[-1]}, {candidates})")
            ok = n = skipped = 0
            split = inert = 0
            for r in res[0]:
                p, f, kod, ap = [int(v) for v in r]
                if f == 0 or kod != 1 or not good(fam, t, p):
                    skipped += 1
                    continue
                c = tab[fam][p][t % p]
                n += 1
                if f == 1:
                    split += 1
                    ok += abs(ap * ap - 2 * p) == abs(c)
                else:
                    inert += 1
                    ok += abs(ap) == abs(c)
            local, bad = {}, []
            for r in res[1]:
                p = int(r[0])
                es, kods = [int(v) for v in r[1]], [int(v) for v in r[2]]
                local[p] = {"ramification": es, "reduction": kods}
                if any(e > 1 for e in es) or any(k not in (1, -1) for k in kods):
                    bad.append(p)
            disc = int(res[2])
            row.update({"field": str(pol.as_expr()).replace("**", "^").replace("y", "h") + " = 0", "field discriminant": disc,
                        "numbers match": [ok, n], "primes of the field with p and with p^2 elements": [split, inert],
                        "local data": local, "bad primes": bad})
            b5 = [q for q in bad if q >= 5]
            row["bad primes >= 5"] = b5
            print(f"{fam} t = {t:3d}: field of degree {deg}, disc {disc:10d}; numbers {ok}/{n}; bad primes {bad}; "
                  f"meeting {plain}; refined {refined}")
        row["primes >= 5 where t meets a special value"] = plain
        row["refined rule"] = refined
        row["plain rule holds"] = row["bad primes >= 5"] == plain
        row["refined rule holds"] = row["bad primes >= 5"] == refined
        rows.append(row)
    return rows


def shared_family(tab, primes):
    """pcu at t against fcu at t' where t^2 = t'(12 - t')/(t' + 4), over the fields of p elements"""
    same = n = 0
    for p in primes:
        root = {}
        for x in range(p):
            root.setdefault(x * x % p, x)
        for tp in range(p):
            if (tp * (tp + 4) * (tp - 12)) % p == 0:
                continue
            g = tp * (12 - tp) * pow(tp + 4, -1, p) % p
            if g not in root or not good("pcu", root[g], p):
                continue
            n += 1
            same += abs(tab["pcu"][p][root[g]]) == abs(tab["fcu"][p][tp])
    print(f"pcu at t and fcu at t' with t^2 = t'(12 - t')/(t' + 4): the pair sums agree up to sign in {same} of {n} cases")
    return [same, n]


def sign_character(tab, primes):
    """which square test gives the sign psi(p) with 2p + psi c_p in the square classes of the curve's a_p^2"""
    out = {}

    def squarefree(m):
        d = 1
        for q, e in sp.factorint(m).items():
            if e % 2:
                d *= q
        return d

    cands = {"pcu": {"(t^2-4)(t^2-36)": lambda t: (t * t - 4) * (t * t - 36), "t^2-4": lambda t: t * t - 4, "t^2-36": lambda t: t * t - 36},
             "fcu": {"t(t-12)": lambda t: t * (t - 12), "t(t+4)": lambda t: t * (t + 4), "(t+4)(t-12)": lambda t: (t + 4) * (t - 12)}}
    allowed = {"pcu": ({1, 3}, {2, 6}), "fcu": ({1}, {3})}
    for fam in ("pcu", "fcu"):
        res = {}
        for name, D in cands[fam].items():
            ok = n = 0
            for t in range(-13, 25):
                if t in SPECIAL[fam]:
                    continue
                for p in primes:
                    if not good(fam, t, p) or p in (2, 3):
                        continue
                    c = tab[fam][p][t % p]
                    psi = leg(D(t), p)
                    if psi == 0 or abs(c) == 2 * p:
                        continue
                    n += 1
                    ok += squarefree(2 * p + psi * c) in allowed[fam][0 if psi == 1 else 1]
            res[name] = [ok, n]
        out[fam] = res
        print(f"{fam}: 2p + psi c_p lies in the classes {allowed[fam][0]} (psi = 1) or {allowed[fam][1]} (psi = -1), psi = chi(D): "
              + "; ".join(f"D = {k}: {v[0]} of {v[1]}" for k, v in res.items()))
    return out


def main():
    out = {"split of the count": check_split()}
    primes = [int(p) for p in sp.primerange(5, 200)]
    tab = {fam: {p: pair_sums(fam, p) for p in primes} for fam in ("pcu", "bcu", "fcu")}
    out["bcu"] = bcu_rows(tab, primes, [t for t in range(1, 25) if t != 8])
    out["fcu"] = field_rows("fcu", tab, primes, [t for t in range(-13, 38) if t not in (-4, 0, 12)])
    out["pcu"] = field_rows("pcu", tab, primes, [t for t in range(0, 25) if t not in (2, 6)])
    out["pcu and fcu are one family"] = shared_family(tab, primes)
    out["sign character"] = sign_character(tab, primes)
    for fam in ("bcu", "fcu", "pcu"):
        rows = out[fam]
        tot = sum(r["numbers match"][1] for r in rows)
        okk = sum(r["numbers match"][0] for r in rows)
        pl = sum(r["plain rule holds"] for r in rows)
        rf = sum(r["refined rule holds"] for r in rows)
        print(f"{fam}: numbers match the curve in {okk} of {tot} cases over {len(rows)} energies; "
              f"plain conductor rule at {pl} of {len(rows)} energies; refined rule at {rf} of {len(rows)}")
        out[f"{fam} summary"] = {"energies": len(rows), "numbers match": [okk, tot], "plain rule": pl, "refined rule": rf}
    json.dump(out, open(os.path.join(HERE, "per_prime.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
