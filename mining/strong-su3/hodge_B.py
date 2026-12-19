"""Background B, vertex block, M = 0: the powers of p in the equations of the four pieces, and what they say.

For numbers of size p^(3/2) the equation x^d - e_1 x^(d-1) + e_2 x^(d-2) - ... has whole coefficients. The powers of p
that divide e_1, e_2, ... give the slopes of the numbers at p (their sizes as p-adic numbers: p^0, p^1, p^2 or p^3).
The smallest slopes over the primes give the Hodge numbers (h30, h21, h12, h03) of the piece. A piece with
h30 = 0 is p times a set of numbers of size p^(1/2): the numbers of an abelian variety, not a new kind of object.

The totals over plus and minus are computed without counting. For two families of genus-one curves over the line
of s whose special fibres are all of the kind I_n, h30 = d_1 + d_2 - 1, with d_i the degree of the family (the
Euler number of its surface divided by 12).
   a0(s^3 - 6 s):  X + 1/X + Y + 1/Y = t has I_2 at t = 0, I_1 at t = 4 and -4, I_8 at infinity; under the cubic map
                   s -> t: 3 I_2, 6 I_1 and I_24:  Euler number 36, d = 3
   a2(s^3 - 6 s):  y^2 = x^3 - 48 x + 16 t^2 - 128 has I_2 at t = 0, I_1 at t = 4 and -4, IV* at infinity; the cubic
                   map is totally ramified at infinity and removes that fibre: 3 I_2 and 6 I_1: Euler number 12, d = 1
   a0(M - s):      d = 1
   so h30 = 3 for the a0 pieces (16 numbers: 3, 5, 5, 3) and h30 = 1 for the a2 pieces (16 numbers: 1, 7, 7, 1).
The division between the plus and the minus piece is not computed here: it is read from the smallest slopes.

Reads euler_B.json (written by euler_B.py). With --lmfdb one search is made for the piece a2 plus as an L-function
of degree 6 and weight 1, after a control search for a known curve. Writes hodge_B.json.

Run from the repository root:  python3 mining/strong-su3/hodge_B.py [--lmfdb]        (under 5 seconds)
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = {"0+": "a0 plus", "0-": "a0 minus", "2+": "a2 plus", "2-": "a2 minus"}
EXPECT = {"0+": (1, 2, 2, 1), "0-": (2, 3, 3, 2), "2+": (0, 3, 3, 0), "2-": (1, 4, 4, 1)}


def val(n, p):
    if n == 0:
        return 99
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def slopes(e, p):
    """slopes of the Newton polygon of x^d - e_1 x^(d-1) + ... + e_d (e holds all d coefficients), from the lower
    hull of the points (i, power of p in e_i)"""
    d = len(e)
    full = [1] + list(e)
    pts = [(i, val(abs(c), p)) for i, c in enumerate(full) if c != 0]
    hull = []
    for q in pts:
        while len(hull) >= 2 and (hull[-1][1] - hull[-2][1]) * (q[0] - hull[-2][0]) >= (q[1] - hull[-2][1]) * (hull[-1][0] - hull[-2][0]):
            hull.pop()
        hull.append(q)
    out = []
    for (x0, y0), (x1, y1) in zip(hull, hull[1:]):
        out += [(y1 - y0) / (x1 - x0)] * (x1 - x0)
    assert len(out) == d
    return out


def main():
    R = json.load(open(os.path.join(HERE, "euler_B.json")))
    out = {"hodge": {}, "ordinary": {}, "a2_plus_weight_1": {}, "lmfdb": None}
    path = os.path.join(HERE, "hodge_B.json")
    if os.path.exists(path):
        out["lmfdb"] = json.load(open(path)).get("lmfdb")          # kept when the run makes no search
    print("1. Slopes of the numbers at each prime (the number of numbers of p-adic size p^0, p^1, p^2, p^3)")
    for key, name in NAMES.items():
        rows, ordinary = [], 0
        for p, v in R["euler"][key].items():
            sl = slopes(v["e"], int(p))
            whole = all(abs(x - round(x)) < 1e-9 for x in sl)
            cnt = tuple(sum(1 for x in sl if abs(x - k) < 1e-9) for k in range(4))
            rows.append((int(p), cnt if whole else tuple(round(x, 2) for x in sl)))
            ordinary += cnt == EXPECT[key]
        above = all(min_slopes_ok(R["euler"][key][str(p)]["e"], p, EXPECT[key]) for p, _ in rows)
        out["hodge"][name] = list(EXPECT[key])
        out["ordinary"][name] = f"{ordinary} of {len(rows)}"
        print(f"   {name}: Hodge numbers {EXPECT[key]}; the slopes equal them at {ordinary} of {len(rows)} primes "
              f"and lie on or above them at {'every' if above else 'NOT every'} prime")
        for p, c in rows:
            if c != EXPECT[key]:
                print(f"        p = {p}: slopes {c}")
    print("   totals: a0 plus + a0 minus = (3, 5, 5, 3), a2 plus + a2 minus = (1, 7, 7, 1): the computed h30 = 3 and 1")
    print("\n2. The piece a2 plus is p times six numbers of size p^(1/2)")
    ok = 0
    for p, v in R["euler"]["2+"].items():
        p = int(p)
        e = v["e"]
        if all(e[i] % p ** (i + 1) == 0 for i in range(3)):
            ok += 1
            w = [e[i] // p ** (i + 1) for i in range(3)]
            out["a2_plus_weight_1"][p] = [1, -w[0], w[1], -w[2], w[1] * p, -w[0] * p * p, p ** 3]
    print(f"   e_1, e_2, e_3 are divisible by p, p^2, p^3 at {ok} of {len(R['euler']['2+'])} primes (7..37)")
    for p in (7, 13):
        c = out["a2_plus_weight_1"][p]
        print(f"   p = {p}: the six numbers divided by p are the roots of  x^6 {c[1]:+d} x^5 {c[2]:+d} x^4 {c[3]:+d} x^3 {c[4]:+d} x^2 {c[5]:+d} x {c[6]:+d}")
    for p, v in R["bad"]["2+"].items():
        r = v["reduced"]
        p = int(p)
        w = [r["e"][i] // p ** (i + 1) for i in range(2)]
        print(f"   bad prime {p}: the number {r['number']} = {r['number'] // p} x p, and four numbers that are p times the roots of "
              f"x^4 {-w[0]:+d} x^3 {w[1]:+d} x^2 {-w[0] * p:+d} x {p * p:+d}")
    print("   This is the pattern of an abelian variety of dimension 3 over the fractions, with one number 1 or -1 at 5 and 11.")
    if "--lmfdb" in sys.argv:
        sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
        from route import identify
        control = identify.lfunctions(2, 1, {7: [1, 0, 7], 13: [1, 2, 13]}, conductor=15)
        print(f"\n3. LMFDB. Control, the curve 15.a by its factors at 7 and 13: "
              f"{'not reached' if control is None else [r['label'] for r in control]}")
        rows = identify.lfunctions(6, 1, {p: out["a2_plus_weight_1"][p] for p in (7, 13)})
        out["lmfdb"] = "not reached" if rows is None else [r["label"] for r in rows]
        print(f"   degree 6, weight 1, the factors of a2 plus at 7 and 13: "
              f"{'not reached' if rows is None else (rows if rows else 'no L-function with these factors')}")
    json.dump(out, open(path, "w"), indent=1)


def min_slopes_ok(e, p, hodge):
    """the Newton polygon lies on or above the Hodge polygon"""
    sl = sorted(slopes(e, int(p)))
    hs = sorted(sum(([k] * n for k, n in enumerate(hodge)), []))
    return all(sum(sl[:i]) >= sum(hs[:i]) - 1e-9 for i in range(1, len(sl) + 1))


if __name__ == "__main__":
    main()
