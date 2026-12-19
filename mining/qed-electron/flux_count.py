"""Counts for the electron in half-unit fluxes: the numbers per prime, without enumeration.

Run from the repository root:
    python3 mining/qed-electron/flux_count.py            about 2 minutes, 1.5 GB (fields up to 5^9, 7^8, 11^7)
    python3 mining/qed-electron/flux_count.py --big      adds the field of 13^7 elements: about 4 minutes, 2.2 GB
                                                         in all (the largest single array is 0.5 GB)
    ... --stored                                         reads the power sums from sums.json instead of counting
Results are written to mining/qed-electron/sums.json and read from there by row.py.

Equations (equation.py), c = m^2 + 4, u = x + 1/x for one step, U = X + 1/X for two steps:
    magnetic   flux in plane 1-2:    (u0 - u3 + c)^2 = 8 + U1 + U2
    electric   flux in plane 0-3:    (u1 + u2 - c)^2 = U0 + U3
    both       flux in both planes:  (a - b)^2 - 2 c^2 (a + b) + c^4 = 0,  a = 8 + U1 + U2,  b = U0 + U3

Fast route. N2(t) = number of (X, Y) with X + 1/X + Y + 1/Y = t (one transform gives it for every t). A change of
sign of one step factor turns u0 - u3 into u0 + u3. With w the shared value of the two sides,
    magnetic   N = sum over w of N2(w^2 - 8) N2(c - w)
    electric   N = sum over w of N2(w^2)     N2(c - w)
    both       N = sum over w of N2(w^2 - 8) N2((w + c)^2)
a(t) = q - 3 - N2(t) (+ q at t = 0) is the number of the plane curve at t (its a_q; 1 at t = 0, chi(-1) at t = +-4).
The piece that needs all four directions is T = sum over w of a(.) a(.), and the test is that
    P_k = -(T + 1 + q)     over the field of q = p^k elements
is the sum of the k-th powers of d numbers of size p^(3/2). The term 1 + q belongs to w = infinity.

Number of numbers expected: d = 2 S - 8, with S the number of special values of w (where one of the two plane
curves degenerates: t = 0, 4, -4), w = infinity included. Free field: S = 7, d = 6 (the known four, and p times the
two of the plane curve). Magnetic: S = 10, d = 12. Electric: S = 9, d = 10. Both: S = 12, d = 16.
A prime is expected to be bad when two special values of w fall together modulo p.

Steps: 1. fast route against plain enumeration at p = 5, 7 (every c).  2. power sums P_1 .. P_K for every c
modulo p.  3. degrees 4 .. 14 tried on each; a degree is accepted under rule 3 of COUNTING.md (whole coefficients,
sizes, and every further count reproduced). At a bad case the numbers that are left are looked for: d numbers of
size p^(3/2) together with some numbers p and -p.  4. the split at c = 0 into two pieces of six numbers.
"""
import json
import os
import sys
import time

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from ff import Lean, accepted, newton_fit, show                    # noqa: E402
from route import count                                            # noqa: E402

SUMS = os.path.join(HERE, "sums.json")
CHUNK = 1 << 22


# ---------------------------------------------------------------------------------------------- tables
def a_table(G):
    """a(t) for every t: q - 3 - N2(t), with q added at t = 0. One transform of c with itself."""
    q = G.q
    n2 = G.conv(G.c(), as_float=True)
    a = np.empty(q, dtype=np.int32)
    for start in range(0, q, CHUNK):
        a[start:start + CHUNK] = q - 3 - n2[start:start + CHUNK]
    a[0] += q
    return a


def a_prime(G):
    """a'(s) = number of the curve y^2 = x^3 + (s/4 - 2) x^2 + x for every s; a(t) = a'(t^2).
    a'(s) = - sum over u of c(u) chi(s/4 - 2 - u): one transform of c with chi."""
    cx = G.conv(G.c(), G.chi)
    s = np.arange(G.q, dtype=np.int64)
    return (-cx[G.addc(G.mulc(s, pow(4, -1, G.p)), -2)]).astype(np.int64)


MODELS = {                                 # first factor a(g(w)), second factor a(h(w, c)); a is even in t
    "free":     (lambda G, w: w,                        lambda G, w, c: G.addc(w, -c)),
    "magnetic": (lambda G, w: G.addc(G.sq(w), -8),      lambda G, w, c: G.addc(w, -c)),
    "electric": (lambda G, w: G.sq(w),                  lambda G, w, c: G.addc(w, -c)),
    "both":     (lambda G, w: G.addc(G.sq(w), -8),      lambda G, w, c: G.sq(G.addc(w, c))),
}
EXPECTED = {"free": 6, "magnetic": 12, "electric": 10, "both": 16}


def T_values(G, a, model, cs):
    """T(c) = sum over w of a(g(w)) a(h(w, c)), exact, for each c in cs (whole numbers)"""
    g, h = MODELS[model]
    out = {c: 0 for c in cs}
    for start in range(0, G.q, CHUNK):
        w = np.arange(start, min(start + CHUNK, G.q), dtype=np.int64)
        first = a[g(G, w)].astype(np.int64)
        for c in cs:
            out[c] += int(np.dot(first, a[h(G, w, c)].astype(np.int64)))
    return out


def power_sums(model, p, K, log=True):
    """{c: [P_1 .. P_K]} for every c modulo p"""
    sums = {c: [] for c in range(p)}
    for k in range(1, K + 1):
        t0 = time.time()
        G = Lean(p, k)
        T = T_values(G, a_table(G), model, range(p))
        for c in range(p):
            sums[c].append(-(T[c] + 1 + G.q))
        if log:
            print(f"   {model}: field of {p}^{k} elements, {time.time() - t0:.1f} s", file=sys.stderr, flush=True)
        del G
    return sums


# ---------------------------------------------------------------------------------------------- predictions
def special_w(model, p, c):
    """the special values of w modulo p for this model, as a list (elements of the field of p^2 elements, where
    the square roots live); two equal entries mean that two special values fall together modulo p"""
    F = count.Field(p, 2)

    def roots(n):                                   # the square roots of the whole number n
        n %= p
        if n == 0:
            return [0]
        r = int(F.sqrt(np.array([n]))[0])           # every element of the prime field is a square here
        return [r, int(F.neg(np.array([r]))[0])]

    def shift(vals, s):
        return [int(F.add(np.array([v]), np.array([s % p]))[0]) for v in vals]

    first = {"free": [0, 4 % p, (-4) % p],
             "magnetic": roots(8) + roots(12) + roots(4),
             "electric": roots(0) + roots(4) + roots(-4),
             "both": roots(8) + roots(12) + roots(4)}[model]
    if model == "both":
        second = shift(roots(0) + roots(4) + roots(-4), -c)
    else:
        second = [c % p, (c + 4) % p, (c - 4) % p]
    return first + second


def collisions(model, p, c):
    """how many special values of w are lost modulo p: (number of special values) - (number of distinct ones)"""
    pts = special_w(model, p, c)
    return len(pts) - len(set(pts))


def bad_expected(model, p, c):
    return collisions(model, p, c) > 0


def bad_number(model, c):
    """a whole number whose prime factors (with 2 and 3) are the primes expected to be bad at this c"""
    if model == "free":
        return c * (c * c - 16) * (c * c - 64)
    if model == "magnetic":
        return ((c * c - 4) * (c * c - 36) * (c * c - 8) * ((c - 4) ** 2 - 8) * ((c + 4) ** 2 - 8)
                * (c * c - 12) * ((c - 4) ** 2 - 12) * ((c + 4) ** 2 - 12))
    if model == "electric":
        return c * (c * c - 16) * (c * c - 4) * (c * c - 36) * (c * c + 4) * ((c - 4) ** 2 + 4) * ((c + 4) ** 2 + 4)
    out = 1
    for d in (0, 2, -2):
        for n in (8, 12, 4):
            out *= (c - d) ** 2 - n
    for n in (8, 12, 4):
        out *= (c * c - 4 - n) ** 2 + 16 * c * c
    return out


# ---------------------------------------------------------------------------------------------- checks
def N2_table(p):
    F = count.Field(p, 1)
    return count.convolve(F, [F.c, F.c])


def fast_full_count(model, p, c):
    """the number of solutions modulo p by the fast route"""
    n2 = N2_table(p)
    w = np.arange(p)
    if model == "magnetic":
        return int((n2[(w * w - 8) % p] * n2[(c - w) % p]).sum())
    if model == "electric":
        return int((n2[(w * w) % p] * n2[(c - w) % p]).sum())
    if model == "both":
        return int((n2[(w * w - 8) % p] * n2[((w + c) ** 2) % p]).sum())
    return int((n2[w] * n2[(c - w) % p]).sum())


def plain_full_count(model, p, c):
    inv = np.array([0] + [pow(a, -1, p) for a in range(1, p)], dtype=np.int64)
    u = lambda x: x + inv[x]
    if model == "magnetic":
        f = lambda x0, X1, X2, x3: (u(x0) - u(x3) + c) ** 2 - 8 - u(X1) - u(X2)
    elif model == "electric":
        f = lambda X0, x1, x2, X3: (u(x1) + u(x2) - c) ** 2 - u(X0) - u(X3)
    elif model == "both":
        def f(X0, X1, X2, X3):
            a, b = (8 + u(X1) + u(X2)) % p, (u(X0) + u(X3)) % p
            return (a - b) ** 2 - 2 * c * c * (a + b) + c ** 4
    else:
        f = lambda x0, x1, x2, x3: u(x0) - u(x1) - u(x2) - u(x3) + c
    return count.torus_count(f, p, 4)


def split_at_zero(p, K):
    """magnetic, c = 0: T = T_1 + T_chi with s = w^2; P1_k = -T_1, Pchi_k = -(T_chi + 1 + q)"""
    one, chi = [], []
    for k in range(1, K + 1):
        G = Lean(p, k)
        ap = a_prime(G)
        s = np.arange(G.q, dtype=np.int64)
        g = ap[G.sq(G.addc(s, -8))] * ap[s]
        one.append(-int(g.sum()))
        chi.append(-(int((g * G.chi[s]).sum()) + 1 + G.q))
    return one, chi


def poly(e):
    x = sp.Symbol("x")
    d = len(e)
    return sum((-1) ** i * v * x ** (d - i) for i, v in enumerate([1] + list(e)))


def main():
    big = "--big" in sys.argv
    print("1. fast route against plain enumeration (every c modulo p)")
    for model in ("free", "magnetic", "electric", "both"):
        ok = total = 0
        for p in (5, 7):
            for c in range(p):
                if model == "both" and c == 0:
                    continue                    # at c = 0 the equation is a = b, and there is no shared value w
                total += 1
                ok += fast_full_count(model, p, c) == plain_full_count(model, p, c)
        print(f"   {model:9s}: {ok} of {total} cases agree (p = 5, 7{'; c = 0 left out' if model == 'both' else ''})", flush=True)
    for label, p, c in (("magnetic, m = 1", 5, 5), ("magnetic, m = 1", 7, 5), ("electric, m = 1", 5, 5), ("both, m = 1", 7, 5)):
        model = label.split(",")[0]
        print(f"   {label}, p = {p}: {fast_full_count(model, p, c)} solutions (field count in equation.py: 40, 213, 46, 206)")

    print("\n2. power sums; 3. degrees tried", flush=True)
    plan = {"magnetic": {5: 9, 7: 8, 11: 7}, "electric": {5: 8, 7: 7, 11: 6, 13: 6}, "free": {5: 6, 7: 5, 11: 5},
            "both": {5: 9, 7: 8}}           # both: 5 and 7 are bad for every c; the first good case needs 11^9 elements
    if big:
        plan["magnetic"][13] = 7
    store = json.load(open(SUMS)) if os.path.exists(SUMS) else {}
    summary = {}
    for model, primes in plan.items():
        d0 = EXPECTED[model]
        table = {"good_pass": 0, "good_total": 0, "bad_fail": 0, "bad_total": 0, "lower_pass": 0, "lower_total": 0,
                 "lost_rule": 0, "lost_total": 0}
        print(f"\n   {model}: expected {d0} numbers of size p^(3/2) at a good prime")
        for p, K in primes.items():
            have = store.get(model, {}).get(str(p))
            if "--stored" in sys.argv and have and len(have["0"]) >= K:
                sums = {c: have[str(c)][:K] for c in range(p)}
            else:
                sums = power_sums(model, p, K)
            store.setdefault(model, {})[str(p)] = {str(c): sums[c] for c in range(p)}
            for c in range(p):
                if c > p - c or (model == "both" and c == 0):
                    continue                                          # c and -c give the same sums
                assert sums[c] == sums[(-c) % p]
                expected_bad = bad_expected(model, p, c)
                passed = {}
                for d in range(4, 16, 2):
                    if d // 2 < K:
                        acc = accepted(newton_fit(sums[c], d, 3, p))
                        if acc:
                            passed[d] = acc[0]
                if not expected_bad:
                    table["good_total"] += 1
                    table["good_pass"] += d0 in passed
                    table["lower_total"] += 1
                    table["lower_pass"] += any(d < d0 for d in passed)
                else:
                    table["bad_total"] += 1
                    table["bad_fail"] += d0 not in passed
                line = f"   p = {p:2d}, c = {c:2d} (and {(-c) % p:2d}): expected {'bad ' if expected_bad else 'good'}; degrees accepted: {sorted(passed) or 'none'}"
                if expected_bad:
                    n = collisions(model, p, c)
                    found = None
                    for d in range(2, d0, 2):             # d numbers of size p^(3/2), n1 numbers p, n2 numbers -p
                        for n1 in range(0, 5):
                            for n2 in range(0, 5 - n1):
                                rest = [v - n1 * p ** (i + 1) - n2 * (-p) ** (i + 1) for i, v in enumerate(sums[c])]
                                if found is None and d // 2 < K and accepted(newton_fit(rest, d, 3, p)):
                                    found = (d, n1, n2)
                    line += f"; {n} special values lost"
                    if found:
                        line += f"; left: {found[0]} numbers of size p^(3/2), {found[1]} numbers p, {found[2]} numbers -p"
                        table["lost_total"] += 1
                        table["lost_rule"] += (found[0], found[1] + found[2]) == (d0 - 2 * n, n)
                    assert (bad_number(model, c) % p == 0 or p == 3) == expected_bad
                if d0 in passed:
                    f = passed[d0]
                    line += f"; {f['reproduced']} of {f['tested']} further counts reproduced; sign {f['sign']:+d}"
                print(line)
                if d0 in passed:
                    fac = sp.factor_list(poly(passed[d0]["e"]))[1]
                    print("        " + show(passed[d0]["e"]))
                    if len(fac) > 1:
                        print("        factors: " + " ; ".join(str(sp.expand(b)) for b, _ in fac))
        summary[model] = table
        print(f"   {model}: good cases with {d0} numbers accepted: {table['good_pass']} of {table['good_total']};"
              f" good cases where a smaller degree is accepted: {table['lower_pass']} of {table['lower_total']};"
              f" expected-bad cases where {d0} numbers are not accepted: {table['bad_fail']} of {table['bad_total']};"
              f" bad cases where the numbers left were found: {table['lost_total']}, of which {table['lost_rule']} follow"
              f" 'each lost special value removes two numbers of size p^(3/2) and adds one number p'", flush=True)
    store["summary"] = summary

    print("\n4. magnetic, c = 0: the split by s = w^2 into two pieces of six numbers")
    store["split"] = {}
    for p, K in ((5, 8), (7, 7), (11, 6), (13, 5)):
        one, chi = split_at_zero(p, K)
        store["split"][str(p)] = {"one": one, "chi": chi}
        for name, ss in (("piece 1 ", one), ("piece chi", chi)):
            acc = accepted(newton_fit(ss, 6, 3, p))
            low = accepted(newton_fit(ss, 4, 3, p))
            if acc:
                f = acc[0]
                fac = sp.factor_list(poly(f["e"]))[1]
                print(f"   p = {p:2d}, {name}: six numbers accepted, {f['reproduced']} of {f['tested']} further counts; four numbers accepted: {bool(low)}")
                print("        " + " ; ".join(show([int((-1) ** (i + 1) * cf) for i, cf in enumerate(sp.Poly(b, sp.Symbol('x')).all_coeffs()[1:])]) for b, _ in fac))
            else:
                print(f"   p = {p:2d}, {name}: six numbers NOT accepted")
    json.dump(store, open(SUMS, "w"), indent=0, sort_keys=True)
    print(f"\nwritten: {SUMS}")


if __name__ == "__main__":
    main()
