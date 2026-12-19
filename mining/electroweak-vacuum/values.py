"""Task 5, values: the central value L(2) against the Green function and the periods, for M outside the band.

Usage: python3 values.py         (needs feq.json and central.json; writes values.json)
Run time: about 10 seconds.

G(M) = average of 1/(M - u1 - u2 - u3 - u4) over real waves = y0(z)/M, z = 1/M^2, y0 = sum of (closed walks of
length 2n) z^n. y0 solves the order-4 equation of experiments/mesh_lfunction/periods4d.py; y1, y2, y3 are its
other solutions at z = 0 (with log z, log^2 z, log^3 z), and W02 = y0 th y2 - y2 th y0, th = z d/dz.
Only s = 2 is a critical value of this L-function (the factor at infinity has poles at s = 1 and at s = 3), so it
is the one value where a relation with periods is expected.
Tests, for each M > 8 whose functional equation is established:
  a. sign +: is k = -M^3 L(2) / (pi^2 W02) a whole number, to 22 digits? L(2) is the direct sum of central.py
     (27 digits). Known before: L(2) / (pi^2 W02) = -1/64, -1/32, -3/128 at M = 16, 32, 64 (mass_family.py), which
     is k = 64, 1024, 6144. The seven sign + cases of predict.py (M = 42 .. 56) are added at 11 digits (PARI values).
  b. is G(M) itself a simple fraction of L(2) pi^j (sign +: denominator below 10^6, 22 digits) or of L'(2) pi^j
     (sign -: denominator below 10^4, 12 digits, from PARI at 19 digits), j = -4 .. 4?
"""
import json
import os
import sys
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "experiments", "mesh_lfunction"))
import periods4d as P  # noqa: E402


def simple_fraction(x, digits, maxden=10 ** 4):
    """the fraction with denominator below maxden that equals x to the given digits, or None"""
    f = Fraction(mp.nstr(x, digits + 8)).limit_denominator(maxden)
    return f if abs(mp.mpf(f.numerator) / f.denominator - x) < max(abs(x), mp.mpf(1) / maxden ** 2) * mp.mpf(10) ** (-digits) else None


if __name__ == "__main__":
    mp.mp.dps = 45
    P.mp.dps = 45
    rows = json.load(open(os.path.join(HERE, "feq.json")))
    central = {c["M"]: c for c in json.load(open(os.path.join(HERE, "central.json")))}
    extra = [r for r in json.load(open(os.path.join(HERE, "predict.json")))["rows"] if r["new"] and r["pass"]]
    out = []
    a_pass = a_tries = b_hits = b_tries = 0
    print("  M  sign  k = -M^3 L(2) / (pi^2 W02)             whole?  digits   G(M)                      G a fraction of the central value x pi^j")
    for r in rows + extra:
        M, eps = r["M"], r["sign"]
        if M <= 8 or not (r.get("established") or r.get("pass")):
            continue
        y, ty = P.periods(mp.mpf(1) / M ** 2, N=max(400, int(60 / mp.log10(mp.mpf(M * M) / 64))))
        G, W02 = y[0] / M, y[0] * ty[2] - y[2] * ty[0]
        row = {"M": M, "sign": eps, "G": mp.nstr(G, 30), "W02": mp.nstr(W02, 30)}
        k = whole = None
        if eps == 1:
            if M in central:
                val, digits = mp.mpf(central[M]["L2"].replace(" E", "e")), 22
                if central[M]["zero"]:
                    val = mp.mpf(0)
            else:
                val, digits = mp.mpf(r["central"][0]), 11
            k = -M ** 3 * val / (mp.pi ** 2 * W02)
            whole = abs(k - mp.nint(k)) < max(abs(k), 1) * mp.mpf(10) ** (-digits)
            a_tries += 1
            a_pass += whole
            row.update({"k": int(mp.nint(k)) if whole else None, "k_value": mp.nstr(k, 28), "digits": digits})
        else:
            val, digits = mp.mpf(r["central"][1]), 12
        maxden = 10 ** 6 if digits == 22 else 10 ** 4
        hits = [] if val == 0 else [j for j in range(-4, 5) if simple_fraction(G / (val * mp.pi ** j), digits, maxden) is not None]
        b_tries += 1
        b_hits += bool(hits)
        row["G_fraction_of_central_value"] = hits
        out.append(row)
        print(f"  {M:2d}  {eps:+d}    {mp.nstr(k, 28) if eps == 1 else '-':36s}  {str(bool(whole)) if eps == 1 else '-':6s}  {digits:3d}      {mp.nstr(G, 22):26s} {hits}", flush=True)
    ks = {o["M"]: o["k"] for o in out if o.get("k") is not None}
    print(f"\na. sign +: k = -M^3 L(2) / (pi^2 W02) is a whole number: {a_pass} of {a_tries}")
    print("   k:", ks)
    print(f"b. G(M) is a simple fraction of (central value) pi^j for some j in -4 .. 4: {b_hits} of {b_tries}")
    json.dump({"rows": out, "a": [a_pass, a_tries], "k": ks, "b": [b_hits, b_tries]}, open(os.path.join(HERE, "values.json"), "w"), indent=1)
