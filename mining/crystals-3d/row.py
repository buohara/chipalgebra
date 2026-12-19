"""Builds row.json, the rows of the table for the space nets, from the results of the other scripts.

Reads equations.json (equations.py), per_prime.json (per_prime.py) and, when they exist, readings.json
(readings.py), prediction.json (prediction.py) and extras.json (extras.py). Nothing is computed here.

Run:  python3 mining/crystals-3d/row.py        (under a second)
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    path = os.path.join(HERE, name)
    return json.load(open(path)) if os.path.exists(path) else None


def strip_bcu(rows):
    out = []
    for r in rows:
        out.append({"t": r["t"], "where": r["where"],
                    "L-function": f"symmetric square of {r['L-function of the curve'] or 'the curve with j = ' + r['j']}"
                                  + ("" if r["twist"] == "none" else f", twisted by {r['twist']}"),
                    "curve": r["label"], "cm": r["cm"],
                    "bad primes": r["bad primes of the degree-3 L-function"]})
    return out


def strip_field(rows):
    out = []
    for r in rows:
        if r["field degree"] == 1:
            what = f"symmetric square of {r['L-function of the curve']}"
            out.append({"t": r["t"], "where": r["where"], "L-function": what, "curve": r["label"], "cm": r["cm"],
                        "bad primes >= 5": r["bad primes >= 5"]})
        else:
            out.append({"t": r["t"], "where": r["where"],
                        "L-function": f"from the level-6 curve over the field {r['field']} (not in the LMFDB)",
                        "field discriminant": r["field discriminant"], "bad primes": r["bad primes"]})
    return out


def screened_rows(pp, rd, ex):
    """the first rows of the screened charge and of the Yukawa equation on pcu: K = t - 6 = 1, 2, ..."""
    strip = {r["t"]: r for r in strip_field(pp["pcu"])}
    green = {r["t"]: r for r in (rd or {}).get("outside the band", []) if r["family"] == "pcu"}
    second = {r["t"]: r["moments 1 to 4"][1] for r in (ex or {}).get("moments", {}).get("rows", []) if r["family"] == "pcu"}
    out = []
    for t in sorted(strip):
        if t <= 6:
            continue
        row = {"K": t - 6, "t": t, "L-function": strip[t]["L-function"], "bad primes": strip[t].get("bad primes", strip[t].get("bad primes >= 5"))}
        if "field discriminant" in strip[t]:
            row["field discriminant"] = strip[t]["field discriminant"]
        if t in green:
            row["Green function at the origin (direct sum)"] = green[t]["Green function at the origin"]
            row["(4 pi^2 G)^2 / (W_1 W_2 W_3 W_4)"] = green[t]["ratio"]
        if t in second:
            row["second moment of x_p"] = second[t]
            row["splits into degree 1 and degree 2"] = second[t] > 1.5
        out.append(row)
    return out


def main():
    eq, pp = load("equations.json"), load("per_prime.json")
    rd, pr, ex = load("readings.json"), load("prediction.json"), load("extras.json")
    special = {k: eq[k]["special values"] for k in ("pcu", "bcu", "fcu")}
    families = {
        "pcu": {
            "equation": "X + 1/X + Y + 1/Y + Z + 1/Z = t",
            "special values": special["pcu"],
            "numbers per prime": 3, "size of each": "p",
            "split of the count": "N = q^2 + (-3 + 2 chi(t^2-4) + chi((t^2-4)(t^2-36))) q + 5 + c_q",
            "built from": "the curve with j = j6(h) over the field of h, (h+6)^2 (h+12)^2 = t^2 h (h+8)(h+9); "
                          "a field of degree 4 at 21 of the 23 whole t tried, so not one curve over the rationals",
            "sign character": "chi_D, D = (t^2-4)(t^2-36)",
            "strip": strip_field(pp["pcu"]), "summary": pp["pcu summary"]},
        "bcu": {
            "equation": "X + 1/X + Y + 1/Y + Z + 1/Z + XYZ + 1/(XYZ) = t   (half steps: (x+1/x)(y+1/y)(z+1/z) = t)",
            "special values": special["bcu"],
            "numbers per prime": 3, "size of each": "p",
            "split of the count": "N = q^2 + (-5 - 3 chi(-1) + chi(t^2-64) + 3 chi(-(t^2-64))) q + 13 + 12 chi(-1) + c_q  (half steps)",
            "built from": "one curve over the rationals, j = (t^2-16)^3 / t^2: the numbers are chi_D(p) times (a^2, p, b^2)",
            "sign character": "chi_D, D = t^2-64",
            "strip": strip_bcu(pp["bcu"]), "summary": pp["bcu summary"]},
        "fcu": {
            "equation": "(1 + X + Y + Z)(1 + 1/X + 1/Y + 1/Z) = t + 4",
            "special values": special["fcu"],
            "numbers per prime": 3, "size of each": "p",
            "split of the count": "N = q^2 + (-4 + 3 chi(t(t+4)) + chi(t(t-12))) q + 11 + c_q",
            "built from": "the curve with j = j6(h) over the field of h, h^2 + (12+t) h + 36 + 9t = 0; "
                          "a quadratic field except where t(t-12) is a square (t = 16: the curve 20.a)",
            "sign character": "chi_D, D = t(t-12)",
            "strip": strip_field(pp["fcu"]), "summary": pp["fcu summary"]},
    }
    systems = [
        {"area": "semiconductor", "system": "electron on the simple cubic net (pcu)", "family": "pcu", "map": "t = E",
         "check": eq["pcu"]["uniform wave"]},
        {"area": "semiconductor", "system": "electron on the body-centred cubic net (bcu)", "family": "bcu", "map": "t = E",
         "check": eq["bcu"]["uniform wave"]},
        {"area": "semiconductor", "system": "electron on the face-centred cubic net (fcu)", "family": "fcu", "map": "t = E",
         "check": eq["fcu"]["uniform wave"]},
        {"area": "semiconductor", "system": "electron on the diamond net (dia, the net of silicon)", "family": "fcu",
         "map": "t = E^2 - 4", "check": eq["dia"]["uniform wave"], "special energies": eq["dia"]["special values"]},
        {"area": "plasmas", "system": "screened charge on the simple cubic net", "family": "pcu", "map": "t = K + 6",
         "check": "K = 0 is the uniform wave of the Laplace operator, t = 6"},
        {"area": "nuclear", "system": "meson exchange (Yukawa equation) on the simple cubic net", "family": "pcu",
         "map": "t = K + 6, K = (meson mass x mesh step)^2", "check": "K = 0 is the uniform wave, t = 6"},
    ]
    out = {
        "model": "crystals in three dimensions: simple cubic, body-centred cubic, face-centred cubic, diamond",
        "date": "2026-12-18",
        "systems": systems,
        "families": families,
        "relations between families": [
            {"between": ["dia", "fcu"], "map": "t = E^2 - 4", "kind": "exact: E^2 = (1+X+Y+Z)(1+1/X+1/Y+1/Z)"},
            {"between": ["pcu", "fcu"], "map": "t_pcu^2 = t_fcu (12 - t_fcu) / (t_fcu + 4)",
             "kind": "the pair sums agree up to sign over the fields of p elements",
             "cases": pp["pcu and fcu are one family"]},
            {"between": ["bcu", "the others"], "kind": "no map found; bcu is built from a curve of level 2, the others of level 6"},
        ],
        "split of the count, tests": pp["split of the count"],
    }
    first = screened_rows(pp, rd, ex)
    for sy in systems:
        if sy["area"] in ("plasmas", "nuclear"):
            sy["first rows"] = first
    if rd:
        out["readings"] = rd.get("summary", rd)
    if pr:
        out["prediction"] = pr
    if ex:
        out["relation curve of pcu and fcu"] = ex["relation"]
        out["degree-3 L-function where it is a plain symmetric square"] = ex["degree 3"]
        out["Green function of bcu against values at s = 1"] = ex["L-values, bcu outside the band"]["summary"]
        out["group, moments of x_p"] = ex["moments"]["summary"]
    json.dump(out, open(os.path.join(HERE, "row.json"), "w"), indent=1)
    print("row.json written:", len(systems), "systems,", {k: len(v["strip"]) for k, v in families.items()}, "strip entries")


if __name__ == "__main__":
    main()
