"""Writes row.json from the results of the other scripts, and prints two worked cases of the count.

Run time: 5 s.   python3 row.py   (after meshes, curved, pieces, checks, split, sphere3, spin, spin_pieces, ladder, spin2, cubic, cubic_lookup, waves, slope, units, second, regge)
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import meshes, curved               # noqa: E402

J = {n: json.load(open(os.path.join(HERE, n + ".json"))) for n in
     ("meshes", "curved", "pieces", "checks", "split", "sphere3", "spin", "spin_pieces", "ladder", "spin2", "cubic", "waves", "slope", "units", "second", "regge", "units_signs")}


def worked(N, c, p):
    m = meshes.mesh(N)
    L0 = meshes.laplacians(m)[0]
    F, N2 = curved.field(p)
    plain = curved.kernel_count(L0, c, p)
    parts, total = [], 0
    for poly, mult in curved.factors(L0):
        for r in curved.roots_mod(poly, F):
            t = (c + r) % p
            a = p - 3 - int(N2[t])
            parts.append(dict(shell=poly, multiplicity=mult, t_mod_p=t, a=a))
            total += mult * (p - 3 - a)
    return dict(N=N, c=c, p=p, plain_count=plain, from_pieces=total, parts=parts)


w1, w2 = worked(4, 8, 11), worked(5, 5, 19)
for w in (w1, w2):
    print(f"N = {w['N']}, c = {w['c']}, p = {w['p']}: plain count {w['plain_count']}, from the pieces {w['from_pieces']}")
    for q in w["parts"]:
        print(f"    shell {q['shell']} x{q['multiplicity']}: t = {q['t_mod_p']} mod p, a = {q['a']}, gives {q['multiplicity']} x ({w['p']} - 3 - ({q['a']}))")

P, C = J["pieces"], J["checks"]


def strip(name, keep=("c", "conductor_norm", "bad", "sign", "order_of_zero", "lmfdb")):
    out = []
    for r in P[name]["strip"]:
        row = {k: r[k] for k in keep if k in r}
        if isinstance(row.get("lmfdb"), dict):
            row["lmfdb"] = sorted(row["lmfdb"])
        if "value_over_periods" in r:
            row["L(1) sqrt(D) / (period x period)"] = r["value_over_periods"]["fraction"]
        out.append(row)
    return out


fams = [k for k in P if "strip" in P[k]]
good = sum(int(P[k]["pari_equals_counts"].split()[0]) for k in fams)
tried = sum(int(P[k]["pari_equals_counts"].split()[2]) for k in fams)
rule = sum(int(P[k]["rule_for_odd_bad_primes"].split()[0]) for k in fams)
rule_n = sum(int(P[k]["rule_for_odd_bad_primes"].split()[2]) for k in fams)
weight1 = [(lab, r["c1"], r["conductor"], [x["instances"][0].split("holomorphic/")[1] for x in r["lmfdb"]])
           for lab, rows in J["sphere3"]["600-cell conjugate shells"].items() for r in rows
           if r.get("real_embeddings") == 2 and r.get("lmfdb")]
odd_cases = sum(1 for rows in J["sphere3"]["600-cell conjugate shells"].values() for r in rows if r.get("real_embeddings") == 2)
even_looked = [r for rows in J["sphere3"]["600-cell conjugate shells"].values() for r in rows
               if r.get("real_embeddings") in (0, 4) and r.get("lmfdb") is not None]

row = {
    "model": "gravity: a field on (a mesh of constant curvature) x (a flat mesh); the curvature is a fixed background",
    "folder": "mining/gravity",
    "area": "gravity",
    "rung": "gravity",
    "way": "by equation; the values at the centre by value",
    "symmetry_group": "rotation group of the curved mesh {N,3}: PSL(2, Z/N) (tetrahedron 12, cube 24, dodecahedron 60, Klein 168); "
                      "600-cell: (binary icosahedral group x itself) / +-1; times the symmetries of the flat part",
    "parameter": "c = 4 + m^2 on (curved 2D) x (square net); c1 = 2 + m^2 on (curved 3D) x (line)",
    "notation": "u = X + 1/X for a flat step factor X; mu = eigenvalue ('shell') of (grad + div)^2 on the cells of the curved mesh; t = c + mu",
    "equations": {
        "two_curved_two_flat": "u3 + u4 = c + mu      (every shell mu gives the square-net curve X + 1/X + Y + 1/Y = t at t = c + mu)",
        "three_curved_one_flat": "u4 = c1 + mu",
        "source": "README, field with mass: sum over edges e at n of [phi(end of e) - phi(n)] = m^2 phi(n), on the product mesh",
        "checks": "constant field, m = 0: mu = 0, u3 = u4 = 2, c = 4. Flat limit: N = 6 is a torus of hexagons, whole shells only, "
                  "and a field with spin has the spectrum of the scalar there (3 of 3 spins). Sum of the missing angles = 2 pi x Euler "
                  "number for N = 3..13 (11 of 11). Plain count of fields modulo p = sum of the pieces in "
                  f"{sum(v['equal'] for k, v in C.items() if k.startswith('N='))} of "
                  f"{sum(v['equal'] + v['differ'] for k, v in C.items() if k.startswith('N='))} cases; every difference is at a prime "
                  "where two shells agree modulo p",
        "worked_cases": [w1, w2],
    },
    "free_spin_2_on_the_flat_mesh": dict(J["spin2"], result="with mass: 5 x the free-field card at M = 8 + m^2; without mass 4 pure "
                                         "turns of the frame off the equation and 6 = 4 + 2 on it; no new piece"),
    "degree": {
        "whole shell": "2 numbers of size sqrt p (a card of the square net), times the dimension of the representation",
        "pair of conjugate shells in Q(sqrt d)": "4 numbers of size sqrt p (a curve over Q(sqrt d))",
        "three conjugate shells": "6 numbers of size sqrt p (a curve over a cubic field): " + "; ".join(v["six_numbers_pass"] for v in J["cubic"].values()),
        "shells of degree 4 and 6": "8 and 12 numbers expected (N = 11, 12, 13); not counted",
        "three curved directions": "1 number of size 1 for a whole shell, 2 numbers of size 1 for a pair",
        "note": "each curved plane removes two step factors; the size falls from p^(3/2) to sqrt p to 1",
    },
    "shells": {str(N): dict(vertices=J["meshes"][str(N)]["L0"], edges=J["meshes"][str(N)]["L1"], faces=J["meshes"][str(N)]["L2"])
               for N in (3, 4, 5, 6, 7, 8)},
    "fields_by_N": {N: sorted({(r["degree"], r["field_disc"]) for r in J["ladder"][N]["vertices"] + J["ladder"][N]["faces"] if r["degree"] > 1})
                    for N in J["ladder"] if N != "line_W"},
    "pieces": {
        "whole_shells": J["pieces"]["whole_shells"],
        "pairs_of_conjugate_shells": {k: dict(family=P[k]["family"], count_equals_curve=P[k]["pari_equals_counts"],
                                              bad_primes_rule=P[k]["rule_for_odd_bad_primes"], group=P[k].get("group"),
                                              strip=strip(k)) for k in fams},
        "at_the_centre_of_a_pair": J["split"],
        "spin_2": {k: (dict(family=v["family"], count_equals_curve=v["pari_equals_counts"], bad_primes_rule=v["rule_for_odd_bad_primes"],
                            strip=[{kk: (sorted(r[kk]) if isinstance(r.get(kk), dict) else r[kk]) for kk in ("c", "conductor_norm", "sign", "order_of_zero", "lmfdb") if kk in r}
                                   for r in v["strip"]]) if isinstance(v, dict) and "strip" in v else v)
                   for k, v in J["spin_pieces"].items()},
        "spin_shells": {N: {s: v["shells"] for s, v in J["spin"][N].items() if s.startswith("s=") and isinstance(v, dict)} for N in J["spin"]},
        "three_sphere": J["sphere3"],
        "regge_equation_on_the_three_sphere_meshes": J["regge"],
        "three_conjugate_shells": {k: {kk: vv for kk, vv in v.items() if kk != "rows"} for k, v in J["cubic"].items()},
    },
    "exact_waves": dict(tally=J["waves"]["tally"], slope=J["slope"]["summary"],
                        zero_with_a_wave="33 of 33 (31 in the first box; dodecahedron c = 8 in box 16; Klein faces c = -1 in box 40)",
                        unit_waves=J["units"], larger_box=J["second"], sign_along_the_unit_waves=J["units_signs"],
                        double_zeros="dodecahedron pair at c = 15 and c = 44: sign +, zero of order 2, predicted from the unit wave "
                                     "(-1/phi, phi^6) and (-1/phi, phi^8); two independent waves found at 2 of 2; "
                                     "(L''(1)/2) sqrt5 / (period x period x regulator) = 4 and 32",
                        by_family={k: v for k, v in J["slope"].items() if k != "summary"},
                        worked_case="massless dodecahedron, c = 4, t = 7 - sqrt5: X = -1/phi = (1 - sqrt5)/2, Y = phi^4 = (7 + 3 sqrt5)/2; "
                                    "X + 1/X = -sqrt5, Y + 1/Y = 7; the wave never returns; height 1.459772; slope ratio 4"),
    "cards_without_counterpart": {
        "4 numbers of size sqrt p, curve over a real quadratic field, group N(SU(2) x SU(2))":
            sorted({lab for k in fams for r in P[k]["strip"] if isinstance(r.get("lmfdb"), dict) for lab in r["lmfdb"]}
                   | {lab for v in J["spin_pieces"].values() if isinstance(v, dict) and "strip" in v for r in v["strip"]
                      if isinstance(r.get("lmfdb"), dict) for lab in r["lmfdb"]}),
        "the same, above the range of the LMFDB or not in it": "dodecahedron vertices at the massless point c = 4: conductor norm 20416, sign -, zero of order 1",
        "2 numbers of size sqrt p over Q, not in the deck": sorted({o["card"] for v in J["split"].values() for o in v["cards"] if not o["in_deck"]}),
        "2 numbers of size 1, weight-1 forms": weight1,
        "2 numbers of size 1, even kind": f"{len(even_looked)} looked up, none in the LMFDB",
    },
    "conjecture": {
        "degree": "contradicts 'the dimension of the mesh': a curved plane gives 2 or 4 numbers of size sqrt p per shell in place of 4 of size p^(3/2)",
        "transitions": "the special values of a pair are irrational (c = -mu, 4 - mu, -4 - mu); no whole c meets them",
        "conductor": f"supports: odd bad primes are the primes of the field where t meets 0, 4, -4, {rule} of {rule_n}; "
                     + C["even_powers"],
        "fingerprint": dict(C["shared"], note="dual cells (vertices and faces) carry the same L-functions at shifted c"),
        "values": f"supports: L(1) sqrt(D) / (real period x real period) is one of {C['values']['fractions']} in {C['values']['cases']} of "
                  f"{C['values']['cases']} cases with sign +, error below {C['values']['max_error']:.0e}; the real period is 2 pi^2 x density of "
                  "states at t inside the band and (8 pi^2 / t) x density of states at 16 / t outside (6 of 6 each)",
        "rank": dict(C["sign_and_zero"], note="order of the zero at the centre against the sign", waves=J["waves"]["tally"],
                     slope="L'(1) sqrt(d) / (period x period x height of the wave) is a simple fraction in " + J["slope"]["summary"]["simple_fraction"]),
        "group": "the rotation group indexes the shells and gives the multiplicities; its character field gives the field of the pair; "
                 "the group of a pair is the normaliser of SU(2) x SU(2): mean x^2 near 1 and mean x^4 near 5 at 6 of 6 families",
        "prediction": "39.a predicted on the {13,3} mesh from the line W = t^2, then counted: 11 of 11 primes; 3 never bad for sqrt 5: 0 of 107 strips; "
                      "a zero at c = 15, 44 predicted from a unit wave: 2 of 2 (both of order 2); a second wave predicted from the double zero: 2 of 2; "
                      "a wave predicted from a zero where the first box had none: 2 of 2",
    },
    "count_test": dict(passes_at_good_pairs=f"{good} of {tried}",
                       note="the test with one further count also passes at 7 of 38 bad pairs (t = 4 with -1 not a square, or a ramified prime with sum 0)"),
}
json.dump(row, open(os.path.join(HERE, "row.json"), "w"), indent=1)
print("row.json written;", good, "of", tried, "count = curve;", rule, "of", rule_n, "bad primes rule")
print("without counterpart:", json.dumps(row["cards_without_counterpart"], indent=1)[:1800])
