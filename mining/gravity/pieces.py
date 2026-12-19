"""The pieces of the curved rows as curves over a field with a square root, from PARI, against the counts.

A pair of conjugate eigenvalues mu of the curved mesh (roots of a quadratic) gives the curve
    E_t :  X + 1/X + Y + 1/Y = t,   t = c + mu,       model y^2 = x^3 + (t^2 - 8) x^2 + 16 x,
over K = Q(mu). Its four numbers at p are the numbers of E_t at the primes of K above p.

    A   the sums of powers from PARI against the counts of curved.py over p, p^2, p^3
    B   the strip along c: conductor, bad primes found against predicted (t meets 0, 4, -4 modulo the prime),
        sign, order of the zero at the centre, label in the LMFDB (matched by conductor norm and j)
    C   the value at the centre against the product of the two periods (the densities of states of the two shells)
    D   the spread of the numbers over the primes (the group)
    E   the shells with whole eigenvalues: the cards of the square net

Run time: 3 minutes.   python3 pieces.py
"""
import json, os, sys
from fractions import Fraction
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import cypari                        # noqa: E402
pari = cypari.pari
pari.allocatemem(2 * 10 ** 9)
from route import identify           # noqa: E402
import curved                        # noqa: E402

for _d in (
    """mk(pol, mu, c) = { my(K = nfinit(pol), t = c + Mod(mu, pol)); [K, ellinit([0, t^2 - 8, 0, 16, 0], K), t]; }""",
    """info(pol, mu, c) = { my(v = mk(pol, mu, c), K = v[1], E = v[2], t = v[3], N, fa, pred, odd, bad, ok, j);
  N = ellglobalred(E)[1]; fa = idealfactor(K, N);
  pred = idealfactor(K, t * (t^2 - 16));
  bad = vector(matsize(fa)[1], i, [fa[i,1].p, fa[i,1].f, fa[i,2], fa[i,1]]);
  odd = select(b -> b[1] > 2, bad);
  ok = (#odd == #select(i -> pred[i,1].p > 2, [1..matsize(pred)[1]]));
  for (i = 1, #odd, ok = ok && (idealval(K, t * (t^2 - 16), odd[i][4]) > 0));
  j = lift(E.j);
  [idealnorm(K, N), vector(#bad, i, bad[i][1..3]), ellrootno(E), ok,
   vector(matsize(pred)[1], i, [pred[i,1].p, pred[i,1].f, pred[i,2]]), K.disc, [polcoef(j, 0), polcoef(j, 1)],
   -polcoef(pol, 1)];
}""",
    """sums(pol, mu, c, p) = { my(v = mk(pol, mu, c), K = v[1], E = v[2], P = idealprimedec(K, p), s = [0, 0, 0], a);
  for (i = 1, #P, a = ellap(E, P[i]);
    if (P[i].f == 1, s += [a, a^2 - 2*p, a^3 - 3*p*a], s += [0, 2*a, 0]));
  s;
}""",
    """traces(pol, mu, c, B) = { my(v = mk(pol, mu, c), K = v[1], E = v[2], out = List(), P, N = ellglobalred(E)[1]);
  forprime (p = 3, B, if (K.disc % p == 0 || idealnorm(K, N) % p == 0, next); P = idealprimedec(K, p);
    if (#P == 2, listput(out, [p, ellap(E, P[1]), ellap(E, P[2])]), listput(out, [p, 0, 0])));
  Vec(out);
}""",
    """centre(pol, mu, c) = { my(v = mk(pol, mu, c), L = lfuncreate(v[2]), r = lfunorderzero(L)); [r, lfun(L, 1, r) / r!]; }""",
    """periods(pol, mu, c) = { my(r = polroots(pol), out = List(), t, E);
  for (i = 1, 2, t = c + subst(mu, variable(pol), real(r[i])); E = ellinit([0, t^2 - 8, 0, 16, 0]);
    listput(out, [E.omega[1], if (E.disc > 0, 2, 1)]));
  Vec(out);
}""",
    """rat(t) = { my(E = ellminimalmodel(ellinit([0, t^2 - 8, 0, 16, 0])), g = ellglobalred(E)); [E[1..5], g[1], ellrootno(E)]; }""",
):
    pari(_d.replace(chr(10), ' '))

# name: the field as the LMFDB writes it, mu in its generator a, the quadratic of mu for the counts, label of the field
FAMILIES = {
    "dodecahedron vertices, shells T1 and T2": dict(pol="a^2-a-1", mu="4-2*a", quad=[1, -6, 4], field="2.2.5.1", root="sqrt 5"),
    "dodecahedron faces, shells T1 and T2": dict(pol="a^2-a-1", mu="6-2*a", quad=[1, -10, 20], field="2.2.5.1", root="sqrt 5"),
    "Klein vertices, shells 8 and 8": dict(pol="a^2-2", mu="2-a", quad=[1, -4, 2], field="2.2.8.1", root="sqrt 2"),
    "Klein vertices, shells 6 and 6": dict(pol="a^2-2", mu="3-a", quad=[1, -6, 7], field="2.2.8.1", root="sqrt 2"),
    "Klein vertices, shells 7 and 7": dict(pol="a^2-a-4", mu="4-a", quad=[1, -7, 8], field="2.2.17.1", root="sqrt 17"),
    "Klein faces, shells 8 and 8": dict(pol="a^2-7", mu="7-a", quad=[1, -14, 42], field="2.2.28.1", root="sqrt 7"),
}


def info(f, c):
    N, bad, sign, ok, pred, disc, j, tr = pari(f"info({f['pol']}, {f['mu']}, {c})")
    return dict(c=c, conductor_norm=int(N), bad=[[int(x) for x in b] for b in bad], sign=int(sign),
                rule_holds=bool(int(ok)), predicted=[[int(x) for x in b] for b in pred], disc=int(disc),
                j=[str(j[0]), str(j[1])], trace=int(tr))


def lmfdb(f, inf):
    """the class in the LMFDB with this conductor norm and this j (or its conjugate): [labels]"""
    rows = identify._query("SELECT class_label, jinv, rank, analytic_rank, q_curve FROM ec_nfcurves "
                           "WHERE field_label = %s AND conductor_norm = %s", (f["field"], inf["conductor_norm"]))
    if rows is None:
        return "not looked up"
    j0, j1 = Fraction(inf["j"][0]), Fraction(inf["j"][1])
    mine = {(j0, j1), (j0 + j1 * inf["trace"], -j1)}
    out = {}
    for label, jinv, rank, arank, qc in rows:
        a, b = (Fraction(x) for x in jinv.split(","))
        if (a, b) in mine:
            out[label] = dict(rank=rank, analytic_rank=arank, q_curve=qc)
    return out or "not in the LMFDB"


if __name__ == "__main__":
    res = {}
    # ---- A. PARI against the counts
    for name, f in FAMILIES.items():
        ok = tried = 0
        bad_pred = set()
        for p in (7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
            for c in (4, 5, 6):
                inf = info(f, c)
                if any(b[0] == p for b in inf["bad"]) or inf["disc"] % p == 0:
                    bad_pred.add((p, c))
                    continue
                tried += 1
                ok += [int(x) for x in pari(f"sums({f['pol']}, {f['mu']}, {c}, {p})")] == curved.piece_sums(f["quad"], c, p)
        cj = json.load(open(os.path.join(HERE, "curved.json")))["pieces"]
        failed = [[(r["p"], r["c"]) for r in v["rows"] if r["equation"] is None] for k, v in cj.items()
                  if f"{-f['quad'][1]} mu + {f['quad'][2]} " in k][0]
        ram = {(p, c) for p, c in bad_pred if info(f, c)["disc"] % p == 0}
        res[name] = dict(family=f, pari_equals_counts=f"{ok} of {tried}", bad_pairs=sorted(bad_pred),
                         count_test_failed_at=failed,
                         bad_predicted_equals_bad_found=sorted(set(map(tuple, failed)) | ram) == sorted(bad_pred))
        print(f"{name}: PARI = counts over p, p^2, p^3 at {ok} of {tried} good (p, c)")
        print(f"   bad or ramified (p, c) from the curve: {sorted(bad_pred)}")
        print(f"   pairs where the four numbers failed the count over p^3: {failed}; ramified: {sorted(ram)}")
        sys.stdout.flush()
    # ---- B. the strip along c
    for name, f in FAMILIES.items():
        rows, rule_ok = [], 0
        for c in range(-12, 13):
            inf = info(f, c)
            rule_ok += inf["rule_holds"]
            if inf["conductor_norm"] < 5000:
                inf["lmfdb"] = lmfdb(f, inf)
            if inf["conductor_norm"] * inf["disc"] ** 2 < 3e7:
                r, lead = pari(f"centre({f['pol']}, {f['mu']}, {c})")
                inf["order_of_zero"], inf["leading_value"] = int(r), float(lead)
                if int(r) == 0:                               # C. the value against the two periods
                    per = pari(f"periods({f['pol']}, {f['mu']}, {c})")
                    prod = float(per[0][0]) * float(per[1][0])
                    ratio = float(lead) * abs(inf["disc"]) ** 0.5 / prod
                    best = Fraction(ratio).limit_denominator(4096)
                    inf["value_over_periods"] = dict(ratio=ratio, fraction=str(best), error=abs(ratio - float(best)))
            rows.append(inf)
        res[name]["strip"] = rows
        res[name]["rule_for_odd_bad_primes"] = f"{rule_ok} of {len(rows)}"
        print(f"\n{name}: odd bad primes = primes where t meets 0, 4, -4: {rule_ok} of {len(rows)}")
        for r in rows:
            v = r.get("value_over_periods")
            print(f"  c = {r['c']:3d}  norm {r['conductor_norm']:>9d}  bad {[tuple(b) for b in r['bad']]}  sign {r['sign']:+d}"
                  f"  zero {r.get('order_of_zero', '')}  {('L(1) sqrtD / (per per) = ' + v['fraction'] + ' (err %.1e)' % v['error']) if v else ''}"
                  f"  {r.get('lmfdb', '')}")
        sys.stdout.flush()
    # ---- D. the group: moments of the sum of the four numbers / sqrt p over the good primes below 20000
    for name, f in FAMILIES.items():
        tr = np.array([[int(x) for x in row] for row in pari(f"traces({f['pol']}, {f['mu']}, 4, 20000)")], dtype=float)
        p, a1, a2 = tr[:, 0], tr[:, 1], tr[:, 2]
        x = (a1 + a2) / np.sqrt(p)
        split = (a1 != 0) | (a2 != 0)
        res[name]["group"] = dict(primes=len(p), mean_x2=float(np.mean(x ** 2)), mean_x4=float(np.mean(x ** 4)),
                                  mean_x2_split=float(np.mean(x[split] ** 2)), mean_x4_split=float(np.mean(x[split] ** 4)),
                                  correlation_of_the_two_curves=float(np.mean(a1[split] * a2[split] / p[split])),
                                  share_with_zero_sum=float(np.mean(x == 0)))
        print(f"\n{name}, c = 4, {len(p)} primes: mean x^2 = {np.mean(x**2):.3f}, mean x^4 = {np.mean(x**4):.3f}; "
              f"split primes alone: {np.mean(x[split]**2):.3f}, {np.mean(x[split]**4):.3f}; "
              f"mean a1 a2 / p = {np.mean(a1[split]*a2[split]/p[split]):.3f}; zero sum at {np.mean(x == 0):.3f}")
    # ---- E. the shells with whole eigenvalues are cards of the square net
    shells = {"dodecahedron vertices": {0: "A (x1)", 2: "H (x5)", 3: "G (x4)", 5: "G (x4)"},
              "dodecahedron faces": {0: "A (x1)", 6: "H (x5)"},
              "cube vertices": {0: "A1 (x1)", 2: "T1 (x3)", 4: "T2 (x3)", 6: "A2 (x1)"},
              "Klein vertices": {0: "1 (x1)", 3: "7 (x7)", 5: "3 + 3bar (x6)"},
              "Klein faces": {0: "1 (x1)", 8: "7 (x7)"}}
    res["whole_shells"] = {}
    for name, sh in shells.items():
        out = {}
        for c in range(4, 13):
            for mu, lab in sh.items():
                t = c + mu
                if t in (0, 4, -4):
                    out[f"c={c}, mu={mu}, {lab}"] = "transition"
                    continue
                ai, N, sign = pari(f"rat({t})")
                look = identify.curve([int(v) for v in ai], int(N))
                out[f"c={c}, mu={mu}, {lab}"] = dict(t=t, conductor=int(N), sign=int(sign), card=look.get("L-function"))
        res["whole_shells"][name] = out
        print(f"\n{name}:")
        for c in range(4, 13):
            print(f"  c = {c}: " + "; ".join(f"{lab} t={c+mu}: {out[f'c={c}, mu={mu}, {lab}']['card'] if isinstance(out[f'c={c}, mu={mu}, {lab}'], dict) else 'edge'}" for mu, lab in sh.items()))
    json.dump(res, open(os.path.join(HERE, "pieces.json"), "w"), indent=1)
