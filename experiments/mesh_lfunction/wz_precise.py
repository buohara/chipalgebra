"""W and Z (sign -): L-functions with more coefficients, then a search for the Higgs-shaped formula.

Higgs: L(2) = -(pi^2/32) W02, W02 = c0 + W01 log z (periods4d.py). For W, Z: L'(2) pi^k against small groups of
{c0, W01, W01 log q (q = 2, 3, 5, 7, 11, 13, 17, 29), and the other cross-products split by powers of log z}.
Usage: python3 wz_precise.py W [B]
"""
import itertools
import json
import sys

import mpmath as mp

import periods4d as P


def split_minors(M):
    """cross-products y_i th y_j - y_j th y_i as polynomials in log z: {name_log^k: coefficient}"""
    z, orig, parts = mp.mpf(1) / M ** 2, mp.log, {}
    for i, j in ((0, 1), (0, 2), (0, 3), (1, 3), (2, 3)):
        cs = []
        for Lf in range(4):
            P.mp.log = lambda x, L=Lf: mp.mpf(L)
            y, ty = P.periods(z)
            cs.append(y[i] * ty[j] - y[j] * ty[i])
        P.mp.log = orig
        c = mp.lu_solve(mp.matrix([[mp.mpf(L) ** k for k in range(4)] for L in range(4)]), mp.matrix(cs))
        for k in range(4):
            if abs(c[k]) > mp.mpf(10) ** -(mp.mp.dps - 10):
                parts[f"W{i}{j}_log^{k}"] = c[k]
    return parts


if __name__ == "__main__":
    import cypari
    name = sys.argv[1]
    B = int(sys.argv[2]) if len(sys.argv) > 2 else 400000
    pari = cypari.pari
    pari.allocatemem(5 * 10 ** 9)
    pari.default("realprecision", 60)
    M, N, eps, fac = P.CASES[name][0], P.CASES[name][2], P.CASES[name][3], P.CASES[name][4]
    P.CASES[name] = (M, B, N, eps, fac)
    P.build_L(name, pari)
    print(f"{name}: built with {B} coefficients; functional equation to", -int(pari("lfuncheckfeq(L)")), "bits", flush=True)
    vals = {s: str(pari(f"lfun(L,{a})" if d == 0 else f"lfun(L,{a},{d})")) for s, a, d in (("L'(2)", 2, 1), ("L(3)", 3, 0), ("L(4)", 4, 0), ("L'''(2)", 2, 3))}
    print(vals, flush=True)
    json.dump(vals, open(f"lvalues_{name}.json", "w"), indent=1)
    mp.mp.dps = 60
    parts = split_minors(M)
    W01 = parts["W01_log^0"]
    logs = {f"W01 log {q}": W01 * mp.log(q) for q in (2, 3, 5, 7, 11, 13, 17, 29)}
    basis = {**parts, **logs}
    mp.mp.dps = 45
    tol = mp.mpf(10) ** -38
    for tn in ("L'(2)", "L(3)"):
        val = mp.mpf(vals[tn].replace(" E", "e"))
        hits = 0
        for k in range(-4, 5):
            for r in (1, 2, 3):
                for combo in itertools.combinations(basis, r):
                    rel = mp.pslq([val * mp.pi ** k] + [basis[c] for c in combo], maxcoeff=10 ** 5, maxsteps=10 ** 5, tol=tol)
                    if rel and rel[0]:
                        print(f"   {tn} pi^{k}: {rel} {list(combo)}", flush=True)
                        hits += 1
        print(f"{name} {tn}: {hits} relations (38 digits)", flush=True)
