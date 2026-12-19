"""The parity rule away from the band edge: the solutions with j evanescent directions at the other special
values of the 3D and 4D mesh.  Run time: about 1 minute.

    P_j(M) = integral_0^oo exp(-M t) I0(2t)^(n-j) K0(2t)^j dt     converges for M > 2n - 4j, and for M = 2n - 4j when n >= 3.
Cases: 4D saddle M = 4 (12.4.a.a), j = 1..4;  4D centre M = 0 (8.4.a.a), j = 2..4;  3D saddle M = 2 (8.3.d.a), j = 1..3.
Prediction (parity rule): P_j is a fraction times a power of pi times L(s) with s of the parity of j, for j < n.
Also tested: the unmatched density of states at the 4D saddle, 0.0568750762143..., against the P_j(4) and pi^a.
"""
import json
from fractions import Fraction

import mpmath as mp
import cypari

from parity import simple

mp.mp.dps = 30
pari = cypari.pari
pari.allocatemem(10 ** 9)
pari("default(realprecision, 38)")
RHO44 = mp.mpf("0.05687507621430339415148")


def P(n, M, j):
    edge = (M == 2 * n - 4 * j)
    f = lambda t: mp.exp((2 * n - 4 * j - M) * t) * (mp.besseli(0, 2 * t) * mp.exp(-2 * t)) ** (n - j) * (mp.besselk(0, 2 * t) * mp.exp(2 * t)) ** j
    pts = [0, mp.mpf(10) ** -6, mp.mpf(10) ** -3, 0.05, 0.25, 0.5, 1, 2, 4, 8, 16, 32, 64]
    if edge:
        return mp.quad(f, pts + [256, 4096, mp.inf])
    return mp.quad(f, pts + [200])


if __name__ == "__main__":
    out, passed, tried = [], 0, 0
    for n, M, N, k, D, label, pick, svals in ((4, 4, 12, 4, 1, "12.4.a.a", None, (1, 2, 3)), (4, 0, 8, 4, 1, "8.4.a.a", None, (1, 2, 3)),
                                              (3, 2, 8, 3, -8, "8.3.d.a", None, (1, 2))):
        pari(f"mf = mfinit([{N}, {k}, {D}], 1); B = mfeigenbasis(mf)")
        assert int(pari("#B")) == 1, (label, int(pari("#B")))
        pari("L = lfunmf(mf, B[1])")
        Ls = {s: mp.mpf(str(pari(f"real(lfun(L, {s}))"))) for s in svals}
        print(label, "M =", M, {s: mp.nstr(v, 15) for s, v in Ls.items()})
        for j in range(1, n + 1):
            if M < 2 * n - 4 * j:
                continue
            pj = P(n, M, j)
            found = []
            for s, v in Ls.items():
                if abs(v) < mp.mpf(10) ** -20:
                    continue
                for a in range(-8, 9):
                    fr = simple(pj / (v * mp.pi ** a), 2000, mp.mpf(10) ** -16)
                    if fr is not None:
                        found.append((s, a, str(fr)))
            ok = bool(found) and all((s - j) % 2 == 0 for s, a, fr in found)
            if j < n:
                tried += 1
                passed += ok
            print(f"   {n}D M = {M}  P_{j} = {mp.nstr(pj, 20)}:", "; ".join(f"{fr} pi^{a} L({s})" for s, a, fr in found) or "no relation", flush=True)
            rec = {"mesh": n, "M": M, "piece": label, "j": j, "P": mp.nstr(pj, 25), "relations": found}
            if (n, M) == (4, 4):
                rho = [(a, str(fr)) for a in range(-8, 9) for fr in [simple(RHO44 / (pj * mp.pi ** a), 2000, mp.mpf(10) ** -16)] if fr is not None]
                rec["density_relation"] = rho
                if rho:
                    print("      the unmatched density =", rho, "x pi^a x P_%d" % j)
            out.append(rec)
    print(f"parity rule at saddles and centre, j < n: {passed} of {tried}")
    json.dump({"cases": out, "parity": [passed, tried]}, open(__file__.replace(".py", ".json"), "w"), indent=1)
