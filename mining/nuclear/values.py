"""The Green function of the 3D and 4D mesh at every special value, against the values of the piece met there.
Run time: about 1 minute.  Prints one line per relation with the number of digits that agree.

Also (labelled as an estimate): where the two nucleon channels sit on the 3D strip for one choice of spacing.
"""
import json

import mpmath as mp
import cypari

from saddles import R4, rho4
from special3d import R3, rho3
from green import G_edge, G

mp.mp.dps = 45
pari = cypari.pari
pari.allocatemem(2 * 10 ** 9)
pari("default(realprecision, 60)")


def lvals(N, k, D, pick):
    """L(1), L(2) of the form of level N, weight k, character D whose a_5, a_7 equal pick"""
    pari(f"mf = mfinit([{N}, {k}, {D}], 1); B = mfeigenbasis(mf)")
    for i in range(1, int(pari("#B")) + 1):
        co = pari(f"mfcoefs(B[{i}], 12)")
        if [int(co[5]), int(co[7])] == pick:
            pari(f"L = lfunmf(mf, B[{i}])")
            return [mp.mpf(str(pari(f"lfun(L, {s})"))) for s in (1, 2)]
    raise ValueError("form not found")


def digits(a, b):
    d = abs(a - b)
    return 45 if d == 0 else int(-mp.log10(d / abs(a)))


if __name__ == "__main__":
    pi2 = mp.pi ** 2
    rows = []
    L = lvals(24, 3, -24, [2, -10])
    rows.append(("3D", "band edge M = 6", "G", G_edge(3)[0], "3 L(24.3.h.a, 2) / pi^2", 3 * L[1] / pi2))
    L = lvals(8, 3, -8, [0, 0])
    rows.append(("3D", "saddle M = 2", "principal value", R3(2), "6 L(8.3.d.a, 2) / pi^2", 6 * L[1] / pi2))
    rows.append(("3D", "saddle M = 2", "density of states", rho3(2), "6 L(8.3.d.a, 1) / pi^2", 6 * L[0] / pi2))
    L = lvals(6, 4, 1, [6, -16])
    rows.append(("4D", "band edge M = 8", "G", G_edge(4)[0], "3 L(6.4.a.a, 2) / pi^2", 3 * L[1] / pi2))
    L = lvals(12, 4, 1, [-18, 8])
    rows.append(("4D", "saddle M = 4", "principal value", R4(4), "3 L(12.4.a.a, 2) / pi^2", 3 * L[1] / pi2))
    L12 = L
    L = lvals(8, 4, 1, [-2, 24])
    rows.append(("4D", "band centre M = 0", "density of states", rho4(0), "4 L(8.4.a.a, 1) / pi^2", 4 * L[0] / pi2))
    out = []
    for dim, where, what, lhs, name, rhs in rows:
        d = digits(lhs, rhs)
        print(f"{dim}  {where:18s} {what:18s} = {mp.nstr(lhs, 22)}  = {name:26s} digits {d}")
        out.append([dim, where, what, mp.nstr(lhs, 30), name, d])
    r = rho4(4)
    print(f"4D  saddle M = 4       density of states  = {mp.nstr(r, 22)}  not matched;  pi^2 rho / L(12.4.a.a, 1) = {mp.nstr(r * pi2 / L12[0], 15)}")
    print("thresholds: 3D V =", mp.nstr(1 / rows[0][3], 15), "  4D V =", mp.nstr(1 / rows[3][3], 15))
    json.dump(out, open(__file__.replace(".py", ".json"), "w"), indent=1)

    # estimate: the two nucleon channels on the 3D strip, spacing a = 1.97 fm (hbar^2 / m = 41.47 MeV fm^2)
    a, h2m = mp.mpf("1.97"), mp.mpf("41.47")
    t = h2m / a ** 2                                             # hopping of the relative motion in MeV
    Gc = rows[0][3]
    B = mp.mpf("2.2246")
    Vt = 1 / G(3, 6 + B / t)
    Vs = 1 / (Gc + a / (4 * mp.pi * mp.mpf("23.7")))             # 1/V - 1/V_c = -a / (4 pi a_s), a_s = -23.7 fm
    print(f"estimate, a = 1.97 fm: hopping {mp.nstr(t, 5)} MeV; deuteron (B = 2.2246 MeV) at V / V_c = {mp.nstr(Vt * Gc, 5)};"
          f" neutron pair (a_s = -23.7 fm) at V / V_c = {mp.nstr(Vs * Gc, 5)}")
