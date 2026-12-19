"""The Green function of the 4D mesh at its special values M = 8, 4, 0 against the forms 6.4.a.a, 12.4.a.a, 8.4.a.a.
Run time: about 1 minute.

G_4(M - i0) = R(M) + i pi rho(M): R is the principal value and rho the density of states. Both come from the
plane (2D) functions by one integral, because the 4D band is the sum of two plane bands:
    rho_2(e) = K(sqrt(1 - e^2/16)) / (2 pi^2)                 for |e| < 4
    R_2(m)   = 2 K(4/m) / (pi m)   for |m| > 4,     sign(m) K(|m|/4) / (2 pi)   for |m| < 4
    R_4(M) = integral rho_2(e) R_2(M - e) de,       rho_4(M) = integral rho_2(e) rho_2(M - e) de.
Checks before use: integral of rho_2 = 1; R_4(8) equals the direct integral of green.py; R_4(10) equals the
direct integral at M = 10.
"""
import json
import mpmath as mp
import cypari

mp.mp.dps = 40
pari = cypari.pari
pari.allocatemem(10 ** 9)
pari("default(realprecision, 50)")


def Kc(mc):
    """K with the complementary parameter mc = 1 - k^2, safe where mc is tiny (K grows like a logarithm)"""
    if mc <= 0:
        return mp.mpf(0)                                        # a single point of the integrand
    if mc < mp.mpf(10) ** -24:
        l = mp.log(4 / mp.sqrt(mc))
        return l + mc / 4 * (l - 1)
    return mp.ellipk(1 - mc)


def rho2(e):
    e = abs(e)
    return Kc(e * e / 16) / (2 * mp.pi ** 2) if e < 4 else mp.mpf(0)


def R2(m):
    a = abs(m)
    if a > 4:
        return mp.sign(m) * 2 * Kc((a - 4) * (a + 4) / (a * a)) / (mp.pi * a)
    return mp.sign(m) * Kc((4 - a) * (4 + a) / 16) / (2 * mp.pi)


def R4(M):
    pts = sorted({mp.mpf(-4), mp.mpf(0), mp.mpf(4)} | {mp.mpf(x) for x in (M - 4, M, M + 4) if -4 < x < 4})
    return mp.quad(lambda e: rho2(e) * R2(M - e), pts)


def rho4(M):
    lo, hi = max(-4, M - 4), min(4, M + 4)
    pts = sorted({mp.mpf(lo), mp.mpf(hi)} | {mp.mpf(x) for x in (0, M) if lo < x < hi})
    return mp.quad(lambda e: rho2(e) * rho2(M - e), pts)


if __name__ == "__main__":
    from green import G, G_edge
    print("integral of rho_2 =", mp.nstr(mp.quad(rho2, [-4, 0, 4]), 30))
    g8 = G_edge(4)[0]
    mp.mp.dps = 40
    print("R_4(8) - direct =", mp.nstr(R4(8) - g8, 5), "   R_4(10) - direct =", mp.nstr(R4(10) - G(4, 10), 5))
    vals = {"R8": R4(8), "R4": R4(4), "rho4": rho4(4), "rho0": rho4(0), "R0": R4(0), "rho8": rho4(8)}
    for k, v in vals.items():
        print(k, "=", mp.nstr(v, 32))
    json.dump({k: mp.nstr(v, 36) for k, v in vals.items()}, open(__file__.replace(".py", ".json"), "w"), indent=1)
    forms = {"6.4.a.a": (6, "R8", None), "12.4.a.a": (12, "R4", "rho4"), "8.4.a.a": (8, None, "rho0")}
    for label, (N, rname, dname) in forms.items():
        pari(f"mf = mfinit([{N}, 4], 1); f = mfeigenbasis(mf)[1]; L = lfunmf(mf, f)")
        print(label, "a_n:", pari("mfcoefs(f, 8)"), " dim of new space:", pari("#mfeigenbasis(mf)"))
        pari("L1 = lfun(L, 1); L2 = lfun(L, 2)")
        print("   L(1) =", pari("L1"), " L(2) =", pari("L2"))
        for name in (rname, dname):
            if name is None:
                continue
            pari(f"x = {mp.nstr(vals[name], 36)}")
            for a in range(-4, 5):
                for Ln in ("L1", "L2"):
                    v = pari(f"lindep([x, {Ln} * Pi^{a}], 28)")
                    if len(v) == 2 and max(abs(int(c)) for c in v) < 10 ** 5:
                        print(f"   {name} : {int(v[0])} x + {int(v[1])} {Ln} pi^{a} = 0")
