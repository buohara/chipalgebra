"""Reference values for the comparison tests (compare.py). Each is independent of the mesh method.

T2  Z0, the 4D one-loop tadpole of lattice perturbation theory. Digits as published:
    S. Capitani, Lattice perturbation theory, Phys. Rept. 382 (2003) 113, hep-lat/0211036
    (known to about 400 digits); S. Laporta, arXiv:0803.1007 (2008).
T3  2D Ising free energy, Onsager, Phys. Rev. 65 (1944) 117:
        -beta f = ln 2 + (1/8 pi^2) int int ln[cosh^2 2K - sinh 2K (cos t1 + cos t2)] dt1 dt2
    and at the transition (sinh 2K = 1): -beta f = ln 2 / 2 + 2 G / pi, G = Catalan's constant.
T4  2D gauge fields, plaquette average (exact; hep-lat/9806017 and references there):
        U(1): I1(b)/I0(b)        SU(2): I2(b)/I1(b)      (b as in the Wilson action; check conventions)
T5  3D Ising transition: K_c = 0.221654626(5), Ferrenberg, Xu, Landau, Phys. Rev. E 97 (2018) 043301.
T6  One-loop two-point function B0 (Passarino-Veltman), in the conventions of LoopTools
    (Hahn and Perez-Victoria, hep-ph/9807565), Delta = 0, mu = 1:
        B0(p2, m1s, m2s) = - int_0^1 ln(x^2 p2 - x (p2 - m1s + m2s) + m2s - i eps) dx
    Published LoopTools output: B0(1000, 50, 80) = -4.406 + 2.704 i (hep-ph/9905354).
"""
import mpmath as mp

Z0_PUBLISHED = "0.154933390231060214"          # digits quoted in arXiv:0803.1007
KC_3D_ISING = (0.221654626, 0.000000005)
B0_LOOPTOOLS_EXAMPLE = ((1000, 50, 80), mp.mpc(-4.406, 2.704))


def onsager(K):
    """-beta f per site of the 2D Ising model, by Onsager's formula (inner integral done exactly)"""
    s, c2 = mp.sinh(2 * K), mp.cosh(2 * K) ** 2

    def inner(t):
        a, b = c2 - s * mp.cos(t), s
        return mp.log((a + mp.sqrt(a * a - b * b)) / 2)
    return mp.log(2) + mp.quad(inner, [0, mp.pi / 2, mp.pi]) / (2 * mp.pi)


def onsager_critical():
    return mp.log(2) / 2 + 2 * mp.catalan / mp.pi


def plaquette_u1(b):
    return mp.besseli(1, b) / mp.besseli(0, b)


def plaquette_su2(b):
    return mp.besseli(2, b) / mp.besseli(1, b)


def B0(p2, m1s, m2s, eps=mp.mpf(10) ** -25):
    f = lambda x: mp.log(x * x * p2 - x * (p2 - m1s + m2s) + m2s - 1j * eps)
    pts = [0, 1]
    disc = (p2 - m1s + m2s) ** 2 - 4 * p2 * m2s
    if p2 and disc > 0:                                    # split at the zeros of the argument
        r = sorted([(p2 - m1s + m2s - mp.sqrt(disc)) / (2 * p2), (p2 - m1s + m2s + mp.sqrt(disc)) / (2 * p2)])
        pts = [0] + [t for t in r if 0 < t < 1] + [1]
    return -mp.quad(f, pts)
