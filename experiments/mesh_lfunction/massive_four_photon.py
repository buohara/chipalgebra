"""Four photons on one massive electron loop (m = 1/2), 2D mesh. All photons polarised along y,
momenta p_j along x, sum zero. Pieces at zero momentum are identified in terms of A1, A2;
the sum must vanish there, and its first surviving term is C * p1 p2 p3 p4."""
import sys, os, math, numpy as np, mpmath as mp
sys.path.insert(0, os.path.dirname(__file__))
from four_photon import pieces
mp.mp.dps = 30
mass = 0.5
A1 = mp.mpf("1.01619936009705823206947392361"); A2 = mp.mpf("1.44453264050169104144541425304")

def ident(x):
    rel = mp.pslq([mp.mpf(float(x)), mp.mpf(1), A1, A2], maxcoeff=5000, maxsteps=100000, tol=mp.mpf(10) ** -12)
    if rel is None or rel[0] == 0: return "not identified"
    d = -rel[0]
    return " + ".join("%s%s" % (mp.nstr(mp.mpf(c) / d, 6) if abs(d) == 1 else "(%d/%d)" % (c * (1 if d > 0 else -1), abs(d)), nm) for c, nm in zip(rel[1:], ("", "*A1", "*A2")) if c)

P0 = pieces(128, [(1, (0, 0))] * 4, mass)
print("zero momentum, each class of diagram:")
for k, v in sorted(P0.items()): print("   %-36s % .12f   = %s" % (k, v.real, ident(v.real)))
print("   SUM = %.2e" % sum(P0.values()).real)

for n in [(1, 2, 3, -6), (1, 1, 2, -4)]:
    print("momenta along x:", n)
    prev = None
    for N in (128, 256, 512):
        P = pieces(N, [(1, (p, 0)) for p in n], mass)
        tot = sum(P.values()).real
        C = tot / (np.prod(n) * (2 * np.pi / N) ** 4)
        ext = "" if prev is None else "   extrapolated C = %.7f" % (C + (C - prev) / 3)
        print("   N=%3d  largest piece = %.4f   sum = % .3e   sum/(p1 p2 p3 p4) = %.7f%s" % (N, max(abs(v) for v in P.values()), tot, C, ext))
        prev = C
