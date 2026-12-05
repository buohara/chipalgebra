"""One level deeper for p = 5: meshes 5, 25, 125, 625, everything modulo 5^4.
Prints successive refinement ratios for g, S2, S3, S4, read modulo 5^2 and 5^3."""
import sys, io, contextlib, os
sys.path.insert(0, os.path.dirname(__file__))
with contextlib.redirect_stdout(io.StringIO()):
    from interaction_levels import sums
p, mod = 5, 5 ** 4
for r in (2, 3):
    M = pow(r, p ** 3, mod)
    u = [sums(p ** s, M, mod, p) for s in (1, 2, 3, 4)]
    print("M = %d (= %d mod 5)" % (M, r))
    for key in ("g", "S2", "S3", "S4"):
        vals = [x[key] for x in u]
        if any(v % p == 0 for v in vals[:3]): print("   %-3s divisible by 5 at some level: %s" % (key, vals)); continue
        R = [vals[i + 1] * pow(vals[i], -1, mod) % mod for i in range(3)]
        print("   %-3s ratios mod 25: %s    mod 125: %s" % (key, [x % 25 for x in R], [x % 125 for x in R]))
