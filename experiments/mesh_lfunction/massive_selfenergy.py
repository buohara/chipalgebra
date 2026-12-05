"""Massive electron (m = 1/2) on the infinite 2D mesh. With this mass the electron's mass shell
sin^2 k1 + sin^2 k2 + m^2 = 0 is the same curve (5 = X + 1/X + Y + 1/Y, X = e^{2ik}) as before.
Building blocks:  A1 = average of 1/den,  A2 = average of 1/den^2,  den = sin^2 k1 + sin^2 k2 + m^2.
  A1 = 4 G0 is an L-value (G0 = L(E',1)/2pi);  A2 is the other kind of number (rate of change with mass).
Question: the simplest charge-conserving massive quantity is the q^2 coefficient of the photon self-energy.
Is it  a + b*A1  (an L-value plus a fraction), or does it need A2?"""
import sympy as sp, mpmath as mp
mp.mp.dps = 40
m = sp.Rational(1, 2)
k1, k2, q = sp.symbols("k1 k2 q", real=True)
s1, s2, c2 = sp.sin(k1), sp.sin(k2), sp.cos(k2)
den = s1**2 + s2**2 + m**2
denq = sp.sin(k1 + q)**2 + s2**2 + m**2
contact = 2 * s2**2 / den
loop = c2**2 * (-2 * s2**2 + 2 * s1 * sp.sin(k1 + q) + 2 * m**2) / (den * denq)
exprs = {"Pi(0)": contact - loop.subs(q, 0), "Pi''(0)": -sp.diff(loop, q, 2).subs(q, 0),
         "contact": contact, "loop(0)": loop.subs(q, 0), "A1": 1 / den, "A2": 1 / den**2}
N = 192
pts = [2 * mp.pi * (j + mp.mpf(1) / 2) / N for j in range(N // 2)]        # integrand is even in each k: half range suffices
val = {}
for name, e in exprs.items():
    f = sp.lambdify((k1, k2), e, "mpmath")
    val[name] = sum(f(a, b) for a in pts for b in pts) / (N // 2) ** 2
for name in val: print("%-9s = %s" % (name, mp.nstr(val[name], 30)))
G0 = 2 / (mp.pi * 5) * mp.ellipk(mp.mpf(16) / 25)
print("A1 - 4 G0 =", mp.nstr(val["A1"] - 4 * G0, 5))

def hunt(name, target, basis):
    names, vals = zip(*basis)
    rel = mp.pslq([target] + list(vals), maxcoeff=10**6, maxsteps=10**6)
    if rel is None: print(name, ": no relation found"); return
    print(name, ":  ", " + ".join("(%d)*%s" % (c, nm) for c, nm in zip(rel, (name,) + names) if c), "= 0")
B = [("1", mp.mpf(1)), ("A1", val["A1"]), ("A2", val["A2"])]
hunt("contact", val["contact"], B)
hunt("loop(0)", val["loop(0)"], B)
hunt("Pi''(0)", val["Pi''(0)"], B)
hunt("Pi''(0) without A2", val["Pi''(0)"], B[:2])
