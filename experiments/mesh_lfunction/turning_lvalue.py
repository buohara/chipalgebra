"""Turning field (quarter turns that do not commute): is the free energy a value of its L-function?

Constraint (see rotor_constraint.py):  P = (m - u - v)^2 + (u^2 - 4) + (v^2 - 4) = 0.
The piece of the count that the free energy can see belongs to the genus-2 curve

    y^2 = (-3s^2 + 4ms - 2m^2 + 16) (2s^2 - 2(m+2)s + m^2) (2s^2 - 2(m-2)s + m^2),

whose L-function has a degree-4 factor at each prime. PARI supplies the factors at odd primes.
The factor at 2 and the power of 2 in the conductor are found by trying candidates until the
functional equation holds; that it then holds to full precision is the check.

Measured, m = 5: factor at 2 is 1 - T, conductor 2^5 * 3 * 5 * 41 = 19680, sign +1, functional
equation to 141 bits. L(2) = 1.43512759066..., L''(0) = 36.2431661722... = N L(2) / (8 pi^4).
Wave integral 2.60632709587... No relation a * integral + b * L''(0) + c * log 2 = 0 with whole
numbers up to a million. So the free energy is not a rational multiple of this L-value.

Needs cypari (PARI). Run:  python3 turning_lvalue.py [m]      (search for the factor at 2 if m != 5)
"""
import sys

import cypari
import mpmath as mp

pari = cypari.pari
pari.allocatemem(6 * 10 ** 9)
mp.mp.dps = 40

KNOWN = {5: ("1-T", 5, 1)}          # m: (factor at 2, power of 2 in the conductor, sign)
CANDIDATES = ["1", "1-T", "1+T", "1-T^2", "1+T^2", "(1-T)^2", "(1+T)^2", "1+T+T^2", "1-T+T^2",
              "1+2*T^2", "1-2*T^2", "1-T+2*T^2", "1+T+2*T^2", "1-2*T+2*T^2", "1+2*T+2*T^2",
              "(1-T)*(1+2*T^2)", "(1+T)*(1+2*T^2)", "(1-T)*(1-T+2*T^2)", "(1+T)*(1-T+2*T^2)",
              "(1-T)*(1+T+2*T^2)", "(1+T)*(1+T+2*T^2)", "(1-T)*(1-2*T+2*T^2)", "(1+T)*(1-2*T+2*T^2)",
              "(1-T)*(1+2*T+2*T^2)", "(1+T)*(1+2*T+2*T^2)"]

# coefficients with a chosen factor F at 2: a(2^k * odd) = (coefficient k of 1/F) * a0(odd)
pari("""mk(F, n) = { my(c = Vec(1/(F + O('T^24))), v = vector(n));
  for(i = 1, n, my(k = valuation(i, 2)); v[i] = c[k+1] * v0[i >> k]); v }""")


def curve(m):
    return f"(-3*x^2+{4*m}*x+{-2*m*m+16})*(2*x^2-{2*(m+2)}*x+{m*m})*(2*x^2-{2*(m-2)}*x+{m*m})"


def search(odd, nmax=60000):
    pari("default(realbitprecision, 64)")
    pari(f"v0 = lfunan(L0, {nmax});")
    found = []
    for F in CANDIDATES:
        for e in range(16):
            N = odd * 2 ** e
            if 30 * N ** 0.5 > nmax:
                continue
            for eps in (1, -1):
                try:
                    bits = int(pari(f"lfuncheckfeq(lfuncreate([mk({F}, {nmax}), 0, [0,0,1,1], 2, {N}, {eps}]))"))
                except Exception:
                    continue
                found.append((bits, F, e, eps))
    found.sort()
    print("   best candidates (bits, factor at 2, power of 2, sign):", found[:3])
    return found[0][1:]


def wave_integral(m):
    """Average of log P over all waves. The average over the y wave number is done in closed form."""
    def g(c):
        r = (c + mp.sqrt(c * c - 4)) / 2
        return mp.log(max(abs(r), abs(1 / r)))

    def inner(k):
        u = 2 * mp.cos(k)
        d = mp.sqrt(mp.mpc(16 - 2 * u * u - (m - u) ** 2))
        return mp.log(2) + g(((m - u) + d) / 2) + g(((m - u) - d) / 2)

    return mp.quad(inner, mp.linspace(0, mp.pi, 17)) / mp.pi


m = int(sys.argv[1]) if len(sys.argv) > 1 else 5
pari(f"L0 = lfungenus2({curve(m)});")            # PARI warns that the power of 2 is unknown
odd = int(pari("L0[5]"))
print(f"m = {m}: odd part of the conductor {odd}")
F, e, eps = KNOWN[m] if m in KNOWN else search(odd)
N = odd * 2 ** e

pari("default(realprecision, 38)")
nmax = 400000
pari(f"v0 = lfunan(L0, {nmax});")
pari(f"L = lfuncreate([mk({F}, {nmax}), 0, [0,0,1,1], 2, {N}, {eps}]);")
print(f"   factor at 2: {F},  conductor {N},  sign {eps:+d},  functional equation (bits): {pari('lfuncheckfeq(L)')}")
L2 = mp.mpf(str(pari("lfun(L, 2)")))
Ldd = mp.mpf(str(pari("lfun(L, 0, 2)")))
integral = wave_integral(m)
print("   L(2)                =", mp.nstr(L2, 30))
print("   L''(0)              =", mp.nstr(Ldd, 30))
print("   N L(2) / (8 pi^4)   =", mp.nstr(N * L2 / (8 * mp.pi ** 4), 30))
print("   wave integral       =", mp.nstr(integral, 30))
print("   integral / L''(0)   =", mp.nstr(integral / Ldd, 25))
print("   whole-number relation among [integral, L''(0), log 2], coefficients up to 10^6:",
      mp.pslq([integral, Ldd, mp.log(2)], maxcoeff=10 ** 6, maxsteps=10 ** 5))
