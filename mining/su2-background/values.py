"""A value test that failed: the background's period against the values of its L-function (Read, stage 6).

The piece of the count that belongs to the background alone (block A, T[3][0]) is the weight-4 form 96.4.a.b.
A direct sum on the mesh for the same background is the mean of 1/omega over the waves of three directions,
omega^2 = sum_a (2 - 2 cos phi_a), which is the integral
    <1/omega> = (1/sqrt pi) * integral over t > 0 of t^(-1/2) (e^(-2t) I_0(2t))^3 dt.
The script computes <1/omega> and L(f, 1), L(f, 2), L'(f, 2), L(f, 3) and the norm of f to 40 digits and searches
for a relation  <1/omega> pi^m = (fraction) sqrt(d) value,  m = -6 .. 6, d = 1, 2, 3, 6, fractions with
numerator and denominator up to 5000, and for three-term relations with a power of pi.
Result: L(f, 2) = 0 (the sign of f is -1), and no relation is found. The test does not bear on the model's own
values: <1/omega> belongs to the free field in three directions, chosen because it was at hand.

Run:  python3 mining/su2-background/values.py        (about 5 seconds)
"""
import cypari
import mpmath as mp

pari = cypari.pari
pari.allocatemem(2 * 10 ** 9)
mp.mp.dps = 40
pari.default("realprecision", 60)
pari("mf96 = mfinit([96,4],0); B96 = mfeigenbasis(mf96);")
idx = None
for i in range(1, int(pari("#B96")) + 1):
    co = pari(f"mfcoefs(B96[{i}],12)")
    if int(co[5]) == 2 and int(co[7]) == -12 and int(co[11]) == -60:
        idx = i
pari(f"L96 = lfunmf(mf96, B96[{idx}]);")
num = lambda x: mp.mpf(str(x).replace(" ", ""))
print("96.4.a.b: functional equation holds to (bits, negative):", pari("lfuncheckfeq(L96)"))
L = {k: num(pari(f"lfun(L96,{k})")) for k in (1, 2, 3)}
Ld = num(pari("lfun(L96,2,1)"))
pet = num(pari(f"mfpetersson(mfsymbol(mf96,B96[{idx}]))"))
print("L(f,1) =", mp.nstr(L[1], 25), " L(f,2) =", mp.nstr(L[2], 5), " L'(f,2) =", mp.nstr(Ld, 25), " L(f,3) =", mp.nstr(L[3], 25))
print("norm of f =", mp.nstr(pet, 25))
f = lambda t: t ** mp.mpf(-0.5) * (mp.exp(-2 * t) * mp.besseli(0, 2 * t)) ** 3
I = mp.quad(f, [0, 0.1, 1, 10, 100, 1000, 10 ** 4, 10 ** 6, mp.inf]) / mp.sqrt(mp.pi)
print("<1/omega> =", mp.nstr(I, 38))
cands = {"L(1)": L[1], "L(3)": L[3], "L'(2)": Ld, "norm": pet, "norm/L(1)": pet / L[1], "norm/L'(2)": pet / Ld}
hits = tried = 0
for name, v in cands.items():
    for m in range(-6, 7):
        for d in (1, 2, 3, 6):
            tried += 1
            q = mp.pslq([I * mp.pi ** m / v / mp.sqrt(d), 1], maxcoeff=5000, maxsteps=10000)
            if q:
                hits += 1
                print("   relation:", name, m, d, q)
        for b in range(-4, 5):
            tried += 1
            q = mp.pslq([I, v * mp.pi ** m, mp.pi ** b], maxcoeff=2000, maxsteps=20000)
            if q and q[0] != 0 and q[1] != 0:
                hits += 1
                print("   three-term relation:", name, m, b, q)
print(f"relations found: {hits} of {tried} tried")
