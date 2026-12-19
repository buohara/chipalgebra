"""The thresholds of the other two cubic nets against forms of weight 3 with complex multiplication.
Run time: a few seconds.

Watson's integrals (textbook closed forms, used as data): body-centred, (1/pi^3) int 1/(1 - cos x cos y cos z)
= Gamma(1/4)^4 / (4 pi^3); face-centred, (1/pi^3) int 1/(3 - cos x cos y - cos y cos z - cos z cos x)
= 3 Gamma(1/3)^6 / (2^(14/3) pi^4). With hopping 1 the Green functions at the band edges are W / 8 (net bcu,
equation u1 u2 u3 = t at t = 8) and W_fcc / 4 (net fcu, u1 u2 + u2 u3 + u3 u1 = t at t = 12).
The band-edge pieces of these two nets were not counted here: a match below is a match of values only.
"""
import mpmath as mp
import cypari

mp.mp.dps = 45
pari = cypari.pari
pari.allocatemem(10 ** 9)
pari("default(realprecision, 50)")
third, quarter = mp.mpf(1) / 3, mp.mpf(1) / 4
Wb = mp.gamma(quarter) ** 4 / (4 * mp.pi ** 3)
Wf = 3 * mp.gamma(third) ** 6 / (2 ** (mp.mpf(14) / 3) * mp.pi ** 4)
vals = {"bcu, G(8) = W/8": Wb / 8, "fcu, G(12) = W/4": Wf / 4}
for k, v in vals.items():
    print(k, "=", mp.nstr(v, 30), " threshold V =", mp.nstr(1 / v, 12))
for N, D in ((12, -3), (16, -4), (27, -3), (48, -3), (36, -4), (36, -3), (32, -4), (64, -4), (108, -3), (144, -3), (144, -4)):
    try:
        pari(f"mf = mfinit([{N}, 3, {D}], 1); B = mfeigenbasis(mf)")
    except Exception:
        continue
    for i in range(1, int(pari("#B")) + 1):
        if int(pari(f"poldegree(mfparams(B[{i}])[4])")) != 1:
            continue
        pari(f"L = lfunmf(mf, B[{i}]); L1 = lfun(L, 1); L2 = lfun(L, 2)")
        for k, v in vals.items():
            pari(f"x = {mp.nstr(v, 40)}")
            for sq in ("1", "sqrt(2)", "sqrt(3)"):
                w = pari(f"lindep([x, L2 / Pi^2 * {sq}], 34)")
                if len(w) == 2 and max(abs(int(c)) for c in w) < 1000:
                    print(f"   {k}: {int(w[0])} x + {int(w[1])} {sq} L(2)/pi^2 = 0 for level {N}, character {D}, form {i}, a_n = {pari(f'mfcoefs(B[{i}], 13)')}")
