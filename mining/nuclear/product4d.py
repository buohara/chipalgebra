"""The 4D product net u1 u2 u3 u4 = t (the 4D analogue of the body-centred net) at its band edge t = 16.
Run time: a few seconds.

G(16) = (1/(2 pi)^4) int 1 / (16 - 16 cos k1 cos k2 cos k3 cos k4) = (1/16) sum_n C(2n, n)^4 / 256^n.
The sum equals 16 L(8.4.a.a, 2) / pi^2; this identity is of a kind known in the literature on hypergeometric
values, and it is checked here numerically. The band-edge piece of this net was not counted here.
"""
import mpmath as mp
import cypari

mp.mp.dps = 40
pari = cypari.pari
pari.allocatemem(10 ** 9)
pari("default(realprecision, 50)")
h = mp.hyper([0.5] * 4, [1] * 3, 1)
pari("mf = mfinit([8, 4], 1); f = mfeigenbasis(mf)[1]; L = lfunmf(mf, f)")
L2 = mp.mpf(str(pari("lfun(L, 2)")))
print("sum C(2n,n)^4 / 256^n =", mp.nstr(h, 35))
print("16 L(8.4.a.a, 2) / pi^2 =", mp.nstr(16 * L2 / mp.pi ** 2, 35), "  difference", mp.nstr(h - 16 * L2 / mp.pi ** 2, 5))
print("G(16) = L(8.4.a.a, 2) / pi^2 =", mp.nstr(h / 16, 30), "  threshold V =", mp.nstr(16 / h, 12))
