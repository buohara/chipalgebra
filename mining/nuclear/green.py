"""Binding thresholds of a pair with a contact attraction on the n-dimensional mesh, and the 4D threshold
against the values of the form 6.4.a.a.  Run time: about 1 minute.

Source of the equation. Two particles at mesh points x and y, each hopping to its 2n neighbours with amplitude 1,
with the energy lowered by U when x = y:
    sum over neighbours of psi(x', y) + psi(x, y') + U [x = y] psi(x, y) = E psi(x, y).
With psi(x, y) = P^y phi(x - y) and P = 1 (the pair as a whole does not step) the relative part obeys
    2 sum_i (phi(r + e_i) + phi(r - e_i)) + U [r = 0] phi(r) = E phi(r).
Dividing by 2: hopping 1, V = U / 2, M = E / 2. A solution that decays exists where 1 / V = G_n(M),
    G_n(M) = (1 / (2 pi)^n) integral d^n k / (M - sum 2 cos k_i) = integral_0^oo exp(-M s) I0(2 s)^n ds,   M > 2n.
Sign: G > 0 above the band and falls as M rises, so a stronger attraction binds further above the band edge 2n.
Limit n = 1: G_1(M) = 1 / sqrt(M^2 - 4), so M = sqrt(4 + V^2), the textbook 1D result; it is checked below.
"""
import json
import mpmath as mp

mp.mp.dps = 50


def tail(n, S, terms=160):
    """integral from S to oo of (exp(-2 s) I0(2 s))^n ds from the asymptotic series of I0 (x = 2 s)."""
    a = [mp.mpf(1)]
    for k in range(1, terms):
        a.append(a[-1] * (2 * k - 1) ** 2 / (8 * k))            # I0(x) exp(-x) sqrt(2 pi x) = sum a_k / x^k
    b = [mp.mpf(1)] + [mp.mpf(0)] * (terms - 1)
    for _ in range(n):                                          # b = a^n as a series in 1/x
        b = [sum(b[i] * a[k - i] for i in range(k + 1)) for k in range(terms)]
    x = 2 * S
    total, best = mp.mpf(0), None
    for k in range(terms):                                      # integral of x^(-n/2 - k) ds, s = x / 2
        e = mp.mpf(n) / 2 + k
        if e <= 1:
            raise ValueError("the integral diverges: any attraction binds")
        term = b[k] * x ** (1 - e) / (2 * (e - 1))
        if best is not None and abs(term) > best:
            break
        best = abs(term)
        total += term
    return total / (2 * mp.pi) ** (mp.mpf(n) / 2), best / (2 * mp.pi) ** (mp.mpf(n) / 2)


def G_edge(n, S=60):
    f = lambda s: (mp.besseli(0, 2 * s) * mp.exp(-2 * s)) ** n
    head = mp.quad(f, [0, 0.5, 1, 2, 4, 8, 16, 32, S])
    t, err = tail(n, S)
    return head + t, err


def G(n, M):
    f = lambda s: mp.exp(-(M - 2 * n) * s) * (mp.besseli(0, 2 * s) * mp.exp(-2 * s)) ** n
    return mp.quad(f, [0, 0.5, 1, 2, 4, 8, 16, 32, 64, 128, 400])


if __name__ == "__main__":
    out = {}
    # limit n = 1
    for V in (1, 2, 3):
        M = mp.sqrt(4 + V * V)
        print("1D  V =", V, " M =", mp.nstr(M, 12), " V G_1(M) =", mp.nstr(V * G(1, M), 15))
    for n in (3, 4, 5, 6, 8):
        g, err = G_edge(n)
        out[n] = mp.nstr(g, 40)
        print(f"{n}D  G at the band edge = {mp.nstr(g, 40)}   threshold V = {mp.nstr(1 / g, 20)}   tail error {mp.nstr(err, 3)}")
    # 3D against Watson's closed form
    W = mp.sqrt(6) / (32 * mp.pi ** 3) * mp.gamma(mp.mpf(1) / 24) * mp.gamma(mp.mpf(5) / 24) \
        * mp.gamma(mp.mpf(7) / 24) * mp.gamma(mp.mpf(11) / 24)
    print("3D  Watson / 6 =", mp.nstr(W / 6, 40))
    json.dump(out, open(__file__.replace("green.py", "green.json"), "w"), indent=1)
