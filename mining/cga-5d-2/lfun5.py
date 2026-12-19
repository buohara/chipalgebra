"""The whole L-function of the free 5D field at a whole M: factors, coefficients, functional equation, centre.

    local35()            the factors at 3 and 5 that the counts give, for each M modulo 3 and 5 (no assumption)
    Lfun(M, B, tab)      the factors at every prime below B and the predicted conductor
    check(an, N, eps, vga)   bits to which Lambda(s) = eps Lambda(5 - s) holds (PARI lfuncheckfeq; 64 at most)

The functional equation is s <-> 5 - s (numbers of size p^2). Gamma factors tried:
    A = Gamma_C(s) Gamma_C(s-1) Gamma_R(s-2)      (Vga = [-2,-1,0,0,1])
    B = Gamma_C(s) Gamma_C(s-1) Gamma_R(s-1)      (Vga = [-1,-1,0,0,1])
"""
import json
import os
from fractions import Fraction

import cypari
import numpy as np

import lib5

pari = cypari.pari
pari.allocatemem(2 * 10 ** 9)
pari("default(realprecision, 19)")       # cypari starts at 15 digits; every test below is at 19 (64 bits at most)
VGA = {"A": "[-2,-1,0,0,1]", "B": "[-1,-1,0,0,1]"}
D4 = {10: 30, 6: 6, 2: 3}
TWO_ODD = json.load(open(os.path.join(lib5.HERE, "two.json")))["odd"] if os.path.exists(os.path.join(lib5.HERE, "two.json")) else None


def load(P, frac=False):
    """{'cols': {M: column}, p: row of B_5(M mod p)} from cache/ap_P.npz (whole M) or cache/ap_P_frac.npz"""
    z = np.load(os.path.join(lib5.CACHE, f"ap_{P}_frac.npz" if frac else f"ap_{P}.npz"))
    tab = {int(p): row for p, row in zip(z["ps"], z["table"])}
    tab["cols"] = {Fraction(str(m)): i for i, m in enumerate(z["Ms"])} if frac else {Fraction(i): i for i in range(64)}
    return tab


def local35():
    """{(p, M mod p): factor from the counts over p^k, k = 1 .. 8, with no assumption on its form}"""
    out = {}
    for p in (3, 5):
        for r in range(p):
            sums = [lib5.pieces(p, k)[5][r] for k in range(1, 9)]
            for d in range(1, 6):
                c = lib5.factor_from_sums(sums[:d])
                if c is None or len(c) - 1 != d:
                    continue
                e = lib5.newton(sums[:d]) + [0] * 8
                pred = []
                for k in range(1, 9):                       # Newton's rule for the sums the factor gives
                    x = k * e[k] - sum((-1) ** (i - 1) * e[k - i] * pred[i - 1] for i in range(1, k))
                    pred.append((-1) ** (k - 1) * x)
                if pred == sums:
                    out[(p, r)] = c
                    break
    return out


LOCAL = None


def ordp(x, p):
    """the power of p in the numerator of the fraction x (its denominator is prime to p)"""
    n, k = Fraction(x).numerator, 0
    while n and n % p == 0:
        n //= p
        k += 1
    return k


def unit_square_test(x, p):
    """(c / p) for the fraction x = c p^k, c prime to p"""
    x = Fraction(x)
    n = x.numerator
    while n % p == 0:
        n //= p
    return lib5.legendre(n * x.denominator, p)


class Lfun:
    def __init__(self, M, B, tab, even_rule=True):
        """The factors at the odd primes below B that do not divide the denominator of M, and the part of the
        conductor at those primes. even_rule: a special value met to an even power does not enter the conductor
        and gives back one number (c eps / p) p^2, c = the part of M - v prime to p (the prediction of cga-5d)."""
        global LOCAL
        if LOCAL is None:
            LOCAL = local35()
        M = Fraction(M)
        self.M, self.B = M, B
        col = tab["cols"][M]
        fac, N, notes = {}, 1, {}
        for p in [3, 5] + [q for q in sorted(k for k in tab if k != "cols") if 7 <= q <= B]:
            if M.denominator % p == 0:
                continue                                    # M is infinite modulo p: left open
            r = lib5.residue(M, p)
            vs = lib5.met(M, p)
            if p >= 7 and not vs:
                e1 = int(tab[p][col])
                if p * p <= B:
                    e2 = (e1 * e1 - lib5.pieces(p, 2)[5][r]) // 2
                    fac[p] = lib5.good_factor(e1, e2, lib5.sign_character(M, p), p)
                else:
                    fac[p] = [1, -e1]
                continue
            if p >= 7:
                v = vs[0]
                e1 = int(tab[p][col])
                if p * p <= B:
                    e2 = (e1 * e1 - lib5.pieces(p, 2)[5][r]) // 2
                    c = lib5.four_factor(e1, e2, lib5.legendre(D4[abs(v)], p), p)
                else:
                    c = [1, -e1]
            else:
                c = LOCAL[(p, r)]
            odd = [v for v in vs if ordp(M - v, p) % 2 == 1]
            even = [v for v in vs if ordp(M - v, p) % 2 == 0]
            if even_rule:
                for v in even:
                    sgn = unit_square_test(M - v, p) * lib5.legendre(lib5.EPS[v], p)
                    c = lib5.polmul(c, [1, -sgn * p * p])
                    notes[p] = {"value": v, "power": ordp(M - v, p), "fifth": sgn}
                N *= p ** len(odd)
            else:
                N *= p ** len(vs)
            fac[p] = c
        self.fac, self.N, self.notes = fac, N, notes

    def an(self, two=None, replace=None):
        fac = dict(self.fac)
        if two is not None:
            fac[2] = two
        for p, c in (replace or {}).items():
            fac[p] = c
        return lib5.coefficients(fac, self.B)


class Special:
    """The four-number piece at a massless point M = 10, 6 or 2: factors at the odd primes below B.
    p >= 7: four numbers with product (D / p) p^8, D = 30, 6, 3. p = 3, 5: the factor from the counts; the prime
    enters the conductor once for each other special value that M meets there (each to the first power)."""

    def __init__(self, M, B, tab):
        global LOCAL
        if LOCAL is None:
            LOCAL = local35()
        self.M, self.B = Fraction(M), B
        col = tab["cols"][Fraction(M)]
        fac, N = {}, 1
        for p in [3, 5] + [q for q in sorted(k for k in tab if k != "cols") if 7 <= q <= B]:
            if p < 7:
                fac[p] = LOCAL[(p, M % p)]
                others = [v for v in lib5.SPECIAL if v != M and (M - v) % p == 0]
                assert all(ordp(M - v, p) == 1 for v in others)
                N *= p ** len(others)
                continue
            e1 = int(tab[p][col])
            if p * p <= B:
                e2 = (e1 * e1 - lib5.pieces(p, 2)[5][M % p]) // 2
                fac[p] = lib5.four_factor(e1, e2, lib5.legendre(D4[abs(M)], p), p)
            else:
                fac[p] = [1, -e1]
        self.fac, self.N, self.notes = fac, N, {}

    def an(self, two=None, replace=None):
        fac = dict(self.fac)
        if two is not None:
            fac[2] = two
        return lib5.coefficients(fac, self.B)


def cost(N, vga="A"):
    pari(f"Ltest=lfuncreate([n->vector(n,i,1),0,{VGA.get(vga, vga)},5,{N},1])")
    return int(1.08 * int(pari("lfunthetacost(Ltest)"))) + 10


def check(an, N, eps, vga="A", keep="L"):
    need = cost(N, vga)
    if need > len(an) - 1:
        return None
    pari(f"an={[int(x) for x in an[1:need + 1]]}")
    pari(f"{keep}=lfuncreate([an,0,{VGA.get(vga, vga)},5,{N},{eps}])")
    try:
        return -int(pari(f"lfuncheckfeq({keep})"))
    except Exception as err:
        return None
