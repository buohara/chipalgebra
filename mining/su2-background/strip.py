"""The strip along M: special values, band edges, the curves along the strip, fraction waves (GC, Galois).

  1. Special values of M for (M - s - u4)^2 + r = c (weighted form), from the singular points of the equation:
     with rho = M - s - u4, a singular point has X4 = +-1, k of the space step factors at +-1 and the other
     3 - k at u = rho, rho^2 = (c - 4k)/(4 - k);  M = (4 - k) rho + (the k signs) 2 + (+-2).
     The point has unit step factors (it lies on the real torus, where the waves are) only if |rho| <= 2 or k = 3.
     Those special values are the transitions of the spectrum; the others enter the bad primes only.
     (equation.py part E checks the list against a search for singular points modulo primes.)
  2. Band edges by direct diagonalisation of D^2 in three directions on a grid of 48^3 waves with unit step
     factors (the real field: 8 cells x doublet), each value assigned to block A or B by its equation.
     Read from the list: block A, mu = -(5 - 2 sqrt 6); block B, mu = -(5 - 3 sqrt 2).
     The largest special value of block B (k = 0) would give -(7 - 2 sqrt 10); its point has u = sqrt 5 > 2.
  3. The two curves along the strip, M = 0 .. 12: E_M (in T[0][1]) and E0_M (in T[3][1]): conductor, order of
     vanishing at the centre (PARI), bad primes against the primes of the special values of the piece
     ((M -+ 2)^2 = 4c for E_M, = 2(c - 8) for E0_M) and of its fixed branch points (5 for E_M in block B).
  4. Fraction waves: step factors that are fractions with numerator and denominator up to 6, for M = 0 .. 12.

Run:  python3 mining/su2-background/strip.py        (about 5 seconds)
"""
import itertools
import os
import sys
from fractions import Fraction
from math import isqrt, sqrt

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "experiments", "mesh_lfunction"))
import cypari  # noqa: E402
import ga  # noqa: E402

pari = cypari.pari


def special(c):
    """[(M, k, on_torus, text)] for M >= 0"""
    out = {}
    for k in range(4):
        rho2 = Fraction(c - 4 * k, 4 - k)
        on = k == 3 or rho2 <= 4
        for signs in itertools.product((2, -2), repeat=k + 1):
            for sg in (1, -1):
                M = sg * (4 - k) * sqrt(rho2) + sum(signs)
                if M > -1e-9:
                    text = f"{'+' if sg > 0 else '-'}{4 - k} sqrt({rho2}) {sum(signs):+d}" if rho2 else f"{sum(signs):d}"
                    out[round(M, 9)] = (abs(M), k, on, text)
    return [out[key] for key in sorted(out)]


def is_square(fr):
    if fr < 0:
        return None
    a, b = fr.numerator, fr.denominator
    ra, rb = isqrt(a), isqrt(b)
    return Fraction(ra, rb) if ra * ra == a and rb * rb == b else None


if __name__ == "__main__":
    print("1. special values of M >= 0 (weighted form); * = the singular point has unit step factors")
    for c in (12, 20):
        rows = special(c)
        print(f"   block c = {c}: " + ",  ".join(f"{M:.4f}{'*' if on else ''} [{text}]" for M, k, on, text in rows))
        top = max(M for M, k, on, text in rows if on)
        shift = {12: 5, 20: 7}[c]
        print(f"      largest with unit step factors: M = {top:.6f}, mu = (M - 2)/sqrt 2 - {shift} = {(top - 2) / sqrt(2) - shift:.6f}")
    print("      block A also has 16 standing double points for every M: X_a = +-1, rho = 0 (the two values of the"
          " doublet touch)")

    print("2. band edges by direct diagonalisation (48^3 waves with unit step factors, t = pi/4)")
    qi = np.array([[1j, 0], [0, -1j]])
    qj = np.array([[0, 1], [-1, 0]], dtype=complex)
    qk = qi @ qj
    W3 = [np.array(ga.wedge(3, i)).astype(float) for i in range(3)]
    C3 = [np.array(ga.contract(3, i)).astype(float) for i in range(3)]
    n = 48
    th = 2 * np.pi * np.arange(n) / n
    top = {"A": -9.0, "B": -9.0}
    worst = 0.0
    I2 = np.eye(2)
    for t1 in th:
        TH = np.stack([np.full(n * n, t1), np.repeat(th, n), np.tile(th, n)], axis=1)            # (n^2, 3)
        D = np.zeros((n * n, 16, 16), dtype=complex)
        for i, q in enumerate((qi, qj, qk)):
            R = (I2 + q) / np.sqrt(2)
            x = np.exp(1j * TH[:, i])
            T = x[:, None, None] * R[None]
            Ti = np.conj(x)[:, None, None] * R.conj().T[None]
            D += np.einsum("ab,ncd->nacbd", W3[i], T - I2[None]).reshape(n * n, 16, 16)
            D += np.einsum("ab,ncd->nacbd", C3[i], I2[None] - Ti).reshape(n * n, 16, 16)
        ev = np.linalg.eigvals(D @ D)
        worst = max(worst, np.abs(ev.imag).max())
        ev = np.sort(ev.real, axis=1)
        s = 2 * np.cos(TH).sum(axis=1)
        sin2 = (np.sin(TH) ** 2).sum(axis=1)
        A = np.stack([-5 + s / np.sqrt(2) + sg * np.sqrt(2 * sin2) for sg in (1, -1)], axis=1)
        B = np.stack([-7 + s / np.sqrt(2) + sg * np.sqrt(4 + 2 * sin2) for sg in (1, -1)], axis=1)
        pred = np.sort(np.concatenate([A] * 4 + [B] * 4, axis=1), axis=1)
        worst = max(worst, np.abs(pred - ev).max())
        top["A"] = max(top["A"], A.max())
        top["B"] = max(top["B"], B.max())
        top["all"] = max(top.get("all", -9.0), ev.max())
    print(f"   the 16 values of D^2 at each wave are the roots of A and of B, four times each: largest error {worst:.1e}")
    print(f"   largest value of D^2 over the grid: {top['all']:.6f};  block A {top['A']:.6f};  block B {top['B']:.6f}")
    print(f"   read from the list:  block A  -(5 - 2 sqrt 6) = {-(5 - 2 * sqrt(6)):.6f};  block B  -(5 - 3 sqrt 2) = {-(5 - 3 * sqrt(2)):.6f}")
    print(f"   the largest special value of block B would give -(7 - 2 sqrt 10) = {-(7 - 2 * sqrt(10)):.6f}: not a band edge")

    print("3. the curves along the strip")
    tally = {}
    for name, eq, norm in (("E_M ", lambda M, c: f"y^2-((x-({M}))^2-4)*(x^2-{4 * c})", lambda M, c: ((M - 2) ** 2 - 4 * c) * ((M + 2) ** 2 - 4 * c)),
                           ("E0_M", lambda M, c: f"y^2+(x^2-{2 * (c - 8)})*((x-({M}))^2-4)", lambda M, c: ((M - 2) ** 2 - 2 * (c - 8)) * ((M + 2) ** 2 - 2 * (c - 8)))):
        for c in (12, 20):
            ok = tried = 0
            line = []
            for M in range(13):
                nm = norm(M, c)
                if nm == 0:
                    line.append(f"{M}: singular")
                    continue
                E = pari(f"ellminimalmodel(ellinit(ellfromeqn({eq(M, c)})))")
                N = int(pari.ellglobalred(E)[0])
                rank = int(pari.ellanalyticrank(E)[0])
                bad = {int(q) for q in pari.factor(N)[0] if int(q) > 3}
                fixed = c if name.startswith("E_M") else 2 * (c - 8)          # the branch points that do not move with M
                pred = {int(q) for q in pari.factor(abs(nm * fixed))[0] if int(q) > 3}
                ok += int(bad == pred)
                tried += 1
                line.append(f"{M}: {N} r{rank}")
            print(f"   {name} block c = {c} (M: conductor, order of vanishing): " + "; ".join(line))
            print(f"        bad primes above 3 = primes above 3 of the piece's special values and fixed branch points: {ok} of {tried} curves")

    print("4. fraction waves (numerators and denominators up to 6)")
    vals = sorted({Fraction(a, b) for a in range(1, 7) for b in range(1, 7)} | {-Fraction(a, b) for a in range(1, 7) for b in range(1, 7)})
    us = sorted({x + 1 / x for x in vals})
    for c in (12, 20):
        found = {}
        for u1, u2, u3 in itertools.combinations_with_replacement(us, 3):
            rho = is_square(c - u1 * u1 - u2 * u2 - u3 * u3)
            if rho is None:
                continue
            for r in {rho, -rho}:
                for M in range(13):
                    u4 = M - u1 - u2 - u3 - r
                    if is_square(u4 * u4 - 4) is not None:
                        found.setdefault(M, set()).add((u1, u2, u3, u4))
        text = "; ".join(f"M = {M}: {len(found[M])} (u up to order): " + ", ".join(str(tuple(str(v) for v in w)) for w in sorted(found[M])[:3])
                         for M in sorted(found))
        print(f"   block c = {c}: {text if text else 'none'}")
