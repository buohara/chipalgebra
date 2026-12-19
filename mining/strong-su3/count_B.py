"""Background B (clock and shift) on the 4D mesh: the fast counts, their checks, and the split by the centre.

1. The fast route (transforms over values, su3lib.py) against plain enumeration (count.torus_count) and against
   the operator itself (how many step factors make the 3 x 3 vertex array or the 48 x 48 array singular),
   at p = 7 and 13.
2. The centre Z_3 x Z_3 acts on the step factors of the plane 12. It splits the plane count into three kinds of
   piece. Each is the count of a curve with an explicit equation, checked against PARI:
       a0   X + 1/X + Y + 1/Y = t                   genus 1    the free plane (square net) at t
       a1   z^2 = (y^3 - 3 y - t)^2 - 4             genus 2
       a2   y^2 = x^3 - 48 x + 16 t^2 - 128         genus 1
   with t = s^3 - 6 s (vertex block) or t a root tau of the all-cells equation.
3. The plane check (named check, not a result for the strong force): the curve of the plane 12 at energy E,
   its pieces looked up in the LMFDB.

Run from the repository root:  python3 mining/strong-su3/count_B.py        (about 2 minutes)
                               python3 mining/strong-su3/count_B.py --lmfdb    (adds the lookups of part 3)
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import su3lib  # noqa: E402
from su3lib import Tables, cells_counts, vertex_counts  # noqa: E402
from route import count  # noqa: E402


def inv_table(p):
    return np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int64)


def vertex_poly(p, M):
    inv = inv_table(p)

    def f(X1, X2, X3, X4):
        s = (M - X3 - inv[X3] - X4 - inv[X4]) % p
        tau = (X1 ** 3 + inv[X1] ** 3 + X2 ** 3 + inv[X2] ** 3) % p
        return (s ** 3 - 6 * s - tau) % p
    return f


def cells_poly(p, M):
    inv = inv_table(p)

    def f(X1, X2, X3, X4):
        s = (M - X3 - inv[X3] - X4 - inv[X4]) % p
        tau = (X1 ** 3 + inv[X1] ** 3 + X2 ** 3 + inv[X2] ** 3) % p
        return ((2 * tau - 2 * s ** 3 + 21 * s) ** 2 - 27 * (16 - s * s)) % p
    return f


def operator_counts(p, Ms, which):
    """for each M: the number of (X1..X4) for which the array of the operator is singular modulo p (p = 1 mod 3)"""
    wp = next(pow(g, (p - 1) // 3, p) for g in range(2, p) if pow(g, (p - 1) // 3, p) != 1)
    S = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=np.int64)
    C = np.diag([1, wp, wp * wp % p]).astype(np.int64)
    one = np.eye(3, dtype=np.int64)
    U = [S, C, one, one]
    Ui = [S.T, np.diag([1, wp * wp % p, wp]).astype(np.int64), one, one]
    return su3lib.singular_counts(p, U, Ui, Ms, which)


def part1():
    print("1. Fast route against plain enumeration and against the operator")
    for p, Ms_cells in ((7, list(range(7))), (13, [1, 5])):
        T = Tables(p)
        Nv, Nc = vertex_counts(T), cells_counts(T)
        okv = sum(int(Nv[M]) == count.torus_count(vertex_poly(p, M), p, 4) for M in range(p))
        okc = sum(int(Nc[M]) == count.torus_count(cells_poly(p, M), p, 4) for M in range(p))
        opv = operator_counts(p, list(range(p)), "vertex")
        okov = sum(int(Nv[M]) == opv[M] for M in range(p))
        t0 = time.time()
        opc = operator_counts(p, Ms_cells, "cells")
        okoc = sum(int(Nc[M]) == opc[M] for M in Ms_cells)
        print(f"   p = {p}: vertex block: transform = enumeration at {okv} of {p} values of M, = singular 3 x 3 arrays at "
              f"{okov} of {p}")
        print(f"           all cells:    transform = enumeration at {okc} of {p} values of M, = singular 48 x 48 arrays at "
              f"{okoc} of {len(Ms_cells)}  ({time.time() - t0:.0f} s)")
        print(f"           counts N_p(M), M = 0..{p - 1}: vertex {[int(x) for x in Nv]}")
        print(f"                                       all cells {[int(x) for x in Nc]}")


def part2():
    import cypari
    pari = cypari.pari
    print("\n2. The three kinds of piece of the plane 12 under the centre, against curves with explicit equations")
    tot = {"a0": [0, 0], "a1": [0, 0], "a2": [0, 0]}
    for p in (7, 13, 19, 31, 37, 43, 61):
        T = Tables(p)
        for t in range(p):
            if t * (t * t - 16) % p == 0:
                continue
            e0 = int(pari.ellap(pari(f"ellinit([0,{t * t - 8},0,16,0]*Mod(1,{p}))")))
            e2 = int(pari.ellap(pari(f"ellinit([0,0,0,-48,{16 * t * t - 128}]*Mod(1,{p}))")))
            h = pari(f"hyperellcharpoly(Mod(1,{p})*((y^3-3*y-{t})^2-4))")      # x^4 - a x^3 + ..., whole coefficients
            e1 = -int(pari.polcoeff(h, 3))
            for key, mine, ref in (("a0", T.a0[t], e0), ("a1", T.a1[t], e1), ("a2", T.a2[t], e2)):
                tot[key][1] += 1
                tot[key][0] += int(mine) == ref
    for key, name in (("a0", "y^2 = x^3 + (t^2 - 8) x^2 + 16 x  (the curve X + 1/X + Y + 1/Y = t)"),
                      ("a1", "z^2 = (y^3 - 3 y - t)^2 - 4       (genus 2)"),
                      ("a2", "y^2 = x^3 - 48 x + 16 t^2 - 128")):
        print(f"   {key} = trace of {name}: {tot[key][0]} of {tot[key][1]} cases (p = 7..61, p = 1 mod 3, every t but 0, 4, -4)")
    # p = 2 mod 3: the twisted pieces are absent over p and present over p^2
    ok = n = 0
    for p in (5, 11, 17):
        T1, T2 = Tables(p, 1), Tables(p, 2)
        assert not T1.a1.any() and not T1.a2.any()
        for t in range(p):
            if t * (t * t - 16) % p == 0:
                continue
            e2 = int(pari.ellap(pari(f"ellinit([0,0,0,-48,{16 * t * t - 128}]*Mod(1,{p}))")))
            h = pari(f"hyperellcharpoly(Mod(1,{p})*((y^3-3*y-{t})^2-4))")
            c3, c2 = int(pari.polcoeff(h, 3)), int(pari.polcoeff(h, 2))
            n += 2
            ok += int(T2.a2[t]) == e2 * e2 - 2 * p                  # the trace over p^2 from the trace over p
            ok += int(T2.a1[t]) == c3 * c3 - 2 * c2
    print(f"   p = 2 mod 3 (5, 11, 17): a1 = a2 = 0 over p; over p^2 they are the traces of the same curves: {ok} of {n} cases")
    print("   The plane count is  N33(t) = q - 3 - 8e - a0 - 4 a1 - 4 a2  (e = 1 when q = 1 mod 3): 1 + 4 + 4 pieces,")
    print("   and the L-function of the plane curve is L(a0) [L(a1) L(a1 twisted by -3)]^2 [L(a2) L(a2 twisted by -3)]^2,")
    print("   of degree 2 + 2 (4 + 4) + 2 (2 + 2) = 26: the curve has genus 13.")


def part3(lookup):
    import cypari
    pari = cypari.pari
    from route import identify
    print("\n3. Plane check: the plane 12 alone at energy E (vertex block: t = E^3 - 6 E)")
    for E in (1, 3, 4):
        t = E ** 3 - 6 * E
        print(f"   E = {E}, t = {t}:")
        for name, a in (("a0 (once)", [0, t * t - 8, 0, 16, 0]), ("a2 (twice)", [0, 0, 0, -48, 16 * t * t - 128]),
                        ("a2 twisted by -3 (twice)", [0, 0, 0, -432, -27 * (16 * t * t - 128)])):
            pari(f"E0=ellinit({a}); E1=ellminimalmodel(E0);")
            ainv = [int(x) for x in pari("E1[1..5]")]
            N = int(pari("ellglobalred(E1)[1]"))
            rank = int(pari("ellanalyticrank(E1)[1]"))
            lab = identify.curve(ainv, N) if lookup else {"lookup": "not looked up"}      # read only: the cache is not saved
            print(f"      {name}: conductor {N}, LMFDB {lab.get('L-function') or lab.get('lookup')}, order of the zero at s = 1: {rank}")
        pari(f"g2=genus2red((y^3-3*y-({t}))^2-4);")
        N2 = int(pari("g2[1]"))
        lab = "not looked up"
        if lookup and N2 <= 10 ** 6:
            rows = identify.genus2(N2)
            lab = "not reached" if rows is None else f"not among the {len(rows)} curves of this conductor in the LMFDB"
            good = [q for q in su3lib.primes(7, 60) if N2 % q][:5]
            mine = [str(pari(f"hyperellcharpoly(Mod(1,{q})*((y^3-3*y-({t}))^2-4))")) for q in good]
            for r in rows or []:
                try:
                    pari(f"fh={r['equation']}; fh=[Polrev(fh[1]),Polrev(fh[2])];")
                    theirs = [str(pari(f"hyperellcharpoly(Mod(1,{q})*fh)")) for q in good]
                except Exception:
                    continue
                if theirs == mine:
                    lab = r["label"] + " (group " + str(r["group"]) + ")"
        good = [q for q in su3lib.primes(7, 100) if N2 % q]
        split = sum(len(pari(f"factor(hyperellcharpoly(Mod(1,{q})*((y^3-3*y-({t}))^2-4)))[,1]")) > 1 for q in good)
        print(f"      a1 (twice, and its twist by -3 twice): genus 2, conductor {N2} (odd part), LMFDB {lab}; its equation at p splits into two "
              f"quadratics at {split} of {len(good)} primes below 100")


if __name__ == "__main__":
    part1()
    part2()
    part3("--lmfdb" in sys.argv)
