"""Tables for the L-functions of the free 5D field.

    cache/ap_<P>.npz        B_5(M mod p) over the field of p elements, every odd prime p < P, whole M = 0 .. 63
    cache/ap_<P>_frac.npz   the same for the fractions in FRAC (0 where p divides the denominator)
    cache/pieces_p_2        B_n(M) over p^2 elements for p < Q (through lib5.pieces)

Usage: python3 build_tables.py P Q [frac].   4 processes.
Run time: P = 60000, Q = 250: about 1 minute; P = 200000, Q = 450: 12 minutes on a shared machine.
"""
from fractions import Fraction
import sys
import time
from multiprocessing import Pool

import numpy as np

import lib5

MS = np.arange(64)
FRAC = [Fraction(a, b) for b in (2, 3, 4, 5, 7, 9) for a in range(1, 64) if np.gcd(a, b) == 1 and a < 12 * b]


def row(p):
    return lib5.B_prime(p)[5][MS % p]


def row_frac(p):
    B = lib5.B_prime(p)[5]
    return np.array([0 if M.denominator % p == 0 else B[lib5.residue(M, p)] for M in FRAC], dtype=np.int64)


def two(p):
    lib5.pieces(p, 2)
    return p


if __name__ == "__main__":
    P, Q = int(sys.argv[1]), int(sys.argv[2])
    frac = len(sys.argv) > 3
    t0 = time.time()
    ps = lib5.primes(3, P)
    with Pool(4) as pool:
        if frac:
            rows = pool.map(row_frac, ps, chunksize=64)
            np.savez(f"{lib5.CACHE}/ap_{P}_frac.npz", ps=np.array(ps), table=np.array(rows), Ms=np.array([str(M) for M in FRAC]))
        else:
            rows = pool.map(row, ps, chunksize=64)
            np.savez(f"{lib5.CACHE}/ap_{P}.npz", ps=np.array(ps), table=np.array(rows))
        print("a_p table", P, round(time.time() - t0, 1), "s", flush=True)
        pool.map(two, lib5.primes(3, Q), chunksize=1)
    print("p^2 pieces", Q, round(time.time() - t0, 1), "s")
