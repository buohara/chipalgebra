"""Task 1, wider: does the four-number piece split at any fraction M = a/b? Writes split_scan.json.

Run time: about 15 seconds.

For each prime 5 <= p < 150 the counts over p and p^2 elements give the equation of the four numbers for every
residue m modulo p. The equation x^4 - e1 x^3 + e2 x^2 - p^3 e1 x + p^6 splits into two pairs with whole
coefficients exactly when e1^2 - 4 (e2 - 2 p^3) is a square (substitute y = x + p^3 / x). A fraction M = a/b is
read modulo p as a / b. An M whose piece splits (two L-functions of two numbers each) has a square at every good
prime; a chance square occurs at a few primes in a hundred.
Scanned: all fractions a/b in lowest terms with 1 <= b <= 60 and 0 < a/b <= 40.
"""
import json
import os
import sys
from math import gcd, isqrt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ewcount as ew  # noqa: E402

PMAX, BMAX, MMAX = 150, 60, 40

if __name__ == "__main__":
    square = {}
    for p in ew.primes(5, PMAX):
        F1, G1 = ew.tables(p, 1)
        F2, G2 = ew.tables(p, 2)
        row = {}
        for m in range(p):
            if m in (0, 4 % p, 8 % p, -4 % p, -8 % p):
                continue
            t1, t2 = ew.t_from_tables(F1, G1, m)[0], ew.t_from_tables(F2, G2, m)[0]
            e2 = (t1 * t1 - t2) // 2
            d = t1 * t1 - 4 * (e2 - 2 * p ** 3)
            row[m] = d >= 0 and isqrt(d) ** 2 == d
        square[p] = row
    rate = sum(sum(r.values()) for r in square.values()) / sum(len(r) for r in square.values())
    print(f"primes 5 <= p < {PMAX}: {len(square)}; share of (p, residue) pairs with a square: {rate:.3f}")
    best, tried = [], 0
    for b in range(1, BMAX + 1):
        for a in range(1, MMAX * b + 1):
            if gcd(a, b) != 1:
                continue
            if b == 1 and a in (4, 8):
                continue                                  # the special values: every prime is bad
            tried += 1
            good = hits = 0
            for p, row in square.items():
                if b % p == 0:
                    continue
                m = a * pow(b, -1, p) % p
                if m in row:
                    good += 1
                    hits += row[m]
            best.append((hits / good, hits, good, a, b))
    best.sort(reverse=True)
    full = [(a, b) for r, h, g, a, b in best if h == g]
    print(f"fractions tried: {tried}; fractions with a square at every good prime: {len(full)} {full[:10]}")
    print("largest shares of primes with a square:", [f"{a}/{b}: {h} of {g}" for r, h, g, a, b in best[:6]])
    json.dump({"pmax": PMAX, "bmax": BMAX, "mmax": MMAX, "tried": tried, "split": full, "chance_rate": rate,
               "top": [{"M": f"{a}/{b}", "squares": h, "good_primes": g} for r, h, g, a, b in best[:10]]},
              open(os.path.join(HERE, "split_scan.json"), "w"), indent=1)
