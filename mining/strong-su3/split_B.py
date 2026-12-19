"""Background B, vertex block, M = 0: at which primes does the equation of the six numbers have a factor?

The plus pieces of a0 and a2 have six numbers of size p^(3/2) (euler_B.py part 2). Here the equation is found from
the sums over p, p^2, p^3 at every prime from 7 to 97 but 11, and factored over the fractions. Three sums are
exactly half of six, so nothing is left to check the equation at these primes: the equations at 7 to 37 are the
ones that euler_B.py accepts with a further sum, the ones at 41 to 97 are not checked.

A factor x^2 - p a x + p^3 is p times the pair of numbers of a curve of genus one with a_p = a.

Estimate of chance, stated as an estimate (a count of whole-number equations with roots of the right size).
   a0 plus, slopes (0, 1, 1, 2, 2, 3) (hodge_B.py): about 22.8 p^6 equations, 42.7 p^4 with such a factor: 1.9 / p^2.
   a2 plus, p times numbers of size p^(1/2):         about 22.8 p^3 equations, 42.7 p^2 with such a factor: 1.9 / p.
Summed over the 21 primes: 0.08 for a0 plus and 1.3 for a2 plus.

Run from the repository root:  python3 mining/strong-su3/split_B.py        (about 15 seconds)
"""
import os
import sys

import cypari

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import euler_B  # noqa: E402
from su3lib import primes  # noqa: E402
from route import count  # noqa: E402

pari = cypari.pari


def main():
    ps = [q for q in primes(7, 100) if q != 11]
    found = {"0+": [], "2+": []}
    for p in ps:
        s = euler_B.parity_sums(p, 3)
        for key in found:
            c = [r for r in count.euler_factor(s[key], degree=6, weight=3, p=p) if r["sizes"] and r["whole"]]
            if len(c) != 1:
                print(f"p = {p}, {key}: no single equation")
                continue
            parts = pari(f"factor({euler_B.polystr(c[0]['e'])})[,1]~")
            degs = [int(pari.poldegree(g)) for g in parts]
            if degs != [6]:
                quad = [g for g in parts if int(pari.poldegree(g)) == 2][0]
                a = -int(pari.polcoeff(quad, 1)) // p
                found[key].append((p, a, a * a - 4 * p, [str(g) for g in parts]))
    exp = {"0+": sum(1.9 / p ** 2 for p in ps), "2+": sum(1.9 / p for p in ps)}
    for key, name in (("0+", "a0 plus"), ("2+", "a2 plus")):
        print(f"{name}: a factor over the fractions at {len(found[key])} of {len(ps)} primes (7..97 without 11)")
        for p, a, disc, parts in found[key]:
            print(f"   p = {p}: a = {a}, a^2 - 4p = {disc};  " + "  times  ".join(parts))
    print(f"estimate of the number expected by chance: a0 plus {exp['0+']:.2f}, a2 plus {exp['2+']:.2f}")


if __name__ == "__main__":
    main()
