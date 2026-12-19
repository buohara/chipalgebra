"""More digits of the values of the 8D band-edge L-function, for the search of wprod8.py.  Run time: 1 minute.
The number of correct digits is read from lfuncheckfeq at each working precision.   Usage: python3 lfun8_digits.py B
"""
import json
import sys

import lfun8
from lfun8 import pari, coefficients, check, load
from lfun8_solve import bad_factors

B = int(sys.argv[1])
pari.allocatemem(6 * 10 ** 9)
factors, bad = load(B)
factors.update(bad_factors())
factors[2] = [1, -16, 64]
an = coefficients(B, factors)
out = json.load(open(f"{lfun8.HERE}/lfun8.json"))
for digits in (28, 38):
    pari(f"default(realprecision, {digits})")
    bits = check(an, 10080, -1)
    vals = {k: str(pari(c)) for k, c in (("L3", "lfun(L,3)"), ("L5", "lfun(L,5)"), ("L'4", "lfun(L,4,1)"), ("L4", "lfun(L,4)"))}
    print(digits, "digits: lfuncheckfeq =", bits, vals, flush=True)
    if bits is not None and bits < -60:
        out.update(vals)
        out.update({"bits": bits, "precision_digits": digits})
        json.dump(out, open(f"{lfun8.HERE}/lfun8.json", "w"), indent=1)
