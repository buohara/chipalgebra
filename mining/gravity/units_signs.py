"""The sign of the mirror symmetry along the family of unit waves, c = L(2k) - 3, and the mirror family c -> -6 - c.

The unit wave exists at every k, and it never returns for k >= 1 (checked here). With sign + the zero it asks for
has even order, so a double zero is predicted wherever the sign is +.

Run time: 10 s.   python3 units_signs.py
"""
import json, os, sys
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import waves                         # noqa: E402
from waves import pari, mulK, inv    # noqa: E402

pari("sgn(d, t) = { my(K = nfinit(w^2 - d), E = ellinit([0, t^2 - 8, 0, 16, 0], K)); [idealnorm(K, ellglobalred(E)[1]), ellrootno(E)]; }")
PHI = (Fraction(1, 2), Fraction(1, 2))
rows = []
Y = (Fraction(1), Fraction(0))
X = tuple(-v for v in inv(PHI, 5))
for k in range(0, 11):
    L = Y[0] + inv(Y, 5)[0]
    assert Y[1] + inv(Y, 5)[1] == 0 and L.denominator == 1 and (L * L - 4) % 5 == 0       # Pell: L^2 - 5 F^2 = 4
    t = (L, Fraction(-1))
    el = f"Mod(({t[0]}) + ({t[1]})*w, w^2 - 5)"
    N, sign = (int(v) for v in pari(f"sgn(5, {el})"))
    rows.append(dict(k=k, c=int(L) - 3, lucas=int(L), order_of_the_wave=waves.order(X, t, 5), conductor_norm=N, sign=sign))
    print(rows[-1])
    Y = mulK(mulK(Y, PHI, 5), PHI, 5)
plus = sum(r["sign"] == 1 for r in rows if r["k"] >= 3)
print(f"sign + at {plus} of {sum(r['k'] >= 3 for r in rows)} members with k >= 3")
json.dump(dict(rows=rows, sign_plus_for_k_at_least_3=f"{plus} of {sum(r['k'] >= 3 for r in rows)}"),
          open(os.path.join(HERE, "units_signs.json"), "w"), indent=1)
