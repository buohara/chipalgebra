"""Propagator from a point back to itself on a 2D mesh (mass^2 = 1), two ways:
(a) the momentum sum on a large periodic mesh; (b) a series whose coefficients are whole numbers,
the counts of closed walks of 2n steps, W_2n = C(2n,n)^2:   G(0) = sum_n W_2n / (m^2 + 4)^(2n+1)."""
import math
from fractions import Fraction
m2, N = 1, 96
a = sum(1 / (m2 + 4 - 2 * math.cos(2 * math.pi * i / N) - 2 * math.cos(2 * math.pi * j / N)) for i in range(N) for j in range(N)) / N**2
M = Fraction(m2 + 4)
b = sum(Fraction(math.comb(2 * n, n) ** 2) / M ** (2 * n + 1) for n in range(120))
print("momentum sum on 96 x 96 mesh:", a)
print("closed-walk series (120 terms):", float(b))
assert abs(a - float(b)) < 1e-10
# brute-force the walk counts for small n to confirm W_2n = C(2n,n)^2
from itertools import product
for n in range(1, 5):
    cnt = sum(1 for w in product([(1,0),(-1,0),(0,1),(0,-1)], repeat=2*n) if sum(s[0] for s in w) == 0 and sum(s[1] for s in w) == 0)
    assert cnt == math.comb(2*n, n) ** 2
print("closed-walk counts 4, 36, 400, 4900 confirmed by enumeration")
