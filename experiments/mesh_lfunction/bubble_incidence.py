"""The same one-loop bubble as lattice_exact.py (periodic 8 x 8 mesh, mass^2 = 1), computed with no
Fourier transform and no roots of unity: build the mesh's incidence matrix d (entries 0, +1, -1),
form d^T d + m^2, and solve exactly over the rationals. Also solved mod a prime that is NOT 1 mod N."""
from fractions import Fraction
import itertools
N, m2 = 8, 1
nodes = list(itertools.product(range(N), repeat=2)); idx = {x: i for i, x in enumerate(nodes)}
edges = [(x, ((x[0] + 1) % N, x[1])) for x in nodes] + [(x, (x[0], (x[1] + 1) % N)) for x in nodes]
n = len(nodes)
A = [[0] * n for _ in range(n)]                       # A = d^T d + m^2, built edge by edge from the oriented differences
for a, b in edges:
    i, j = idx[a], idx[b]
    A[i][i] += 1; A[j][j] += 1; A[i][j] -= 1; A[j][i] -= 1
for i in range(n): A[i][i] += m2

def solve(A, rhs, one, inv, red=lambda v: v):
    M = [row[:] + [r] for row, r in zip(A, rhs)]
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        f = inv(M[c][c]); M[c] = [red(v * f) for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                g = M[r][c]; M[r] = [red(v - g * w) for v, w in zip(M[r], M[c])]
    return [M[r][n] for r in range(n)]

rhs = [1] + [0] * (n - 1)
G = solve([[Fraction(v) for v in row] for row in A], [Fraction(v) for v in rhs], Fraction(1), lambda v: 1 / v)
bubble = sum(g * g for g in G)
print("bubble from incidence matrix, exact:", bubble)
assert bubble == Fraction(3041616501001, 33509684450025)
p = 1000003                                            # p - 1 is not divisible by 8: no 8th roots of unity in F_p
Gp = solve([[v % p for v in row] for row in A], rhs, 1, lambda v: pow(v, -1, p), red=lambda v: v % p)
Gp = [g % p for g in Gp]
assert sum(g * g for g in Gp) % p == bubble.numerator * pow(bubble.denominator, -1, p) % p
print("same value mod p = 1000003, a prime with no 8th roots of unity: ok")
