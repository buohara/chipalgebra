"""The field on all the cells in the turning field (steps along x turn by R1, steps along y by R2).

R1 = (1 + i)/sqrt 2, R2 = (1 + j)/sqrt 2, written as 2 x 2 arrays. On a wave the hops are
T1 = X R1 and T2 = Y R2, and nabla = (T1 - 1) e1^ + (1 - 1/T1) e1. + (T2 - 1) e2^ + (1 - 1/T2) e2.
on the cells (vertex, x edge, y edge, face), eight numbers in all.

A. The turn round a face, and two coboundary hops (vertex to face): R1 R2 - R2 R1.
B. The constraint (about half a minute). With u = X + 1/X, v = Y + 1/Y and M = sqrt 2 (4 + m^2):
       field on the vertices only:  (M - u - v)^2 + u^2 + v^2 = 8      (the first draft's constraint)
       field on all the cells:      (M - u - v)^2 + u^2 + v^2 = 10     det(m + nabla) = (this)^2 / 4
C. Counts modulo p of both, M = 5 and 6.
"""
import sympy as sp

X, Y, m = sp.symbols("X Y m")
r2 = sp.sqrt(2)
I2 = sp.eye(2)
qi = sp.Matrix([[sp.I, 0], [0, -sp.I]]); qj = sp.Matrix([[0, 1], [-1, 0]]); qk = qi * qj
R1 = (I2 + qi) / r2; R2 = (I2 + qj) / r2

print("A. turns")
loop = sp.simplify(R2.inv() * R1.inv() * R2 * R1)
print("   ordinary-number part of the turn round a face:", sp.simplify(loop.trace() / 2), "(cosine of a sixth of a turn)")
comm = sp.simplify(R1 * R2 - R2 * R1)
print("   R1 R2 - R2 R1 = k:", comm == qk, "  (a quarter turn in the third plane; its square is", sp.simplify(comm * comm)[0, 0], ")")

print("B. constraint")
E1 = sp.zeros(4); E1[1, 0] = 1; E1[3, 2] = 1
E2 = sp.zeros(4); E2[2, 0] = 1; E2[3, 1] = -1
kron = sp.kronecker_product
T1, T2 = X * R1, Y * R2
up = kron(E1, T1 - I2) + kron(E2, T2 - I2)
nabla = up + kron(E1.T, I2 - T1.inv()) + kron(E2.T, I2 - T2.inv())
two_hops = sp.simplify(up * up)
print("   two coboundary hops on a wave, vertex to face = X Y (R1 R2 - R2 R1):", sp.simplify(two_hops[6:8, 0:2] - X * Y * (R1 * R2 - R2 * R1)) == sp.zeros(2))
u, v = X + 1 / X, Y + 1 / Y
Ms = r2 * (4 + m ** 2)
form = lambda c: (Ms - u - v) ** 2 + u ** 2 + v ** 2 - c
K = (4 + m ** 2) * I2 - (T1 + T1.inv() + T2 + T2.inv())
print("   vertices only: det(M - neighbour sum) = ((M - u - v)^2 + u^2 + v^2 - 8) / 2:", sp.simplify(K.det() - form(8) / 2) == 0)
det = (m * sp.eye(8) + nabla).det(method="berkowitz")
print("   all cells: det(m + nabla) = ((M - u - v)^2 + u^2 + v^2 - 10)^2 / 4:", sp.simplify(det - form(10) ** 2 / 4) == 0)

print("C. counts modulo p of (M - u - v)^2 + u^2 + v^2 = c, X and Y nonzero")
def count(p, M, c):
    inv = [0] + [pow(a, -1, p) for a in range(1, p)]
    U = [(a + inv[a]) % p for a in range(1, p)]
    return sum(((M - a - b) ** 2 + a * a + b * b - c) % p == 0 for a in U for b in U)
primes = (7, 11, 13, 17, 19, 23, 29, 31)
print("   p                       " + " ".join(f"{p:3d}" for p in primes))
for M in (5, 6):
    for c, name in ((8, "vertices"), (10, "all cells")):
        print(f"   M = {M}, {name:9s} (c = {c:2d}) " + " ".join(f"{count(p, M, c):3d}" for p in primes))
