"""Counting closed loops on the tetrahedron (four sites, each joined to the other three) and
reading the free energy of matter off the counts.

  W_n = sum over closed loops of length n that never reverse (every starting point and direction
        counted) of the trace of the product of the edge factors U around the loop
  log det(M - A_U) = log c(T) - sum_n W_n / (n T^n),   M = T + 2/T,   c(T) = T^(4d) (1 - T^-2)^(-2d)

Three cases: no field; one edge with factor -1; two edges carrying 2x2 matrices that do not commute."""
import numpy as np

V = 4
und = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
E = len(und)
I2 = np.eye(2)
A = np.array([[0, 1], [-1, 0]], dtype=complex)        # quarter turn mixing the two components
B = np.array([[1j, 0], [0, -1j]])                     # opposite phases on the two components
cases = {
    "no field": {e: np.eye(1) for e in und},
    "one edge -1": {e: (-np.eye(1) if e == (0, 1) else np.eye(1)) for e in und},
    "two matrices": {e: (A if e == (0, 1) else B if e == (0, 2) else I2) for e in und},
}
T = 3.0
M = T + 2 / T
for name, U in cases.items():
    d = U[und[0]].shape[0]
    dire = [(u, v, U[(u, v)]) for (u, v) in und] + [(v, u, np.linalg.inv(U[(u, v)])) for (u, v) in und]
    Amat = np.zeros((V * d, V * d), dtype=complex)
    for (u, v, g) in dire:
        Amat[u * d:(u + 1) * d, v * d:(v + 1) * d] += g
    Bm = np.zeros((2 * E * d, 2 * E * d), dtype=complex)
    for e, (u, v, g) in enumerate(dire):
        for f, (u2, v2, _) in enumerate(dire):
            if u2 == v and f != (e + E) % (2 * E):
                Bm[e * d:(e + 1) * d, f * d:(f + 1) * d] = g
    W = [np.trace(np.linalg.matrix_power(Bm, n)).real for n in range(1, 200)]
    direct = np.log(np.linalg.det(M * np.eye(V * d) - Amat)).real
    logc = V * d * np.log(T) - (E - V) * d * np.log(1 - T ** -2)
    partial = [logc - sum(W[n - 1] / (n * T ** n) for n in range(1, N + 1)) for N in (4, 6, 8, 199)]
    print(f"{name:<13} W_3..W_8 = {[int(round(w)) for w in W[2:8]]}")
    print(f"{'':<13} log det direct = {direct:.10f};  from loops up to length 4, 6, 8, all: "
          + ", ".join(f"{p:.10f}" for p in partial))
