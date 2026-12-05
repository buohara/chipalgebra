"""An identity that holds for ANY gauge field on the edges, with any gauge group:
matter on the vertices, a group element U_e on each directed edge (inverse on the reversed edge).
  A_U : the mesh sum with each hop multiplied by its edge's group element   (matter operator)
  B_U : the same, but acting on directed edges and forbidding immediate reversal
Then, with M = T + (neighbours - 1)/T,
      det(M - A_U)  =  T^(Vd) (1 - T^-2)^(-(E-V)d)  det(1 - B_U / T),
and  det(1 - B_U/T)^-1 = exp( sum_n tr(B_U^n) / (n T^n) ) is a product over the mesh's prime closed loops
(loops with no reversals that are not repeats of a shorter loop), each loop entering only through the
gauge field's value around it (its holonomy), in the representation d the matter carries."""
import numpy as np
rng = np.random.default_rng(1)
N = 4; V = N * N
vid = lambda i, j: (i % N) * N + (j % N)
und = [(vid(i, j), vid(i, j + 1)) for i in range(N) for j in range(N)] + [(vid(i, j), vid(i + 1, j)) for i in range(N) for j in range(N)]
E = len(und)

def rand_group(kind):
    if kind == "sign": return np.array([[rng.choice([-1.0, 1.0])]])
    if kind == "phase": return np.array([[np.exp(2j * np.pi * rng.uniform())]])
    if kind == "SU(2)":
        q = rng.normal(size=4); q /= np.linalg.norm(q)
        return np.array([[q[0] + 1j * q[3], q[2] + 1j * q[1]], [-q[2] + 1j * q[1], q[0] - 1j * q[3]]])

for kind in ("sign", "phase", "SU(2)"):
    U = [rand_group(kind) for _ in und]; d = U[0].shape[0]
    dire = [(u, v, U[k]) for k, (u, v) in enumerate(und)] + [(v, u, U[k].conj().T) for k, (u, v) in enumerate(und)]
    rev = lambda e: (e + E) % (2 * E)
    A = np.zeros((V * d, V * d), dtype=complex)
    for (u, v, g) in dire: A[u * d:(u + 1) * d, v * d:(v + 1) * d] += g
    B = np.zeros((2 * E * d, 2 * E * d), dtype=complex)
    for e, (u, v, g) in enumerate(dire):
        for f, (u2, v2, g2) in enumerate(dire):
            if u2 == v and f != rev(e): B[e * d:(e + 1) * d, f * d:(f + 1) * d] = g
    worst = 0
    for _ in range(5):
        T = rng.uniform(1.5, 4) * np.exp(2j * np.pi * rng.uniform())
        M = T + 3 / T
        lhs = np.linalg.det(M * np.eye(V * d) - A)
        rhs = T ** (V * d) * (1 - T ** -2) ** (-(E - V) * d) * np.linalg.det(np.eye(2 * E * d) - B / T)
        worst = max(worst, abs(lhs - rhs) / abs(lhs))
    # the loop side: the first few traces are sums over closed no-reversal loops of the trace of the holonomy
    tr = [np.trace(np.linalg.matrix_power(B, n)).real for n in (1, 2, 3, 4)]
    print("%-6s (matter carries %d component%s): identity holds to %.1e;   loop sums of length 1..4: %s"
          % (kind, d, "" if d == 1 else "s", worst, np.round(tr, 6)))
print("\nLength-4 loops on this mesh: the 16 cells and the 8 straight loops around the small torus, each in both directions,")
print("each counted once per starting edge: 4 * 2 * (16 + 8) = 192 with no field and one component.")
