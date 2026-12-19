"""Spin and isospin of the pair from the multivector field (geometric algebra).  Run time: under 1 second.

A nucleon at a vertex is a general multivector Psi of the algebra of 3D space: 8 real numbers, or 4 complex ones
with the pseudoscalar as the imaginary unit. Rotors act on both sides, Psi -> R Psi S~. The left rotor R turns the
spin; the right rotor S commutes with every operator that multiplies from the left and is the isospin. The four
complex parts are proton and neutron with spin up and down.

Claim checked here on random multivectors (as 2 x 2 complex matrices, where the Clifford conjugate is the
adjugate): for two nucleons at the same vertex, with A = Psi1 conj(Psi2) and B = conj(Psi1) Psi2,
  * the vector-and-bivector part of A does not change under isospin and turns as a vector under spin:
    spin 1, isospin 0, three complex parts: the deuteron channel;
  * the vector-and-bivector part of B does not change under spin and turns as a vector under isospin:
    spin 0, isospin 1: the channel of two neutrons;
  * both change sign when the two nucleons are exchanged, and together they span the six states that two fermions
    can have at one vertex.
"""
import numpy as np

rng = np.random.default_rng(7)
s0 = np.eye(2, dtype=complex)
sig = [np.array([[0, 1], [1, 0]], dtype=complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], dtype=complex)]


def conj(m):                                                     # Clifford conjugate = adjugate
    return np.array([[m[1, 1], -m[0, 1]], [-m[1, 0], m[0, 0]]])


def rotor():
    a = rng.normal(size=3)
    th = np.linalg.norm(a)
    n = a / th
    return np.cos(th / 2) * s0 - 1j * np.sin(th / 2) * sum(n[k] * sig[k] for k in range(3))


def vec(m):                                                      # the vector-and-bivector part: three complex numbers
    return np.array([np.trace(m @ s) / 2 for s in sig])


def rot3(R):                                                     # the 3 x 3 rotation of the rotor R
    return np.array([[np.trace(sig[i] @ R @ sig[j] @ conj(R)).real / 2 for j in range(3)] for i in range(3)])


if __name__ == "__main__":
    ok = {"A isospin-invariant": 0, "A spin vector": 0, "B spin-invariant": 0, "B isospin vector": 0, "odd under exchange": 0}
    trials = 200
    for _ in range(trials):
        P1, P2 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)), rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        R, S = rotor(), rotor()
        Q1, Q2 = R @ P1 @ conj(S), R @ P2 @ conj(S)
        A, B = vec(P1 @ conj(P2)), vec(conj(P1) @ P2)
        A2, B2 = vec(Q1 @ conj(Q2)), vec(conj(Q1) @ Q2)
        ok["A spin vector"] += np.allclose(A2, rot3(R) @ A)
        ok["B isospin vector"] += np.allclose(B2, rot3(S) @ B)
        A3, B3 = vec((P1 @ conj(S)) @ conj(P2 @ conj(S))), vec(conj(R @ P1) @ (R @ P2))
        ok["A isospin-invariant"] += np.allclose(A3, A)
        ok["B spin-invariant"] += np.allclose(B3, B)
        ok["odd under exchange"] += np.allclose(vec(P2 @ conj(P1)), -A) and np.allclose(vec(conj(P2) @ P1), -B)
    for k, v in ok.items():
        print(f"{k}: {v} of {trials}")
    # A and B as six linear forms on the 16 products Psi1_i Psi2_j: rank, and antisymmetry
    basis = [np.zeros((2, 2), dtype=complex) for _ in range(4)]
    for i in range(4):
        basis[i][i // 2, i % 2] = 1
    rows = np.array([[np.concatenate([vec(basis[i] @ conj(basis[j])), vec(conj(basis[i]) @ basis[j])]) for j in range(4)]
                     for i in range(4)])                         # rows[i, j, :] six forms
    forms = rows.reshape(16, 6).T
    print("rank of the six forms:", np.linalg.matrix_rank(forms), " all antisymmetric in (i, j):",
          bool(np.allclose(rows, -rows.transpose(1, 0, 2))), " (antisymmetric pairs of 4 states: 6)")
