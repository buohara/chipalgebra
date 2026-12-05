"""Checks of the STA statements in lfunction.tex against the usual matrix form. Run: python3 scripts/check_sta.py"""
import numpy as np, itertools
rng = np.random.default_rng(0)
s = [np.array(m, dtype=complex) for m in ([[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]])]
Z2, I2 = np.zeros((2,2)), np.eye(2)
g = [np.block([[I2, Z2],[Z2, -I2]])] + [-np.block([[Z2, k],[-k, Z2]]) for k in s]   # STA gamma_mu (lower); gup below are the standard Dirac matrices gamma^mu
eta = [1, -1, -1, -1]
gup = [eta[m] * g[m] for m in range(4)]
I = g[0] @ g[1] @ g[2] @ g[3]
sig = [g[k] @ g[0] for k in (1, 2, 3)]
Is3 = I @ sig[2]
g5 = 1j * gup[0] @ gup[1] @ gup[2] @ gup[3]
one = np.eye(4)
even_basis = [one] + sig + [I @ x for x in sig] + [I]
rev = lambda M: g[0] @ M.conj().T @ g[0]
sca = lambda M: np.trace(M).real / 4
rand_even = lambda: sum(rng.normal() * b for b in even_basis)
u = np.array([1, 0, 0, 0], dtype=complex)
bar = lambda v: v.conj() @ g[0]
ok = lambda a, b: abs(a - b) < 1e-10

# dictionary
M = rand_even()
assert np.allclose(M @ Is3 @ u, 1j * M @ u)            # right mult by I sigma_3  <->  i
assert np.allclose(M @ sig[2] @ u, g5 @ M @ u)         # right mult by sigma_3    <->  gamma_5
assert np.allclose(M @ g[0] @ u, M @ u)
print("dictionary ok: psi I sigma3 <-> i psi,  psi sigma3 <-> gamma5 psi")

# the three terms of the QED Lagrangian
for _ in range(20):
    M = rand_even(); N = [rand_even() for _ in range(4)]; A = rng.normal(size=4)
    psi = M @ u
    kin = sca(sum(gup[m] @ N[m] for m in range(4)) @ I @ g[3] @ rev(M))
    kin_std = (bar(psi) @ sum(1j * gup[m] @ (N[m] @ u) for m in range(4))).real
    Avec = sum(A[m] * gup[m] for m in range(4))            # A = A_mu gamma^mu
    cur = sca(Avec @ M @ g[0] @ rev(M))
    cur_std = sum(A[m] * (bar(psi) @ gup[m] @ psi).real for m in range(4))
    mass, mass_std = sca(M @ rev(M)), (bar(psi) @ psi).real
    r = (kin / kin_std, cur / cur_std, mass / mass_std)
print("ratios STA/standard (kinetic, A.J, mass):", np.round(r, 12))

# pairing signature, and symmetry of the kinetic form's coefficient array
Gm = np.array([[sca(a @ rev(b)) for b in even_basis] for a in even_basis])
print("pairing signature (+,-):", (np.linalg.eigvalsh(Gm) > 0).sum(), (np.linalg.eigvalsh(Gm) < 0).sum())
# B^mu_{ij} = <gamma^mu e_i I gamma_3 rev(e_j)>; derivative is antisymmetric, so the form is symmetric iff B^mu antisymmetric
for m in range(4):
    Bm = np.array([[sca(gup[m] @ a @ I @ g[3] @ rev(b)) for b in even_basis] for a in even_basis])
    assert np.allclose(Bm, -Bm.T)
    Cm = np.array([[sca(gup[m] @ a @ g[0] @ rev(b)) for b in even_basis] for a in even_basis])
    assert np.allclose(Cm, Cm.T)
print("kinetic array with I gamma_3 is antisymmetric in (i,j): total form symmetric -> vanishes for real anticommuting components")
print("kinetic array with gamma_0 is symmetric in (i,j): total form antisymmetric -> total derivative for commuting components")

# right multiplications preserving current / kinetic term
names = ["1", "s1", "s2", "s3", "Is1", "Is2", "Is3", "I"]
cur_ok = [n for n, X in zip(names, even_basis) if np.allclose(X @ g[0] + g[0] @ rev(X), 0)]
kin_ok = [n for n, X in zip(names, even_basis) if np.allclose(X @ I @ g[3] + I @ g[3] @ rev(X), 0)]
print("generators preserving psi g0 rev(psi):", cur_ok)
print("generators preserving the kinetic term:", kin_ok)

# <F^2> = E^2 - B^2
E, B = rng.normal(size=3), rng.normal(size=3)
F = sum(E[k] * sig[k] + B[k] * I @ sig[k] for k in range(3))
assert ok(sca(F @ F), E @ E - B @ B)
# Yukawa: with phi=(0,v/sqrt2), -2y<r phi l~> equals -m<psi psi~>, m = y v/sqrt2, psi = l + r
Pp, Pm = (one + sig[2]) / 2, (one - sig[2]) / 2
M = rand_even(); l, r = M @ Pm, M @ Pp
y, v = 0.7, 1.3
assert ok(-2 * y * sca(r * (v / np.sqrt(2)) @ rev(l)), -(y * v / np.sqrt(2)) * sca(M @ rev(M)))
assert ok(sca(sum(gup[m] @ N[m] @ Pp for m in range(4)) @ I @ g[3] @ rev(M @ Pm)), 0)   # kinetic term does not mix hands
print("F^2, Yukawa mass, and handedness of the kinetic term ok")
