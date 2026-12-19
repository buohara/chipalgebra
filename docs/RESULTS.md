# Results in Detail

This page holds the detailed tables behind the results in the [README](../README.md): the knowledge base, the
equations on the mesh, and the earlier results in the plane and in 4D. The dated record of every measurement
is in [NOTES.md](../experiments/mesh_lfunction/NOTES.md). Two earlier threads, the reading of an L-function as
a gas and the counts for Feynman diagrams, are in [the archive](../archive/docs/lfunction_threads.md).

## The Route and the Knowledge Base

Each system goes through six stages, and the result is an entry in
[kb](../kb/). The entries are written by `python3 -m route build` and are not edited by hand.

| Stage | What happens |
|---|---|
| 1. Cells | The lattice is taken as vertices, edges and faces, from a dataset where one exists. |
| 2. Equation | The field and the operator are placed on the cells. Step factors X, Y turn this into one whole-number equation with a parameter (energy, temperature or screening length). |
| 3. Family | The equation is a curve for each value of the parameter. The values where the curve degenerates are found. |
| 4. Frobenius | Solutions are counted modulo p and compared with the curve's number a_p at each prime. |
| 5. Identify | The curve is looked up in the LMFDB, the public database of L-functions. |
| 6. Read | Direct sums on the mesh are compared with the curve's periods and L-values. |

The systems are classified by physics area. The table gives the state of the knowledge base on 18 December 2026.

| Area | System | Entries | L-functions with an LMFDB label |
|---|---|---|---|
| QED | none yet: taken on the 4D mesh only | 0 | 0 |
| Electroweak | none yet: taken on the 4D mesh only | 0 | 0 |
| Strong | none yet | 0 | 0 |
| Nuclear | none yet | 0 | 0 |
| Ising models | the Ising magnet on the square, triangular, honeycomb and Lieb nets | 4 | 15 |
| Semiconductor | an electron hopping on a plane net: five built-in nets, the square net in a magnetic field, and 57 nets from the RCSR database | 63 | 74 |
| Plasmas | a screened charge on a plane net: five built-in nets and 42 RCSR nets | 47 | 56 |

The route handles two step factors so far, which is a plane mesh. The 4D results further down this page were
made before the route existed and are not entries yet.

Two equations serve 21 of the 114 systems. The other 93 equations each belong to one net, and 15 of those are
curves of genus one, which is the case the later stages handle.

```
square family        X + 1/X + Y + 1/Y = t                       special values t = -4, 0, 4
triangular family    X + 1/X + Y + 1/Y + X Y + 1/(X Y) = t       special values t = -3, -2, 6
```

| System | Family | Map |
|---|---|---|
| electron on the square net | square | t = E |
| electron on the honeycomb net (graphene) | triangular | t = E² − 3 |
| electron on the kagome net | triangular | t = E² − 2E − 2, and a flat band at E = −2 |
| electron on the square net with half a unit of flux per face | square | t = E² − 4 |
| screened charge on the square net | square | t = K + 4, with K the inverse square of the screening length |
| Ising magnet on the square net | square | t = (v² + 1)² / (v (1 − v²)), with v = tanh(J/kT) |

The special values are the band edges and saddle energies of the electron, the point E = 0 where the two bands of
graphene touch, and the critical temperature of the magnet. The magnet reaches t = 4 exactly at v = √2 − 1, and
the same calculation gives 2 − √3 on the triangular net and 1/√3 on the honeycomb net. These three values are
the known ones.

The build computed the curve at 240 parameter values, which gave 200 different curves. The measured results are
the following.

| Check or reading | Result |
|---|---|
| direct count of solutions modulo p against a_p, primes below 100 | agrees at all 202 values where the points at infinity could be counted; at the other 38 those points were not counted independently |
| LMFDB label | found at 179 values, which carry 128 different L-functions; at the other 61 the conductor is above the database's range |
| one L-function in more than one physics area | 15 cases |
| energy inside a band: density of states | a simple fraction times (real period)/4π², at all 17 curves of the two shared families |
| energy outside the band: Green function at the origin | a simple fraction times (imaginary period)/2π, at all 79 curves |
| energy outside the band: free energy | a simple fraction times L′(0), at all 54 whole-number t, and at none of the 25 fractional t |

One curve can be followed by hand. The electron on the square net at E = 5 has the curve 15.a6 of the LMFDB. The
average of 1/(5 − X − 1/X − Y − 1/Y) over the waves is 0.254049840024, which is the curve's imaginary period
divided by 2π. The average of the logarithm is 1.50798260228, which is 6 L′(0). The same L-function, 15.a,
belongs to the screened charge on the square net at K = 1 and to the electron in a magnetic field of half a unit
of flux per face at E = ±3. [kb/README.md](../kb/README.md) describes the entries.

## The Equations

On the mesh, ∇ = ∇∧ + ∇· acts on cells of every dimension. ∇∧ (interior sum): a k-cell
to the (k+1)-cells around it. ∇· (boundary sum): a k-cell to the (k−1)-cells on its boundary. Each grade of a field
sits on cells of that dimension; the equation holds on every cell it reaches. Step factors yᵢ turn it into one
polynomial, counted modulo p (d = dimension, a = step, (ma)² a whole number).

```
continuous equation  ->  sum over mesh cells (whole-number coefficients)  ->  polynomial in step factors yᵢ  ->  count solutions mod p
```

| Model | Continuous | Cells | Sum on the mesh | Whole-number equation |
|---|---|---|---|---|
| field without mass | ∇·∇∧φ = 0 | φ: vertices; ∇∧φ: edges | Σ over edges e at n of [φ(end of e) − φ(n)] = 0 | Σᵢ (yᵢ + 1/yᵢ) = 2d |
| field with mass m | ∇·∇∧φ = m²φ | same | Σ over edges e at n of [φ(end of e) − φ(n)] = (ma)² φ(n) | Σᵢ (yᵢ + 1/yᵢ) = 2d + (ma)² |
| charged field, magnetic field | (∇ − ieA)²φ = m²φ | φ: vertices; A: rotors R on edges | Σ over edges e at n of [R_e φ(end of e) − φ(n)] = (ma)² φ(n) | small matrix in the yᵢ |
| Ising magnet | energy −J Σ s s′ | spins: vertices; coupling: edges | Σ over spins of Π over edges e^(K s s′) | reduces to a free field |
| electron | ∇ψ = mψT, T = γ₀γ₁γ₂ | ψ: vertices, faces, 4-volumes; ∇ψ: edges, 3-volumes | Σᵢ γᵢ [ψ(n + ½eᵢ) − ψ(n − ½eᵢ)] = m ψ(n) T | Σ σᵢ(uᵢ − 2) = −m², uᵢ = yᵢ² + 1/yᵢ² |

Worked example (M = 12, mass from counts): [mass note](lfunction/mass_note.pdf).

Every result below is checked against an independent value. Results: [NOTES.md](../experiments/mesh_lfunction/NOTES.md);
tried and failed: [TRIED.md](../experiments/mesh_lfunction/TRIED.md); status: [STATUS.md](../experiments/mesh_lfunction/STATUS.md).

## 2D (the Plane)

| Model | Quantity | L-function → result | Compared against |
|---|---|---|---|
| field without mass | growth of spanning trees | (4/π) L(2) = 1.1662 | classical (Catalan's constant) |
| field with mass | free energy | elliptic curve: (45/2π²) L(2) = 1.5080 | direct sum on the mesh |
| Ising magnet | free energy | same kind of curve: log 2 + (45/4π²) L(2) = 1.4471 | Onsager's exact solution |
| charged field in a magnetic field | free energy, masses 0, 1, 2 | elliptic curves: (rational) × L(2)/π² | direct sum, 15 digits |
| single loop (tadpole) | loop value | twisted curve, L(1) | direct sum (one factor fitted) |

## 4D (Spacetime)

| Model | Quantity | L-function → result | Compared against |
|---|---|---|---|
| field without mass | one-loop tadpole Z0 | modular form f: (3/π²) L(f, 2) = 0.154933390 | the published decimals, which the papers give without a formula ([Capitani](https://arxiv.org/abs/hep-lat/0211036)) |
| field without mass | growth of spanning trees | (162/π⁴) L(f, 4) + (14/3π²) ζ(3) = 1.99971 | direct sum |
| random walk | chance of never returning | 1 − π²/(24 L(f, 2)) = 0.1932 | known value |
| free massive field, M = 32 (symmetry sign +) | cross-product of two loop integrals | degree 4: −(π²/32) × cross-product = L(2), 114 digits. An instance of Deligne's conjecture (known phenomenon); this family's identity not found in the literature | direct sum |
| free massive field, M = 18, 21 (sign −) | loop integrals | degree 4; **no value yet** | direct sum |
| electron (Dirac, Hestenes form) | counts of solutions | partly: some pieces are elliptic curves, two pieces unknown | — |

## Electron and Electromagnetism in 4D (Open)

Where each piece sits on the mesh
([note with pictures](lfunction/hestenes_mesh.pdf)):

| Piece | Mesh cells |
|---|---|
| electron wave ψ | vertices, faces, 4-volumes |
| the equation | edges, 3-volumes |
| electromagnetic potential A | edges: one turn per edge, used at every step along it |
| mass | ψ times T = γ0γ1γ2, the 3-volume of time and the spin plane |

With these placements the free electron gives the relation of energy, momentum and mass.

## Mass as the Limit of a Ratio (Line Case Checked)

On the wire with constant c = 3, the voltages along the
line are 0, 1, 3, 8, 21, 55, 144, …, and their ratios converge:

```
3/1   8/3    21/8   55/21  144/55
3.0   2.667  2.625  2.619  2.618  →  x = 2.618 (the golden ratio squared)
```

The mass is log x = 0.9624, the rate at which a disturbance dies off per step: the limit of a ratio of whole
numbers produced by the constraint. Refining the mesh changes the constant (renormalization):

| mesh | constant that gives the same physical mass |
|---|---|
| steps N times coarser | x^N + x^−N = 3, 7, 18, 47, 123 for N = 1…5 |
| steps 2 times finer | √5 = 2.236 (no longer a whole number) |

Modulo a prime p, the constant on the mesh p times coarser is the original one again (p = 5: 123 = 24·5 + 3;
p = 7: 843 = 120·7 + 3; Fermat's trick), so under prime refinement the mass is a fixed point modulo p. Going finer
needs roots of x, and only special masses stay whole numbers. Open: the same for the 4D mass term, for charge
(edge rotor R → R^N), and for renormalization in other theories.

## From Curves to Higher Dimensions

The script is [free_ladder.py](../experiments/mesh_lfunction/free_ladder.py). On a plane
mesh the equation has two step factors and is a curve. On a mesh of n dimensions it has n step factors. The free
field with mass has the equation u₁ + … + uₙ = M with uᵢ = Xᵢ + 1/Xᵢ, and the count over fields of p, p², p³, …
elements shows how many numbers each prime gives.

| Mesh | Shape of the equation | Numbers per prime | Size of each | Cases that pass |
|---|---|---|---|---|
| 2D, the plane | curve | 2 | √p | 74 of 74 |
| 3D | surface | 3 | p | 48 of 48 |
| 4D, spacetime | threefold | 4 | p√p | 16 of 16 |
| 5D, the mesh of the conformal algebra | fourfold | 5 | p² | 6 of 6 |

A case is one prime and one mass. It passes when the n numbers solve one equation with whole coefficients, all
have the stated size, and predict the next count. No case passes with n − 1 numbers.
