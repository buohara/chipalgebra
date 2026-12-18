# lfunctions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902116.svg)](https://doi.org/10.5281/zenodo.24902116)

This repository studies L-functions as descriptions of physical systems. Zeta functions and L-functions are known
to be the partition functions of several model systems, and the phases of those systems are read from the
variable s. The goal of this project is to use numerical exploration of physical systems to find and classify
L-functions, in order to assist materials research. Earlier work on hardware from algebras, on whole-number rotors
and on a learning-cell chip is kept in [archive](archive/).

| Folder | Contents |
|---|---|
| [kb](kb/) | the knowledge base: systems by physics area ([INDEX.md](kb/INDEX.md)) and by L-function ([LFUNCTIONS.md](kb/LFUNCTIONS.md)), and the counting techniques ([COUNTING.md](kb/COUNTING.md)) |
| [route](route/) | the code that takes a system from its cells to its L-function and writes the knowledge base |
| [docs/lfunction](docs/lfunction/) | the article [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf) and working notes |
| [experiments/mesh_lfunction](experiments/mesh_lfunction/) | scripts ([index](experiments/mesh_lfunction/INDEX.md)), measured results ([NOTES.md](experiments/mesh_lfunction/NOTES.md)), and what was tried and failed ([TRIED.md](experiments/mesh_lfunction/TRIED.md)) |
| [archive](archive/) | earlier work: hardware from algebras, whole-number rotors, a learning-cell chip |

## L-Functions of Physical Systems

Article: [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf) · DOI [10.5281/zenodo.24902116](https://doi.org/10.5281/zenodo.24902116) · citation: [CITATION.cff](CITATION.cff) · scripts: [experiments/mesh_lfunction](experiments/mesh_lfunction/) ([index](experiments/mesh_lfunction/INDEX.md)) · interactive picture: [waves.html](docs/lfunction/waves.html) (opens in a browser)

**Background.** A statistical model has a partition function, which is the sum over its states of
e^(−energy/temperature). The model changes phase where that function blows up or vanishes. For some model systems
the partition function is a zeta function or an L-function, and s is the inverse temperature.

| System | Partition function | Phase change |
|---|---|---|
| states are the whole numbers n, with energy log n; equivalently a gas with one kind of particle for each prime (Bost and Connes) | ζ(s) | at s = 1 |
| a chain of spins with energies taken from whole numbers (Knauf) | ζ(s − 1)/ζ(s) | at s = 2 |

The free energies of several plane models (dimers, spanning trees, the Ising magnet at some temperatures) are
values of L-functions. Kapustin and Witten derived the geometric form of the Langlands programme from
electric-magnetic duality in a four-dimensional gauge theory. Ben-Zvi, Sakellaridis and Venkatesh carry that
picture over to number theory, where L-functions are treated as partition functions. That last step is
conjecture, and this project takes it as a working guide. A search on 18 December 2026 did not find L-functions
used to classify materials or their phases.

**The goal.** The goal of this project is to use numerical exploration of physical systems to find and classify
L-functions, in order to assist materials research. Systems are worked through one at a time. For each system the
L-function is found, and what each value of s reads is recorded. A value of s can read a phase boundary, a free
energy, a loop value or a family of exact solutions.

**The conjecture.** The project is guided by one conjecture. The L-functions of physical systems form a table
that does for physical systems what the periodic table does for the elements and what the standard model does for
the particles, and the phase diagram of each system is read from its L-functions.

The periodic table and the standard model are the tables that chemistry and materials research use today, and
they describe ordinary matter. The conjecture is also a question about what lies beyond them. The same table can
be extended to other regimes of matter and energy, which here are plasmas, nuclear matter, the electroweak and
strong fields, and invented theories on the 5D mesh. The question is whether it shows structures there that
neither known table contains, and whether those structures are useful for a general chemistry: one set of rules
for which structures form and which phases they have, in any regime.

The reason to expect such a table is that all three are tables of representations. The periodic table sorts the
elements by the representations of rotation symmetry, which are the shells. The standard model sorts the
particles by the representations of its gauge groups. An L-function belongs to a representation as well: its
degree is the dimension of the representation, and its group is the image.

A row of the table is one system. It holds the degree, the group, and a strip along the system's parameter that
shows the transitions and the L-function between them. The strip for the electron on the square net is the
following.

```
energy E:    1      2      3      4      5      6       7       10
           15.a   24.a   21.a   edge   15.a   120.b   231.a   840.d (rank 1)
           └── inside the band ──┘      └────── outside the band ──────┘
```

The conjecture has parts. Each part is measured, or seen once, or open.

| Part | Statement | State on 18 December 2026 |
|---|---|---|
| degree | The degree is how many numbers each prime gives. For the free field it is the dimension of the mesh. A cell with more vertices raises it, and gauge turns are expected to raise it. | Measured for the free field on meshes of 2 to 5 dimensions. A plane curve of genus g gives 2g numbers, so the nets with curves of genus 3 to 11 are expected to have degree 6 to 22. That is not counted yet. |
| transitions | A transition of the system is a value of the parameter where its equation degenerates. | Measured for band edges, saddle energies, touching bands and the Ising critical temperatures. All of these were known before. |
| conductor | The primes of the conductor are the primes at which the parameter meets a transition. | Measured at all 108 curves of the two shared families, and at 117 of the 132 curves that belong to one net. |
| fingerprint | Two systems with the same L-function share their exact quantities up to simple fractions, and a duality appears as equal L-functions. | Measured: 15 L-functions occur in more than one area, and the dual temperatures of the triangular and honeycomb Ising magnets carry equal L-functions. |
| values | The values at s = 1 and s = 2 are the density of states, the Green function and the free energy. | Measured in the two shared families. The free energy fails at fractional parameters, and all three fail for the 15 curves that belong to one net. |
| rank | A zero at s = 1 goes with exact waves whose step factors are fractions. | Seen for the plane with mass. |
| group | The group of the L-function is the symmetry of the system, and in 4D the gauge group appears in it. | Open. The first test is the count for a field in an SU(2) background. |
| prediction | A row predicts a transition or a property that had not been computed or measured. | Not done. This is the test of the conjecture. |

The conductor part can be checked by hand. The electron on the square net has transitions at E = −4, 0 and 4. At
E = 5 the distances to them are 9, 5 and 1. The primes in those distances are 3 and 5, and the conductor is 15.

A part that fails for some system is a result, and it is recorded with the system.

**The table so far.** The rows are ordered by the dimension of the mesh and then by degree, which together play
the part of the period. Within a row the systems are grouped by the family of their equation. A cell marked open
has not been measured. The rows for 3D, spacetime and the 5D mesh are being worked on now.

| Mesh | Degree | Family | Systems | Transitions | Group |
|---|---|---|---|---|---|
| plane | 2 | square: X + 1/X + Y + 1/Y = t | electron on the square and Lieb nets and on the square net in a magnetic field; screened charge on the square and Lieb nets; Ising magnet on the square and Lieb nets | t = −4, 0, 4 | SU(2) at all 38 curves |
| plane | 2 | triangular: X + 1/X + Y + 1/Y + XY + 1/(XY) = t | electron on the triangular, honeycomb (graphene) and kagome nets and on four RCSR nets; screened charge on five nets; Ising magnet on the triangular and honeycomb nets | t = −3, −2, 6 | SU(2) at 68 curves; a smaller group, from extra symmetry, at t = 0 and t = −6 |
| plane | 2 | 15 curves of genus 1, each from one net | electron and screened charge on nine RCSR nets | different for each net | SU(2) at 129 curves; the smaller group at 3 |
| plane | 6 to 22, expected from the genus | 78 curves of genus 3 to 11, each from one net | electron and screened charge on RCSR nets | open | open |
| 3D | 3 | free field: u₁ + u₂ + u₃ = M | simple cubic net | M = ±6, ±2 | open |
| spacetime | 4 | free field: u₁ + u₂ + u₃ + u₄ = M | photon, W, Z and Higgs about the vacuum | M = 0, ±4, ±8 | open |
| spacetime | open | fields with U(1), SU(2) and SU(3) turns on edges | QED, electroweak, strong | open | open |
| 5D mesh of the conformal algebra | 5 | free field: u₁ + … + u₅ = M | made-up theories | M = ±10, ±6, ±2 | open |

The strip of each plane system, with the L-function between its transitions, is in [kb/INDEX.md](kb/INDEX.md).

**The route and the knowledge base.** Each system goes through six stages, and the result is an entry in
[kb](kb/). The entries are written by `python3 -m route build` and are not edited by hand.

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
of flux per face at E = ±3. [kb/README.md](kb/README.md) describes the entries.

**The line, by hand** ([line_gas.py](experiments/mesh_lfunction/line_gas.py)). The wire's equation
V(k+1) = 3V(k) − V(k−1) keeps Q = a² − 3ab + b² for neighbouring values a, b.

| On the mesh | In the gas |
|---|---|
| a whole-number solution that crosses zero, such as …, −1, 2, 7, 19, … (shifts counted once) | a state |
| its Q (here 11) | energy = log Q |
| the solutions of x + 1/x = 3 modulo p | the kinds of particle at p |
| s | inverse temperature |
| Σ over states of 1/Q^s = ζ(s) L(s) | partition function |

```
p = 11:  x = 5, 9     two kinds of particle, energy log 11      states with Q = 11: 2     Q = 121: 3
p = 7:   none         one kind, energy 2 log 7                  states with Q = 7:  0     Q = 49:  1
p = 5:   x = 4        one kind, energy log 5                    states with Q = 5:  1     Q = 25:  1
```

The number of states with energy up to E is 0.4304 e^E. A direct count gives 431 states with Q up to 1000,
against 430.4. The sum is therefore finite for s > 1 and infinite at s = 1, so the gas has a hottest temperature.
The constant 0.4304 is mass/√5, where the wire's mass is log 2.618 = 0.9624.

**Results so far.** The table shows what each value of s has read.

| Model | s | What it reads |
|---|---|---|
| line | 1 | the edge of the gas; the constant there is mass/√5 |
| plane, field with mass | 2 | free energy |
| plane, field with mass | 1, where the L-function vanishes | exact waves with fraction step factors; one such wave generates more ([plane_families.py](experiments/mesh_lfunction/plane_families.py)) |
| plane, Ising magnet | 2 | free energy |
| 4D, field without mass | 2 and 4 | one-loop value; growth of spanning trees |

So far only the line has been read as a gas. For the other models the states have not been identified.

**Method.** The exploration is numerical. A system is put on a mesh, where its equation has whole-number
coefficients, and its quantities are computed by direct sums. One way to find the L-function is to count the
solutions of the equation modulo each prime. Under refinement of the mesh by a prime p, with remainders kept, the
equation survives, so the counts at all primes build an L-function. The L-function is then tested against the
direct sums.

```
physical system  ->  equation on a mesh  ->  direct sums and counts modulo primes  ->  L-function  ->  phases and values at each s
```

**The equations.** On the mesh, ∇ = ∇∧ + ∇· acts on cells of every dimension. ∇∧ (interior sum): a k-cell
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

Worked example (M = 12, mass from counts): [mass note](docs/lfunction/mass_note.pdf).

Every result below is checked against an independent value. Results: [NOTES.md](experiments/mesh_lfunction/NOTES.md);
tried and failed: [TRIED.md](experiments/mesh_lfunction/TRIED.md); status: [STATUS.md](experiments/mesh_lfunction/STATUS.md).

### Status at a Glance

Each row is a physical system; each column is a step of the chain. ✓ worked · ½ partly · ✗ didn't · ○ not tried.

```
                          on the   one whole-   counts      L-function   physical
                          mesh     number eq.   obey law    type         value
2D  free field             ✓          ✓            ✓          deg 1        ✓
2D  massive field          ✓          ✓            ✓          deg 2        ✓
2D  magnetic field         ✓          ✓            ✓          deg 2        ✓
2D  Ising magnet           ✓          ✓            ✓          deg 2        ✓
4D  free field             ✓          ✓            ✓          deg 2        ✓
4D  massive field (free)   ✓          ✓            ✓          deg 4        ½
4D  electron, massive      ✓          ✓            ½          2+4+?        ○
4D  field in magnetic f.   ✓          ✓            ✗          ?            ○
4D  electron + QED         ○          ○            ○                       ○
4D  electroweak            ○          ○            ○                       ○
4D  interacting QED        ○          ○            ○                       ○
```

Every system goes as far as an equation on the mesh. 2D and 4D without mass go all the way to a physical value;
4D with mass: masses with symmetry sign + give a value (a cross-product of two loop integrals); sign − open. QED and electroweak are not reached.

### 2D (the Plane)

| Model | Quantity | L-function → result | Compared against |
|---|---|---|---|
| field without mass | growth of spanning trees | (4/π) L(2) = 1.1662 | classical (Catalan's constant) |
| field with mass | free energy | elliptic curve: (45/2π²) L(2) = 1.5080 | direct sum on the mesh |
| Ising magnet | free energy | same kind of curve: log 2 + (45/4π²) L(2) = 1.4471 | Onsager's exact solution |
| charged field in a magnetic field | free energy, masses 0, 1, 2 | elliptic curves: (rational) × L(2)/π² | direct sum, 15 digits |
| single loop (tadpole) | loop value | twisted curve, L(1) | direct sum (one factor fitted) |

### 4D (Spacetime)

| Model | Quantity | L-function → result | Compared against |
|---|---|---|---|
| field without mass | one-loop tadpole Z0 | modular form f: (3/π²) L(f, 2) = 0.154933390 | known to 400 digits, no closed form known ([Capitani](https://arxiv.org/abs/hep-lat/0211036)) |
| field without mass | growth of spanning trees | (162/π⁴) L(f, 4) + (14/3π²) ζ(3) = 1.99971 | direct sum |
| random walk | chance of never returning | 1 − π²/(24 L(f, 2)) = 0.1932 | known value |
| free massive field, M = 32 (symmetry sign +) | cross-product of two loop integrals | degree 4: −(π²/32) × cross-product = L(2), 114 digits. An instance of Deligne's conjecture (known phenomenon); this family's identity not found in the literature | direct sum |
| free massive field, M = 18, 21 (sign −) | loop integrals | degree 4; **no value yet** | direct sum |
| one-loop bubble | loop value | no L-function yet; mesh sum approaches the standard value | [LoopTools](https://arxiv.org/abs/hep-ph/9807565) |
| field without mass, one time direction | closed loop of one line, real part | modular form g of level 12: (3/π²) L(g, 2) = 0.284035743 | direct integral, 24 digits |
| plain mass equation, m² = 1, one time direction | counts of solutions | four numbers per prime at good primes; factors at 2 and 5 not found, **no L-function yet** | counts over p³ |
| two-loop diagram from plain equations | counts of solutions | modulo p: the diagram cut off at p steps. Cut into slices at fixed photon wave: along an axis each slice is a plane curve plus a 3D part with four numbers per prime | two counting routes; slices add up to the whole |
| electron (Dirac, Hestenes form) | counts of solutions | partly: some pieces are elliptic curves, two pieces unknown | — |

**Electron and electromagnetism in 4D (open).** Where each piece sits on the mesh
([note with pictures](docs/lfunction/hestenes_mesh.pdf)):

| Piece | Mesh cells |
|---|---|
| electron wave ψ | vertices, faces, 4-volumes |
| the equation | edges, 3-volumes |
| electromagnetic potential A | edges: one turn per edge, used at every step along it |
| mass | ψ times T = γ0γ1γ2, the 3-volume of time and the spin plane |

With these placements the free electron gives the relation of energy, momentum and mass.

**Mass as the limit of a ratio (line case checked).** On the wire with constant c = 3, the voltages along the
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

**A two-loop count (13 December, open).** A diagram with two loops, an electron loop with one photon across it,
was counted modulo primes with each line on the plain mass equation. Modulo p the count equals the diagram with
every line cut off at p steps. Cut into slices at a fixed photon wave, the count along an axis follows one rule
for the whole family, with four numbers per prime, and the three equations have exact solutions in fractions.
The details are in [NOTES.md](experiments/mesh_lfunction/NOTES.md). The scripts are
[two_loop_count.py](experiments/mesh_lfunction/two_loop_count.py),
[one_line_counts.py](experiments/mesh_lfunction/one_line_counts.py),
[two_loop_split.py](experiments/mesh_lfunction/two_loop_split.py),
[two_loop_slices.py](experiments/mesh_lfunction/two_loop_slices.py),
[slice_family.py](experiments/mesh_lfunction/slice_family.py) and
[consistency.py](experiments/mesh_lfunction/consistency.py). An earlier attempt, which read QED as an Euler
product with the geometry inside s, was set aside the same day ([TRIED.md](experiments/mesh_lfunction/TRIED.md)).

**From curves to higher dimensions** ([free_ladder.py](experiments/mesh_lfunction/free_ladder.py)). On a plane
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

**Next.**

1. The route is to be extended from two step factors to four, so that 4D QED, the electroweak theory and the
   strong force can have entries. The earlier 4D counts (photon, W, Z, Higgs, a field in an SU(2) background, a
   charged field with half a unit of flux) are the first systems to bring in. No SU(3) field is on the mesh yet.
2. Made-up theories on the 5D mesh of the conformal algebra can use the same extension.
3. Seventy-eight equations of the RCSR nets are curves of genus three or more. Their characteristic equations
   have degree six or more at each prime and are not counted yet.
4. The nets are not yet linked to materials. JARVIS-WTB and the OPTIMADE providers hold hopping models and
   structures that can be matched to each net.
5. The plane models have not been read as partition functions. Their states, their energy and their phases in s
   are still to be found.
6. Several questions are open in 4D: the curve behind a slice's four numbers, the whole L-function of one slice,
   a direct sum of the three-line diagram, the electron with ψ even in a fixed A, and what turns the two numbers
   per prime into physical values.

## License

MIT. See [LICENSE](LICENSE).
