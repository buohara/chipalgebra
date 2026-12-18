# chipalgebra

[![tests](https://github.com/buohara/chipalgebra/actions/workflows/tests.yml/badge.svg)](https://github.com/buohara/chipalgebra/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902117.svg)](https://doi.org/10.5281/zenodo.24902117)

This repository studies L-functions as descriptions of physical systems. Zeta functions and L-functions are known
to be the partition functions of several model systems, and the phases of those systems are read from the
variable s. The goal of this project is to use numerical exploration of physical systems to find and classify
L-functions, in order to assist materials research. The repository also holds work on hardware from algebras, on
whole-number rotors and on a learning-cell chip.

| Part | Writeup | Code |
|---|---|---|
| [L-Functions of Physical Systems](#l-functions-of-physical-systems) | [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf); working notes in [docs/lfunction](docs/lfunction/) | [experiments/mesh_lfunction](experiments/mesh_lfunction/) |
| [Hardware from Algebras](#hardware-from-algebras) | [paper](docs/paper/chipalgebra.pdf) (the target design; the code implements parts of it) | [src/chipalgebra](src/chipalgebra/), [experiments](experiments/) (top-level scripts) |
| [Transforms and Sampling](#transforms-and-sampling-with-whole-number-rotors) | [Transforms and Sampling with Whole-Number Rotors](docs/sampling/sampling.pdf) | [experiments/sampling](experiments/sampling/) |
| Learning-cell chip | [docs/DROID.md](docs/DROID.md) | [experiments/learning_cell](experiments/learning_cell/) |

## L-Functions of Physical Systems

Article: [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf) · DOI [10.5281/zenodo.24902117](https://doi.org/10.5281/zenodo.24902117) · citation: [CITATION.cff](CITATION.cff) · scripts: [experiments/mesh_lfunction](experiments/mesh_lfunction/) ([index](experiments/mesh_lfunction/INDEX.md)) · interactive picture: [waves.html](docs/lfunction/waves.html) (opens in a browser)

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

**A two-loop count with plain equations (13 December).** A first count of a diagram with two loops: an electron
loop with one photon across it. Each line is on the plain equation, the mesh's second difference with one time
direction, u₀ − u₁ − u₂ − u₃ + 4 = −m² (m = 0 for the photon), and the lines are tied by "the photon carries
X/X′", X and X′ the step factors of the two electron lines. These are scalar equations. By Feynman's rules the
diagram is 2m² × (the three lines together) plus products of one-line loops, so in the continuum they are the
right ones; the mesh's own meeting point for ψ even is not settled. The photon's equation is the mesh's own
(F on faces). The first run had the sign of m² wrong; the numbers here are the corrected ones
([consistency.py](experiments/mesh_lfunction/consistency.py)).

| What was counted | Found |
|---|---|
| the diagram, modulo p | the count equals the diagram drawn on the mesh with every line cut off at p steps (primes 7 to 31); this holds whatever the equations are |
| the photon's line alone | two numbers per prime, a modular form of level 12; gives the value in the table above |
| the electron's line alone | four numbers per prime at good primes; no whole L-function yet |
| the three lines together, with everything built from one or two lines taken away | large and irregular: many numbers per prime |
| the three lines, cut into slices at fixed photon wave (the electron in one fixed wave of A) | photon along an axis: a plane curve (the plane with the electron's mass) plus a 3D part fixed by four numbers per prime, checked exactly at p = 7, 11, 17, 19. General photon waves: each slice varies by about 1.4 p; not pinned down |

So the many numbers of the tied diagram are, where checked, a family of small rules, one for each photon wave.
Along an axis the family has one counting rule; two square roots, √(25 − 4l) and √((4l − 1)(4l − 81)) with
l = z + 2 + 1/z for the photon's step factor z, decide the shape of the four numbers at each prime. The three
equations also have exact solutions in fractions, for instance electrons (t, t, 2, 2) and (t/z, t/z, 2, 2) with
photon (z, z, 1, 1) for any t and z ([slice_family.py](experiments/mesh_lfunction/slice_family.py)).
Scripts: [two_loop_count.py](experiments/mesh_lfunction/two_loop_count.py),
[one_line_counts.py](experiments/mesh_lfunction/one_line_counts.py),
[two_loop_split.py](experiments/mesh_lfunction/two_loop_split.py),
[two_loop_slices.py](experiments/mesh_lfunction/two_loop_slices.py). Set aside the same day: QED as an Euler
product with the geometry inside s ([TRIED.md](experiments/mesh_lfunction/TRIED.md)).

**Next.**

1. The plane models have not been read as partition functions. Their states, their energy and their phases in s
   are still to be found.
2. Further physical systems will be worked through one at a time and added to the tables.
3. Several questions are open in 4D: the curve behind a slice's four numbers, the whole L-function of one slice,
   a direct sum of the three-line diagram, the electron with ψ even in a fixed A, the electroweak case with SU(2)
   turns, and what turns the two numbers per prime into physical values.

## Hardware from Algebras

An algebra is given by its elements, operations and laws; the tool generates FPGA hardware for it and proves at
each step that the hardware has the algebra's properties. Not yet built: agents that propose designs, a
specification language for new algebras, and one build command covering everything below.

The main tool derives multiplication schemes for Clifford algebras. A term-by-term product in an n-dimensional
algebra takes up to n² multiplications; the schemes take fewer. Each scheme is checked by an exact identity in
whole numbers, turned into Verilog, and proved correct for every input on the synthesized netlist.

| Algebra | Use | Term by term | Scheme |
|---|---|---|---|
| Cl(0,2) | quaternions | 16 | 8 |
| Cl(3,0) | space | 64 | 21 |
| Cl(3,0,1), even part | rigid motions | 48 | 24 |
| Cl(4,1), even part | conformal motions | 256 | 56 |
| Cl(4,1) | conformal geometry | 1024 | 147 |

The smaller counts follow from the known structure of these algebras. The tool adds the checkable form, proofs
down to the circuit, and measured hardware cost. The Cl(4,1) circuit uses a seventh of the multiplier blocks of
the term-by-term version and about a third more logic.

```sh
PYTHONPATH=src python3 experiments/multiplication_counts.py     # thirteen algebras
PYTHONPATH=src python3 experiments/scheme_hardware.py --synth   # Verilog, simulation, sizes
```

Whole cores are built from a small specification language in the style of Maude. Each stage is tested against
the one before it; `--prove` proves what it can for every input.

| Spec | Algebra | Core | Proven for every input |
|---|---|---|---|
| [gf256.calg](specs/gf256.calg) | the field GF(2^8) | one-cycle add, multiply, inverse | laws, circuit model and Verilog |
| [ntt_12289.calg](specs/ntt_12289.calg) | length-1024 transform over Z/12289 | in-place transform with one butterfly | the modular multiplier |
| [cga.calg](specs/cga.calg) | Cl(4,1) | register machine, 8 multipliers, 129 cycles per product | laws, circuit model, sign logic |

## Transforms and Sampling with Whole-Number Rotors

Note: [Transforms and Sampling with Whole-Number Rotors](docs/sampling/sampling.pdf) · scripts:
[experiments/sampling](experiments/sampling/) (`worked_examples.py` recomputes every number in the note)

A whole-number rotor R = a + b e₂₃ + c e₃₁ + d e₁₂ (a, b, c, d integers) is an exact rotation with denominator
|R|² = a² + b² + c² + d². The note carries the number-theoretic transform and sampling theory over to rotations.

```
ordinary                                 with rotors
NTT        ω^N = 1 (mod p), N | p − 1    R^N = 1 (mod p), N | p + 1
Nyquist    samples on a mesh             rotations refined by the p + 1 rotors of size p
coprime    spacings p, q                 a rotor and its reverse in the plane
```

| Result | Value | Status |
|---|---|---|
| spread of the 6 rotors of size 5 over the sphere | largest eigenvalue ≤ 0.714 for degrees 1–12, below 2√5/6 = 0.745 (random: up to 0.807) | known theorem (Lubotzky, Phillips, Sarnak 1986), measured |
| quadrature on the sphere | rotor points beat random at low degree; the Fibonacci spiral is far better | measured |
| algebra of space modulo 13 | splits into two 2 × 2 matrix halves: 64 → 16 multiplications (14 with Strassen) | checked on 200 random products |
| rotor transform modulo 5 | length 6 with R = 3 + e₃₁ + e₁₂ (no scalar root of order 6 exists) | known (field with p² elements) |
| sparse array in the plane, rotors 2 ± e₁₂ | 58 sensors cover a gap-free 21 × 21 block of differences; a full 8 × 8 array (64) covers 15 × 15 | measured; a case of Vaidyanathan and Pal (2011) |
| rigid motions (motors) of prime size | — | next |

## License

MIT. See [LICENSE](LICENSE).
