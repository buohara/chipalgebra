# chipalgebra

[![tests](https://github.com/buohara/chipalgebra/actions/workflows/tests.yml/badge.svg)](https://github.com/buohara/chipalgebra/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902117.svg)](https://doi.org/10.5281/zenodo.24902117)

Hardware from algebraic structures, with a proof at each step, and arithmetic methods (counting solutions
modulo primes, whole-number rotors) for physics, codes and signal processing.

| Part | Writeup | Code |
|---|---|---|
| [Hardware from algebras](#hardware-from-algebras) | [paper](docs/paper/chipalgebra.pdf) (the target design; the code implements parts of it) | [src/chipalgebra](src/chipalgebra/), [experiments](experiments/) (top-level scripts) |
| [Physics on meshes: L-functions](#physics-on-meshes-l-functions) | [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf); working notes in [docs/lfunction](docs/lfunction/) | [experiments/mesh_lfunction](experiments/mesh_lfunction/) |
| [Quantum codes on meshes](#quantum-codes-on-meshes) | [notes](experiments/codes/quantum/NOTES.md) | [experiments/codes](experiments/codes/) |
| [Transforms and sampling](#transforms-and-sampling-with-whole-number-rotors) | [Transforms and Sampling with Whole-Number Rotors](docs/sampling/sampling.pdf) | [experiments/sampling](experiments/sampling/) |
| Learning-cell chip | [docs/DROID.md](docs/DROID.md) | [experiments/learning_cell](experiments/learning_cell/) |

## Hardware from algebras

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

## Physics on meshes: L-functions

Article: [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf) · DOI [10.5281/zenodo.24902117](https://doi.org/10.5281/zenodo.24902117) · citation: [CITATION.cff](CITATION.cff) · scripts: [experiments/mesh_lfunction](experiments/mesh_lfunction/) ([index](experiments/mesh_lfunction/INDEX.md))

**The idea.**

- Physics equations are constraints on fields over space and time.
- On a mesh that approximates space and time, the constraint becomes an equation with whole-number coefficients.
- Under refinement by a prime p, with remainders kept, the equation survives, so its solutions can be
  counted one prime at a time.
- The counts at all primes build one function, the **L-function**. Its values are the physical
  quantities: free energies, loop diagrams, probabilities.

```
field equation  ->  mesh  ->  whole-number equation  ->  count mod each prime  ->  L-function  ->  physical number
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

### Status at a glance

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
4D with mass: masses with symmetry sign + give a value (a cross-product of two loop integrals); sign − open. QED and electroweak are next.

### 2D (the plane)

| Model | Quantity | L-function → result | Compared against |
|---|---|---|---|
| field without mass | growth of spanning trees | (4/π) L(2) = 1.1662 | classical (Catalan's constant) |
| field with mass | free energy | elliptic curve: (45/2π²) L(2) = 1.5080 | direct sum on the mesh |
| Ising magnet | free energy | same kind of curve: log 2 + (45/4π²) L(2) = 1.4471 | Onsager's exact solution |
| charged field in a magnetic field | free energy, masses 0, 1, 2 | elliptic curves: (rational) × L(2)/π² | direct sum, 15 digits |
| single loop (tadpole) | loop value | twisted curve, L(1) | direct sum (one factor fitted) |

### 4D (spacetime)

| Model | Quantity | L-function → result | Compared against |
|---|---|---|---|
| field without mass | one-loop tadpole Z0 | modular form f: (3/π²) L(f, 2) = 0.154933390 | known to 400 digits, no closed form known ([Capitani](https://arxiv.org/abs/hep-lat/0211036)) |
| field without mass | growth of spanning trees | (162/π⁴) L(f, 4) + (14/3π²) ζ(3) = 1.99971 | direct sum |
| random walk | chance of never returning | 1 − π²/(24 L(f, 2)) = 0.1932 | known value |
| free massive field, M = 32 (symmetry sign +) | cross-product of two loop integrals | degree 4: −(π²/32) × cross-product = L(2), 114 digits. An instance of Deligne's conjecture (known phenomenon); this family's identity not found in the literature | direct sum |
| free massive field, M = 18, 21 (sign −) | loop integrals | degree 4; **no value yet** | direct sum |
| one-loop bubble | loop value | no L-function yet; mesh sum approaches the standard value | [LoopTools](https://arxiv.org/abs/hep-ph/9807565) |
| electron (Dirac, Hestenes form) | counts of solutions | partly: some pieces are elliptic curves, two pieces unknown | — |

**In progress: electron and electromagnetism in 4D.** Where each piece sits on the mesh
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

**Next.**

1. QED: add A to the electron equation (U(1) turns on edges).
2. Electroweak: the same with SU(2) turns.
3. In 4D each prime carries two numbers where the plane carries one; what turns them into physical values is open.

## Quantum codes on meshes

Scripts: [experiments/codes](experiments/codes/) · notes: [quantum/NOTES.md](experiments/codes/quantum/NOTES.md)

The two mesh constraints taken modulo 2 are the checks of a quantum error-correcting code: qubits on edges,
interior sums at vertices, boundary sums on faces. The number of protected qubits k is a count of solutions
modulo 2. This is the toric code; IBM's bivariate bicycle codes are the same construction with longer check
patterns, and the counting is the algebra already used for them. A parallel, not a new result.

| Code | Grid | Qubits | k published | k from counting |
|---|---|---|---|---|
| toric | 6 × 6, 5 × 7, 12 × 6 | 72, 70, 144 | 2 | 2 |
| IBM | 6 × 6 | 72 | 12 | 12 |
| IBM | 9 × 6 | 108 | 8 | 8 |
| IBM | 12 × 6 | 144 | 12 | 12 |

Counting reproduces the published k for 69 of 71 codes from three papers (the other two are most likely
transcription slips). The L-function does no work here, and the count does not give the distance (how many
errors a code survives).

| Folder | Contents |
|---|---|
| [codes/quantum](experiments/codes/quantum/) | k by counting against brute-force rank (`check_counts.py`); published codes (`codes_table.py`, `root_pattern.py`) |
| [codes/quantum_flux](experiments/codes/quantum_flux/) | codes lifted from a small graph with group labels (a gauge field); which group to use |
| [codes/storage](experiments/codes/storage/) | storage codes whose symbol positions are solutions of the mesh constraint; same strength as standard codes, 9 to 12% longer |

## Transforms and sampling with whole-number rotors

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

## Use

```sh
pip install -e ".[dev]"                     # Python 3.10+
chipalgebra build specs/gf256.calg --prove  # or: PYTHONPATH=src python3 -m chipalgebra build ...
python3 -m pytest                           # 71 tests, under a minute
```

A build prints every check and writes `build/<module>/`: Verilog (`rtl/`), a self-checking testbench (`tb/`),
Quartus project files for a Stratix 10 (`quartus/`, untested), solver files (`proofs/`, with `--prove`) and
`report.json`. Options: `--prove`, `--proof-timeout` (seconds per proof; a timeout is reported as such); for
Clifford specs `--width`, `--regs`, `--mult-budget`, `--lanes`. Hardware checks need the
[OSS CAD Suite](https://github.com/YosysHQ/oss-cad-suite-build/releases) (Yosys, Icarus, Verilator, SymbiYosys,
Bitwuzla) on `PATH`; checks whose tools are missing are skipped. The PDFs are built with LuaLaTeX (`make` in each
docs folder); the fonts are not redistributed (EB Garamond, Cormorant Garamond, Garamond-Math in `docs/*/fonts/`).

## Layout

```
src/chipalgebra/          the hardware tool
  bilinear.py             multiplication schemes: format, checker, derivation for Clifford algebras
  rtl_scheme.py           Verilog datapath from a scheme
  netlist.py              proof of a Verilog datapath by evaluating its netlist on symbols
  symbolic.py             polynomials, for proofs by symbolic evaluation
  spec.py, model.py       specification parser; law and agreement checks
  families/               GF(2^m), transform and Clifford cores: models, generators, proofs
  rtl/                    hand-written Verilog used by those cores
  prove.py                solver runner
  pipeline.py, cli.py     the build command
specs/                    algebra specifications (.calg)
tests/
experiments/
  *.py                    multiplication counts and scheme hardware
  mesh_lfunction/         physics on meshes: counting modulo primes, L-functions (INDEX.md lists the scripts)
  codes/                  quantum codes (quantum/, quantum_flux/) and storage codes (storage/)
  sampling/               transforms and sampling with whole-number rotors
  learning_cell/          learning-cell chip simulation
docs/
  paper/                  the hardware paper
  lfunction/              Meshes, Duals and Primes, and working notes
  sampling/               Transforms and Sampling with Whole-Number Rotors
  DESIGN.md               design, proof obligations, what is and is not verified
  LITERATURE.md           what is and is not new
  DROID.md                learning-cell chip
```

## License

MIT. See [LICENSE](LICENSE).
