# chipalgebra

[![tests](https://github.com/buohara/chipalgebra/actions/workflows/tests.yml/badge.svg)](https://github.com/buohara/chipalgebra/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902117.svg)](https://doi.org/10.5281/zenodo.24902117)

Hardware from algebraic structures. You state an algebra — its elements, its operations and
the laws they obey — and the tool derives FPGA hardware for it, with a proof at each step that
the hardware has the algebra's properties.

> **Also here: _Meshes, Duals and Primes_**, an article on computing
> physical quantities on a mesh by counting solutions modulo primes.
> [Read the PDF](docs/lfunction/lfunction2.pdf) or the [summary below](#article-meshes-duals-and-primes).

> **Status: research prototype.** The paper in [docs/paper](docs/paper/chipalgebra.pdf)
> describes the design this project is working toward. The code implements parts of it.
> Not yet built: AI agents that propose designs, a specification language in which the user
> defines a new algebra from scratch, and a single build command that covers everything below.

## Overview

The main tool finds faster ways to multiply in Clifford algebras. Multiplying two elements of an
n-dimensional algebra term by term takes up to n² multiplications. For any Clifford algebra Cl(p,q,r), or
its even part, the tool derives a scheme that uses far fewer. Each scheme is checked by an exact identity
in whole numbers, turned into a Verilog circuit, and the circuit is proved correct for every input by
evaluating its synthesized netlist with symbols in place of numbers.

| Algebra | Use | Term by term | Scheme |
|---|---|---|---|
| Cl(0,2) | quaternions | 16 | 8 |
| Cl(3,0) | space | 64 | 21 |
| Cl(3,0,1), even part | rigid motions | 48 | 24 |
| Cl(4,1), even part | conformal motions | 256 | 56 |
| Cl(4,1) | conformal geometry | 1024 | 147 |

The smaller counts follow from the known structure of these algebras. The tool contributes the
checkable form, the proofs down to the circuit, and measured hardware cost. Fewer multipliers come at the
price of more adders: the Cl(4,1) circuit uses a seventh of the multiplier blocks of the term-by-term
version and about a third more logic.

```sh
PYTHONPATH=src python3 experiments/multiplication_counts.py     # thirteen algebras
PYTHONPATH=src python3 experiments/scheme_hardware.py --synth   # Verilog, simulation, sizes
```

An earlier part of the project builds whole cores from a small specification written in a style like
Maude. Each stage is tested against the one before it, and with `--prove` the tool proves what it can for
every input.

| Spec | Algebra | Core | Proven for every input |
|---|---|---|---|
| [gf256.calg](specs/gf256.calg) | the field GF(2^8) | one-cycle add, multiply, inverse | laws, circuit model and Verilog |
| [ntt_12289.calg](specs/ntt_12289.calg) | length-1024 transform over Z/12289 | in-place transform with one butterfly | the modular multiplier |
| [cga.calg](specs/cga.calg) | Cl(4,1) | register machine, 8 multipliers, 129 cycles per product | laws, circuit model, sign logic |

```sh
chipalgebra build specs/gf256.calg --prove
```

## Article: Meshes, Duals and Primes

[Read the PDF](docs/lfunction/lfunction2.pdf) · Ben O'Hara · DOI [10.5281/zenodo.24902117](https://doi.org/10.5281/zenodo.24902117) · cite via [CITATION.cff](CITATION.cff)

**The idea.**

- Physics equations are constraints on fields over space and time.
- Approximate space and time by a mesh. The constraint becomes an equation with whole-number coefficients.
- Refine the mesh by a prime p and keep remainders. The equation survives, so its solutions can be
  counted, one prime at a time.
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

Every result below is computed in [experiments/mesh_lfunction](experiments/mesh_lfunction/) and checked
against an independent value. Details: [NOTES.md](experiments/mesh_lfunction/NOTES.md); what was tried and
failed: [TRIED.md](experiments/mesh_lfunction/TRIED.md); current status and next steps:
[STATUS.md](experiments/mesh_lfunction/STATUS.md).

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

With these placements the free electron gives the correct relation of energy, momentum and mass.

**Mass as the limit of a ratio (idea, line case checked).** On the wire with constant c = 3, the
voltages along the line are 0, 1, 3, 8, 21, 55, 144, … Their ratios converge:

```
3/1   8/3    21/8   55/21  144/55
3.0   2.667  2.625  2.619  2.618  →  x = 2.618 (the golden ratio squared)
```

The physical mass is log x = 0.9624, how fast a disturbance dies off per step. Mass is not put
in as a number; it is the limit of a ratio of whole numbers that the constraint produces.

Refining the mesh changes the constant, which is what renormalization means here:

| mesh | constant that gives the same physical mass |
|---|---|
| steps N times coarser | x^N + x^−N = 3, 7, 18, 47, 123 for N = 1…5 |
| steps 2 times finer | √5 = 2.236 (no longer a whole number) |

Modulo a prime p, the constant on the mesh p times coarser is the original one again: for p = 5
it is 123 = 24·5 + 3, for p = 7 it is 843 = 120·7 + 3 (Fermat's trick). So under prime refinement the mass
is a fixed point modulo p. Going finer needs roots of x, and only special masses stay whole
numbers. Open: the same for the 4D mass term and for charge, where the edge rotor R would run
as R → R^N.

We speculate that a similar converging sequence shows up in mass and charge renormalization in
other physical theories. This is a guess, not yet tested.

**Next.**

1. QED: add A to the electron equation (U(1) turns on edges).
2. Electroweak: the same with SU(2) turns.
3. In 4D each prime carries two numbers where the plane carries one; find what turns them into physical values.

### Quantum codes: a parallel, not a new result

The two mesh constraints taken modulo 2 are the checks of a quantum error-correcting code: qubits on edges,
interior sums at vertices, boundary sums on faces. The number of protected qubits k is a count of solutions
modulo 2. This is the toric code, and IBM's bivariate bicycle codes are the same construction with longer check
patterns. The counting is the algebra already used for those codes; nothing here is new.

| Code | Grid | Qubits | k published | k from counting |
|---|---|---|---|---|
| toric | 6 × 6, 5 × 7, 12 × 6 | 72, 70, 144 | 2 | 2 |
| IBM | 6 × 6 | 72 | 12 | 12 |
| IBM | 9 × 6 | 108 | 8 | 8 |
| IBM | 12 × 6 | 144 | 12 | 12 |

Counting reproduces the published k for 69 of 71 codes from three papers (the other two are most likely
transcription slips). The L-function does no work here: the count itself is the answer. The count does not give
the distance (how many errors a code survives). Details:
[experiments/quantum_codes/NOTES.md](experiments/quantum_codes/NOTES.md).

## Setup

```sh
git clone https://github.com/buohara/chipalgebra.git
cd chipalgebra
python3 -m venv .venv && . .venv/bin/activate
pip install -e ".[dev]"
```

Python 3.10 or newer. The package needs numpy; `dev` adds pytest.

The hardware checks need external tools. The simplest way to get all of them is the
[OSS CAD Suite](https://github.com/YosysHQ/oss-cad-suite-build/releases), one self-contained
download (about 0.7 GB, 2.5 GB unpacked) that needs no root access:

```sh
mkdir -p ~/.local/opt && cd ~/.local/opt
curl -LO https://github.com/YosysHQ/oss-cad-suite-build/releases/download/2026-11-15/oss-cad-suite-linux-x64-20261115.tgz
tar -xzf oss-cad-suite-linux-x64-20261115.tgz
export PATH="$HOME/.local/opt/oss-cad-suite/bin:$PATH"    # add to your shell profile
```

| Tool | Used for |
|---|---|
| Icarus Verilog, Verilator | simulating and linting generated Verilog |
| Yosys | reading Verilog for the netlist proofs; size estimates |
| SymbiYosys, Bitwuzla | solver proofs (`--prove`) |

Anything that needs a missing tool is skipped, not failed.

## Use

```sh
chipalgebra build specs/cga.calg            # or: PYTHONPATH=src python3 -m chipalgebra build ...
```

Each build prints every check and writes `build/<module>/` with the Verilog (`rtl/`), a
self-checking testbench (`tb/`), Quartus project files for a Stratix 10 (`quartus/`, untested),
solver files (`proofs/`, with `--prove`) and `report.json`.

Options: `--prove` attempts the proofs, with `--proof-timeout` seconds each (a timeout is
reported as such, neither pass nor fail). For Clifford specs: `--width`, `--regs`,
`--mult-budget`, `--lanes`.

## Test

```sh
python3 -m pytest        # 71 tests, under a minute
```

## Building the paper

The PDF is in the repository at [docs/paper/chipalgebra.pdf](docs/paper/chipalgebra.pdf). To
rebuild it you need LuaLaTeX and four font files, which are not redistributed here. Put them in
`docs/paper/fonts/` under exactly these names:

| File | Font | Source |
|---|---|---|
| `EBGaramond.ttf`, `EBGaramond-Italic.ttf` | EB Garamond | [Google Fonts](https://fonts.google.com/specimen/EB+Garamond) |
| `CormorantGaramond.ttf` | Cormorant Garamond | [Google Fonts](https://fonts.google.com/specimen/Cormorant+Garamond) |
| `Garamond-Math.otf` | Garamond-Math | [CTAN](https://ctan.org/pkg/garamond-math) |

The Google Fonts downloads are variable fonts with longer file names; rename them. Then:

```sh
cd docs/paper && make
```

## Layout

```
specs/                    algebra specifications (.calg)
experiments/              multiplication counts and scheme hardware
src/chipalgebra/
  bilinear.py             multiplication schemes: format, checker, derivation for Clifford algebras
  rtl_scheme.py           Verilog datapath from a scheme
  netlist.py              proof of a Verilog datapath by evaluating its netlist on symbols
  symbolic.py             polynomials, for proofs by symbolic evaluation
  spec.py, model.py       specification parser; law and agreement checks
  families/               GF(2^m), transform and Clifford cores: models, generators, proofs
  rtl/                    hand-written Verilog used by those cores
  prove.py                solver runner
  pipeline.py, cli.py     the build command
tests/
docs/DESIGN.md            design, proof obligations, what is and is not verified
docs/LITERATURE.md        what is and is not new
docs/paper/               the paper
```

## License

MIT. See [LICENSE](LICENSE).
