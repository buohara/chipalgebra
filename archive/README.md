# Archive

This folder holds earlier work from before the repository turned to L-functions. It has the layout that the
repository root had, so the commands and links below work from this folder. The tests and the CI job for these
parts were removed on 18 December 2026. They remain in the git history and under the tag `v0.4`.

| Part | Writeup | Code |
|---|---|---|
| [Hardware from Algebras](#hardware-from-algebras) | [paper](docs/paper/chipalgebra.pdf) (the target design; the code implements parts of it) | [src/chipalgebra](src/chipalgebra/), [experiments](experiments/) (top-level scripts) |
| [Transforms and Sampling](#transforms-and-sampling-with-whole-number-rotors) | [Transforms and Sampling with Whole-Number Rotors](docs/sampling/sampling.pdf) | [experiments/sampling](experiments/sampling/) |
| Learning-cell chip | [docs/DROID.md](docs/DROID.md) | [experiments/learning_cell](experiments/learning_cell/) |
| Earlier threads of the L-function work | [docs/lfunction_threads.md](docs/lfunction_threads.md) | [experiments/mesh_lfunction](../experiments/mesh_lfunction/), which is not archived |

Setup, from this folder: `pip install -e .` (Python 3.10 or later). The hardware checks need the OSS CAD Suite on
`PATH` (Yosys, Icarus, Verilator, SymbiYosys, Bitwuzla).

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
