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

## What works today

**Cheaper multiplication for Clifford algebras, proven.** Multiplying two elements of an
n-dimensional algebra term by term takes up to n² multiplications. The tool derives schemes
that need far fewer, for any Clifford algebra Cl(p,q,r) or its even part, checks each scheme by
an exact integer identity, generates a Verilog datapath from it, and proves the Verilog for
every input by evaluating its synthesized netlist on symbols.

| Algebra | Use | Term by term | Scheme |
|---|---|---|---|
| Cl(0,2) | quaternions | 16 | 8 |
| Cl(3,0) | space | 64 | 21 |
| Cl(3,0,1), even part | rigid motions | 48 | 24 |
| Cl(4,1), even part | conformal motions | 256 | 56 |
| Cl(4,1) | conformal geometry | 1024 | 147 |

The counts follow from the classical structure of these algebras; what the tool adds is the
checkable form, the proofs down to hardware, and measured cost. Fewer multipliers cost more
adders: the Cl(4,1) datapath uses a seventh of the multiplier blocks and about a third more
logic than the term-by-term one.

```sh
PYTHONPATH=src python3 experiments/multiplication_counts.py     # thirteen algebras
PYTHONPATH=src python3 experiments/scheme_hardware.py --synth   # Verilog, simulation, sizes
```

**Complete cores from a specification.** An earlier part of the project builds whole cores from
a small Maude-style specification, testing each stage against the one before and, with
`--prove`, proving what it can for every input.

| Spec | Algebra | Core | Proven for every input |
|---|---|---|---|
| [gf256.calg](specs/gf256.calg) | the field GF(2^8) | one-cycle add, multiply, inverse | laws, circuit model and Verilog |
| [ntt_12289.calg](specs/ntt_12289.calg) | length-1024 transform over Z/12289 | in-place transform with one butterfly | the modular multiplier |
| [cga.calg](specs/cga.calg) | Cl(4,1) | register machine, 8 multipliers, 129 cycles per product | laws, circuit model, sign logic |

```sh
chipalgebra build specs/gf256.calg --prove
```

## Article: Meshes, Duals and Primes

**Author:** Ben O'Hara. **First posted:** 5 December 2026. **This version:** 6 December 2026.
**Read:** [lfunction2.pdf](docs/lfunction/lfunction2.pdf) (source: [lfunction2.tex](docs/lfunction/lfunction2.tex)).
**DOI:** [10.5281/zenodo.24902117](https://doi.org/10.5281/zenodo.24902117) (archived on Zenodo).
**Cite:** see [CITATION.cff](CITATION.cff), or the "Cite this repository" button on GitHub.

Numbers placed on the cells of a mesh obey flux conservation, and the same law holds on the dual
mesh. Together the two give one equation with whole-number coefficients. Refining the mesh by a
prime p leaves that equation unchanged modulo p, so its solutions can be counted one prime at a
time. The counts are collected in an L-function, and partial products of the L-function give
statistical quantities of the mesh: free energies, loop diagrams, the sizes of quantum codes.

New results in the article. Both sides of each identity were computed to 30 or more digits; the
identities are not proved.

- The one-loop tadpole of the four-dimensional mesh, the constant Z0 of lattice perturbation theory
  (also the 4D Watson integral): the average of 1/(8 - u1 - u2 - u3 - u4) with u_i = 2 cos(theta_i), is
  Z0 = (3 / pi^2) L(f, 2) = 0.15493339023106021408...
  Z0 is known numerically to about 400 digits, and in 2008 no closed form was known
  ([Capitani](https://arxiv.org/abs/hep-lat/0211036), [Laporta](https://arxiv.org/abs/0803.1007)). We have not
  found this formula in later work, but have not searched exhaustively.
- The spanning-tree constant of the four-dimensional mesh, equal to the Mahler measure
  of x1 + 1/x1 + x2 + 1/x2 + x3 + 1/x3 + x4 + 1/x4 - 8:
  (162 / pi^4) L(f, 4) + (14 / 3 pi^2) zeta(3) = 1.99970764451731255968...
- The return probability of the simple random walk in four dimensions: 1 - pi^2 / (24 L(f, 2)) = 0.1932...
- Here f = eta(t)^2 eta(2t)^2 eta(3t)^2 eta(6t)^2, the modular form of weight 4 and level 6. The number of
  solutions of u1 + u2 + u3 + u4 = 8 modulo p is p^3 - 4p^2 + 3p - 7 - a_p(f) - 3p a_p(E), with E the
  elliptic curve u + v = 8 of conductor 24.
- With a mass, u1 + u2 + u3 + u4 = 18, 21, 32: L-functions of degree 4 with conductors 480480, 672945 and
  5040, each satisfying its functional equation s <-> 4 - s.

The chain of steps:

```
numbers on a mesh:    the volume element gives    one polynomial      count its solutions     the counts make     its values are the
flux is conserved  -> a dual mesh; flux is    -> equation in      -> modulo each prime    -> an L-function    -> quantities wanted
on every cell         conserved there too        whole numbers
```

Quantities on the cells of a mesh (vertices, edges, faces, written with geometric algebra) obey
generalized flux conservation: the signed sum over the boundary of a cell is balanced by the
value on the cell. The volume element of the surrounding space exchanges each cell with its dual,
so the same law holds on the dual mesh. The two constraints reduce to one equation with
whole-number coefficients, whose solutions can be counted modulo primes. Reciprocity laws (the
Langlands programme) organise the counts into an L-function, and its values are free energies
and other quantities of lattice field theory.

| Mesh | Equation | Computed |
|------|----------|----------|
| a line (leaky resistor chain) | x + 1/x = 3 | free energy = sqrt(5) L(1) = 0.9624 (Dirichlet) |
| the plane, massless | x + 1/x + y + 1/y = 4 | spanning-tree growth = (4/pi) L(2) = 1.1662 |
| the plane, free field | x + 1/x + y + 1/y = 5 | free energy = (45 / 2 pi^2) L(2) = 1.507982602 |
| four dimensions, massless | u1 + u2 + u3 + u4 = 8 | spanning-tree growth = (162 / pi^4) L(4) + (14 / 3 pi^2) zeta(3) = 1.9997076445; one-loop tadpole Z0 = (3 / pi^2) L(2) = 0.1549333902; L of eta(t)^2 eta(2t)^2 eta(3t)^2 eta(6t)^2 |
| half a unit of magnetic flux, all cells | x + 1/x + y + 1/y = c^2 - 8 | free energy = (24 / pi^2) L(2) = 2.045696268 at c = 4 |
| Wilson electron, c = 2 | (u - c)(v - c) = (c^2 - 8)/2 | free energy = log 2 + (18 / pi^2) L(2) = 2.227419381 |
| non-commuting rotations | (c - u - v)^2 + u^2 + v^2 = 8 | a degree-4 L-function; its value is not yet matched |
| Ising model, sinh 2K = 2 | x + 1/x + y + 1/y = 2(s + 1/s) = 5 | log Z per site = log 2 + (45 / 4 pi^2) L(2) = 1.447138482 |
| any of these, modulo p | | a_p = closed paths shorter than p, modulo p (Feynman paths) |
| stacked quantum code | free-field equation, z = 1 | protects 2 N_p systems |

Here u = x + 1/x and v = y + 1/y. The first three rows are classical (Dirichlet, Kirchhoff, Boyd's
Mahler-measure relations); the rest were worked out for the article and have not been checked
against the literature. Every number is recomputed by the scripts in
[experiments/mesh_lfunction](experiments/mesh_lfunction/) (`make check2` in `docs/lfunction`);
[NOTES.md](experiments/mesh_lfunction/NOTES.md) lists the measured results and what is open.

### Tests and references

The method is being built into one library for meshes in 1 to 5 dimensions,
[meshga.py](experiments/mesh_lfunction/meshga.py): a multivector on every cell, flux conservation on the
mesh and on its dual, and counting modulo primes. Each result is checked against an independent
reference:

| Test | Reference |
|---|---|
| Fields without interactions, 2D to 4D | direct sum over all patterns on a small mesh |
| 4D one-loop tadpole | Z0 = 0.154933390231060214..., [Capitani, Lattice perturbation theory](https://arxiv.org/abs/hep-lat/0211036) |
| 2D Ising model | Onsager's exact solution, Phys. Rev. 65 (1944) 117 |
| 2D gauge fields | plaquette average I1(b)/I0(b) for U(1), I2(b)/I1(b) for SU(2), exact on any lattice ([hep-lat/9806017](https://arxiv.org/abs/hep-lat/9806017)) |
| 3D Ising transition | K_c = 0.221654626(5), [Ferrenberg, Xu and Landau 2018](https://arxiv.org/abs/1806.03558) |
| Electroweak one-loop diagrams | standard one-loop functions from [LoopTools](https://arxiv.org/abs/hep-ph/9807565), compared as the mesh spacing shrinks |

### In progress: the electron and the gauge field in four dimensions

Work after the article, not yet in it. The aim is the Dirac equation in Hestenes' form,
∇ψ Iσ3 − eAψ = mψγ0, on the 4D mesh with one time direction, with every piece on the cells where it
belongs. A working note with pictures is [hestenes_mesh.pdf](docs/lfunction/hestenes_mesh.pdf).

Placements that work (checked with `meshga`):

| Piece | Where it goes | Check |
|---|---|---|
| wave function ψ (an even multivector) | vertices, faces, 4-volumes | |
| ∇ψ, and the equation itself | edges, 3-volumes | |
| value on a cell | taken at the cell's centre, so a wave has a factor y per half step | ∇ψ becomes one product kψ, k = Σ (y_i − 1/y_i) γ_i |
| multiplying ψ on the right by a direction | moves each cell half a step along it | exact with centre values; commutes with ∇ |
| mass term | m ψ T, with T = γ0γ1γ2 the 3-volume of time and the spin plane (Hestenes' γ0 and Iσ3 combined) | the constraint is the plain mass relation, Σ σ_i (u_i − 2) = −m² |
| gauge field A | a turn on every edge, used in every step along that edge, in both sums | counts depend only on the flux (2D and 4D, field on all cells) |
| mass for a field on all cells | on vertices (a plain number) | plane with half flux: law for the counts and exact free energies at m = 0, 1, 2 |

Placements that fail: gauge turns in the interior sum only or the boundary sum only (counts change with
the choice of turns); right multiplication applied without moving the cell (no mass relation); a value
taken at a cell's corner (a leftover step factor on the mass).

Counts modulo primes for the free electron equation kψ = mψT (m = 1, primes 7 to 97): the count splits into
pieces according to which directions carry a square/non-square sign. The pieces with two, three and four
such directions follow exact rules (multiples of p, and counts on elliptic curves). Two pieces have no rule
yet: the plain massive 4D count, and one new piece of the same kind. In four dimensions with mass each prime
carries two numbers where the plane carries one, and we do not yet have a way to turn such L-functions into
physical values.

Next steps:

1. Add the gauge field to kψ = mψT. In Hestenes' equation the electromagnetic turn is a rotation of ψ in
   the spin plane, applied on the right. Start with a magnetic field along the spin axis, half a unit of
   flux per face.
2. Measure both numbers per prime for the massive 4D counts, with the field off and on. A guess to test:
   the two correspond to the two turns ψ admits on the right, the spin-plane rotation (electromagnetic) and
   the rotation by the volume element (which belongs to Hestenes' electroweak form).
3. Test the massive 4D L-values against cross-products of two mesh quantities (a loop and its change with
   mass). Earlier searches compared them with single quantities only.
4. Maxwell's equation on faces alone, with A on edges.

What has been tried, and how each attempt came out, is in
[TRIED.md](experiments/mesh_lfunction/TRIED.md).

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
