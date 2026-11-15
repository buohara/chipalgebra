# chipalgebra

[![tests](https://github.com/buohara/chipalgebra/actions/workflows/tests.yml/badge.svg)](https://github.com/buohara/chipalgebra/actions/workflows/tests.yml)

Hardware from algebraic structures. You state an algebra — its elements, its operations and
the laws they obey — and the tool derives FPGA hardware for it, with a proof at each step that
the hardware has the algebra's properties.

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
