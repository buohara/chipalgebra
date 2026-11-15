# chipalgebra

From an algebra specification to verified, synthesizable hardware.

You write down an algebra — sorts, operators, equations — in a small Maude-style language.
chipalgebra finds a fixed-width bit encoding for it, picks a storage layout and core
architecture for an FPGA target, emits Verilog, and checks each step against the one before.

Status: prototype. Two algebra families work end to end:

| Spec | Algebra | Generated core |
|---|---|---|
| [specs/ntt_12289.calg](specs/ntt_12289.calg) | length-1024 NTT over Z/12289 | in-place radix-2 NTT, 14-bit Barrett arithmetic, dual-port RAM + twiddle ROM |
| [specs/cga.calg](specs/cga.calg) | conformal geometric algebra Cl(4,1) | 32-blade multivector register file with parallel multiply-accumulate lanes |

The design, including what is and is not verified, is in [docs/DESIGN.md](docs/DESIGN.md).

## Setup

```sh
git clone <repository-url> chipalgebra
cd chipalgebra
python3 -m venv .venv && . .venv/bin/activate
pip install -e ".[dev]"
```

Python 3.10 or newer is required; the package itself has no Python dependencies, and `dev`
adds pytest.

The hardware checks need external tools. The simplest way to get all of them is the
[OSS CAD Suite](https://github.com/YosysHQ/oss-cad-suite-build/releases), a single
self-contained download (about 0.7 GB, 2.5 GB unpacked) that needs no root access:

```sh
mkdir -p ~/.local/opt && cd ~/.local/opt
curl -LO https://github.com/YosysHQ/oss-cad-suite-build/releases/download/2026-11-15/oss-cad-suite-linux-x64-20261115.tgz
tar -xzf oss-cad-suite-linux-x64-20261115.tgz
export PATH="$HOME/.local/opt/oss-cad-suite/bin:$PATH"    # add to your shell profile
```

| Tool | Used for | Needed |
|---|---|---|
| Icarus Verilog (`iverilog`, `vvp`) | simulating generated RTL against the circuit model | for RTL simulation; skipped if absent |
| Verilator | linting generated RTL | for RTL lint; skipped if absent |
| Yosys, SymbiYosys (`sby`), Z3 | proofs between layers | not used by the code yet (planned) |
| Quartus Prime Pro | synthesis for Stratix 10 | optional; project files are generated but untested |
| LuaLaTeX | building `docs/paper` | optional |

Icarus Verilog and Verilator from a distribution's packages also work
(`sudo apt install iverilog verilator` on Debian/Ubuntu; tested with Icarus 11 and 14,
Verilator 5.002 and 5.055).

Check the setup:

```sh
python3 -m pytest          # 33 tests; the end-to-end ones are skipped without the simulators
```

## Use

```sh
chipalgebra build specs/cga.calg
chipalgebra build specs/ntt_12289.calg
```

Without installing, `PYTHONPATH=src python3 -m chipalgebra build ...` does the same. Each build
prints the result of every check and writes:

```
build/<module>/
  rtl/         synthesizable Verilog; top module is <module>_top
  tb/          self-checking testbench
  quartus/     Stratix 10 project files (not yet validated in Quartus)
  report.json  every decision and check result
```

Clifford options: `--width` (coefficient bits, default 16), `--regs` (multivector registers,
default 4), `--mult-budget` (max parallel multipliers, default 8), `--lanes` (force it).

## Layout

```
specs/                    algebra specifications (.calg)
src/chipalgebra/
  spec.py                 parser
  model.py                sort checking, equation checking, checks between the algebraic and circuit models
  families/               per-algebra algebraic models, circuit models, architectures, generators
  rtl/                    hand-written parameterised Verilog library
  target.py               FPGA target descriptors and cost estimates
  pipeline.py, cli.py     the build driver
tests/
docs/DESIGN.md             design: layers, proof obligations, roadmap
docs/paper/               short writeup (LuaLaTeX; `make` in that directory)
```
