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

## Use

Requires Python 3.10+. Icarus Verilog and Verilator are optional but needed for the RTL checks.

```sh
PYTHONPATH=src python3 -m chipalgebra build specs/cga.calg
PYTHONPATH=src python3 -m chipalgebra build specs/ntt_12289.calg
```

(or `pip install -e .` and run `chipalgebra build ...`). Each build prints the result of every
check and writes:

```
build/<module>/
  rtl/         synthesizable Verilog; top module is <module>_top
  tb/          self-checking testbench
  quartus/     Stratix 10 project files (not yet validated in Quartus)
  report.json  every decision and check result
```

Clifford options: `--width` (coefficient bits, default 16), `--regs` (multivector registers,
default 4), `--mult-budget` (max parallel multipliers, default 8), `--lanes` (force it).

## Test

```sh
python3 -m pytest
```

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
docs/DESIGN.md
```
