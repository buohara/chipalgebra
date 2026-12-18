# Archive: hardware from algebras, whole-number rotors, learning-cell chip

Earlier work, kept as it was. This folder has the layout the repository root had, so paths below are relative to
this folder. The rules were moved here unchanged from the repository's main CLAUDE.md on 18 December 2026.

## Commands

```sh
pip install -e ".[dev]"                                        # setup (Python 3.10+)
chipalgebra build specs/gf256.calg --prove                     # core from a spec
PYTHONPATH=src python3 experiments/multiplication_counts.py    # multiplication schemes
PYTHONPATH=src python3 experiments/scheme_hardware.py --synth  # Verilog, simulation, sizes
python3 experiments/learning_cell/run.py --plot                # learning-cell simulation (~3 min)
```

The tests were removed with the CI job; they are in the git history under tag `v0.4`.

## Droid chip

[docs/DROID.md](docs/DROID.md) is the plan and results for the learning-cell chip: on-the-fly
learning with local rules, no GPU, growth and periodic renewal, aimed at Tiny Tapeout. Do not
force a tie to Clifford algebra; the workload picks the algebra.

Hardware checks need the OSS CAD Suite on `PATH` (Yosys, Icarus, Verilator, SymbiYosys, Bitwuzla).

## Paper

`docs/paper/chipalgebra.tex` describes the ideal design, not the current code. No status,
timeouts or "not yet" in it. Say "basis k-vector", never "blade".
