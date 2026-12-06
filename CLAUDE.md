# chipalgebra

Hardware derived from algebraic structures, with a proof at each step. See [README.md](README.md)
for what works today and [docs/paper](docs/paper/) for the design the code is working toward.

## How to respond

- Be concise. Show, don't tell: prefer a diagram, table or short example to paragraphs.
- Plain, educated explanations. Assume graduate-level mathematical physics; do not assume
  specialist hardware or ML jargon without a one-line definition.
- Offer new ideas and disagree when warranted; nothing here is dogma.
- Plan systematically when a task has many variables: list them, show how they depend on
  each other, then narrow.
- Report only measured numbers as results. Label estimates as estimates.

## Commands

```sh
pip install -e ".[dev]"                                        # setup (Python 3.10+)
pytest                                                         # tests
chipalgebra build specs/gf256.calg --prove                     # core from a spec
PYTHONPATH=src python3 experiments/multiplication_counts.py    # multiplication schemes
PYTHONPATH=src python3 experiments/scheme_hardware.py --synth  # Verilog, simulation, sizes
python3 experiments/learning_cell/run.py --plot                # learning-cell simulation (~3 min)
```

## Mesh and L-function article

`docs/lfunction/lfunction.tex` is an article with one story: a mesh and its dual, and the
geometric-algebra derivative written on them (after `~/Documents/resuem/dsta`), read three ways.
Waves: the constraint, and the L-function from counting its solutions modulo primes. Paths: sums
over mesh paths, which is where Feynman diagrams come from. Checks: codes for quantum information,
not codes for storage. Arithmetic modulo p runs through all three. Keep material off that story
out of it; the loop-product section was cut, and `docs/lfunction/earlier/lfunction-with-loops.tex`
has it. Build with
`make` in that folder. Scripts and working notes are in `experiments/mesh_lfunction`. Write it as
a straightforward article, one idea at a time, each term defined where it first appears; state
results plainly without test-reporting ("agrees to 25 digits"), state only verified results, and
say what is open.

## Droid chip

[docs/DROID.md](docs/DROID.md) is the plan and results for the learning-cell chip: on-the-fly
learning with local rules, no GPU, growth and periodic renewal, aimed at Tiny Tapeout. Do not
force a tie to Clifford algebra; the workload picks the algebra.

Hardware checks need the OSS CAD Suite on `PATH` (Yosys, Icarus, Verilator, SymbiYosys, Bitwuzla).

## Paper

`docs/paper/chipalgebra.tex` describes the ideal design, not the current code. No status,
timeouts or "not yet" in it. Say "basis k-vector", never "blade".
