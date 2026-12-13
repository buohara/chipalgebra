# chipalgebra

Hardware derived from algebraic structures, with a proof at each step. See [README.md](README.md)
for what works today and [docs/paper](docs/paper/) for the design the code is working toward.

## How to respond

- Short replies in plain language: a few sentences or one small table, main point first. Long,
  dense replies kill the flow of a session (user, 2026-12-06).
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

Two drafts. `docs/lfunction/lfunction.tex` is the first draft; leave it as it is. The second
draft is a separate file, `docs/lfunction/lfunction2.tex` (builds `lfunction2.pdf`), written from
scratch with fresh eyes. Scripts and working notes are in `experiments/mesh_lfunction` (`NOTES.md`
has the measured results). Build with `make` in `docs/lfunction`; `make check2` runs the second
draft's checks.

**Form.** Do not write the second draft as a journal paper with standard sections and formats.
It should read like an article about cool new ideas: one idea at a time, pictures first, each
term defined where it first appears. (Read as: no abstract, plan table, status tables or
open-questions section as scaffolding; the ideas set the order.)

It still needs a warm-up before the machinery: what a field and a free particle are, why a mesh,
and the point of the article. The point, in the user's words (2026-12-05): "quantities of
interest in physics can be modeled on meshes, and if we combine ideas from geometry and number
theory, we can count and compute exact quantities - for example Feynman diagrams and quantum
codes." Do not use a physics term (field, free, free energy) before it has been introduced.

**Theme, to be kept in view at all times** (the user's statement, 2026-12-05): "When studying
meshes in some space (with GA/GC), forms defined on it must obey algebraic constraints. The space
it's embedded in implies a pseudoscalar and dual mesh and second constraint. So these constraints
can be used to help us compute. With Langlands and number theory about primes, we can work out L
functions and compute interesting things under these constraints." The article "should start with
simple versions of these concepts, then slowly develop them until at the end, we do some cool and
original advanced computations, hopefully in better ways than what exists in the literature."

The constraint is "generalized flux conservation" (user, 2026-12-05): the signed sum over the
boundary of a cell, balanced against the value on the cell. Present it that way.

So every stage walks the same chain (constraint on the mesh; pseudoscalar, dual mesh, second
constraint; one whole-number equation; count modulo primes; L-function; the computed quantity),
starting on a line where everything is done by hand. Do not throw punchy lines or pile up new
terms and unfamiliar mathematics; no boxed slogans. Follow each idea with a small worked
computation, with actual numbers, attached to real physics or applied mathematics
(`experiments/mesh_lfunction/worked_examples.py` recomputes them).

**Story, in this order.**

1. The mesh and its dual: boundary and coboundary, and the sums and constraints they imply on
   the primal and dual meshes. The derivative is the geometric-algebra one, after
   `~/Documents/resuem/dsta`.
2. The L-functions those constraints generate, from counting solutions modulo primes.
3. Feynman diagrams on the mesh.
4. Each of these worked for free fields, then gauge fields, then the electroweak (non-abelian)
   case.

Quantum codes were removed from the article and the repository (user, 2026-12-12); they are not part of the
story.

**Principles, to be observed throughout** (the user's, 2026-12-05):

- *All mesh primitives are treated equally.* Vertices, edges, faces, volumes and their duals
  stand on the same footing everywhere: in the fields, the sums, the diagrams and the checks. A
  Feynman diagram is not only a path along edges.
- *Time is not special.* Evolution e^(iHt) is to be written with the geometric derivative and
  expanded as repeated steps 1 + iHt from an initial state, with no direction singled out as
  time.
- *Steps of prime size go with solutions modulo p.* A step of size p is tied to the solutions of
  the constraint modulo p, and arithmetic modulo p runs through every part: waves, paths,
  diagrams.

**Guesses to keep in mind and verify** (the user's, 2026-12-06):

1. The L-function generates even multivectors compatible with the mesh; probably needed to match
   electroweak Feynman diagram calculations (not reached yet).
2. Given a mesh constraint, "mod p" generalizes to "mod a prime multivector".
3. Mass lives on the dual mesh: as ds^2 = dt^2 - dx^2 on the mesh, E^2 = m^2 + p^2 on the dual (like
   mass-energy curving spacetime in GR). Mass changes the primal/dual constraint from the free one.

The second and third principles are the user's guesses, to be worked out; they are not yet
results. State only verified results, state them plainly without test-reporting ("agrees to 25
digits"), and say what is open.

**Wording** (the user's, 2026-12-06). Plain and subdued: concise, no jargon, no slogans or
marketing tone, no long formulas written out where a short one makes the point. In the article say
"volume element" for the pseudoscalar, and "interior" and "boundary" for the two sums (not
"coboundary", "up" or "down"). Every term from a specialist field (electrical, physics, number
theory, quantum) gets a common-sense explanation where it first appears ("how easily it leaks",
not "conductance"), or is left out. No academic pretense: say "a trick of Fermat's", not "a theorem of Fermat".

## Droid chip

[docs/DROID.md](docs/DROID.md) is the plan and results for the learning-cell chip: on-the-fly
learning with local rules, no GPU, growth and periodic renewal, aimed at Tiny Tapeout. Do not
force a tie to Clifford algebra; the workload picks the algebra.

Hardware checks need the OSS CAD Suite on `PATH` (Yosys, Icarus, Verilator, SymbiYosys, Bitwuzla).

## Paper

`docs/paper/chipalgebra.tex` describes the ideal design, not the current code. No status,
timeouts or "not yet" in it. Say "basis k-vector", never "blade".
