# lfunctions

L-functions of physical systems. The goal, in the user's words (2026-12-18): "use numerical exploration of
physical systems to find and classify L functions to assist with material research." Claude does most of the
work and the user steers. [README.md](README.md) has the background and the results so far.

## The guiding conjecture

The user's picture (2026-12-18): "I've always imagined a new, expanded periodic table of elements. Like, periodic
table meets standard model from L function phase diagrams." The conjecture is that the L-functions of physical
systems form such a table, and that the phase diagram of each system is read from its L-functions. The
[README](README.md) lists the parts of the conjecture and the state of each.

The purpose, in the user's words (2026-12-18): "We have a known periodic table of elements and standard model
that's used for materials. If we expand into more exotic matter/energy regimes, can we discover new structures
useful for a general chemistry?" The exotic regimes here are plasmas, nuclear matter, the electroweak and strong
fields, and made-up theories on the 5D mesh. A row from one of them is compared with the rows of ordinary matter,
and anything without a counterpart there is recorded as a candidate new structure.

The search (user, 2026-12-18): "let's find L-functions for physical systems (I'm especially thinking nuclear in
4D, possibly 5D CGA), try to identify new 'elements'. I'm guessing symmetry breaking by energy level splits
regions. The normal periodic table is room temperature standard QM. Maybe really cold is like another region for
superconductors with a different periodic table. Then really high energies get into exotic things like plasmas
and gravity." [docs/SEARCH.md](docs/SEARCH.md) holds the working picture: the axes of the table, the pieces of L-functions
as candidate elements, three ways to attach an L-function to a model (by states, by equation, by value), the
energy scales as the places to look, the card for each piece, and the method.

The axes of the table are the geometry of a system and its group (agreed with the user, 2026-12-19). Every
regularity measured so far is geometric: the dimension of the mesh, odd or even, the special values, the group.
The energy ladder is the list of places to look for systems. A rung is a label of how a system is read, and one
equation can be read on several rungs.

The task (user, 2026-12-18): "find L function and s patterns with the toolbox of Frobenius, Galois, characteristic
equations, differential operator stencils from GA/GC, etc. along the energy ladder. Take a crack at gravity, 5D
CGA if they want." A pattern in s is a regularity along s as the rung changes: values at whole numbers, zeros at
the centre, the sign of the mirror symmetry, where the strip lies. Gravity and the 5D mesh are open to any agent
that wants them, and no setup is prescribed for either.

The objective (user, 2026-12-18): "the idea is to use system symmetries and the Langlands/Galois/Frobenius etc
toolbox to discover a generalized periodic table." An agent names the symmetry group of its system, and each piece
of an L-function is labelled by how it transforms under that group. A piece with no counterpart among the pieces
already found is a candidate new element.

The L-function toolbox (user, 2026-12-18) is the name for these tools taken together: Langlands, Galois groups,
Frobenius, characteristic equations, and the stencils of geometric algebra and geometric calculus. Agents use any
of it, and they are free to go outside it (user: "feel free to get creative if they find something good").

That picture is a starting point and not a set of rules (user, 2026-12-18: "don't get too strict. If agents come
up with good, clever ideas, let's be open to them"). An agent with a better attachment, card, ordering or model
says so, tries it, and reports it with the same care as any other result.

Every agent that works on a system serves this goal, and does three things for the system.

| Task | What is recorded |
|---|---|
| Fill the row | the family first: its equation with the parameter, the degree (numbers per prime) and their size, the group, and the transitions; then the conductor and the rank at the values of the parameter that were counted |
| Test the parts | for each part of the conjecture that applies to this system (degree, transitions, conductor, fingerprint, values, rank, group, prediction): whether the system supports it or contradicts it |
| Look for a prediction | a transition or a property read from the row before it is computed or measured directly, then checked |

The entry of the table is the family, which is the equation with its parameter (agreed with the user,
2026-12-18). The L-function at one value of the parameter depends on the arithmetic of that value. The square net
has conductor 15 at energy 5 and conductor 450,590,150,010 at energy 5.001, and the physics is the same at both.
An agent therefore counts at about ten values of the parameter, which is an estimate of what identifies a family,
and spends the rest of its counting on new models, meshes, fields and fluxes. A longer scan along the parameter
is run for one of two stated purposes: to test a rule on many cases, or to look for zeros at the centre.

A part that fails for a system is a result. It is recorded with the system and in `TRIED.md`, and it is not
explained away. A regularity counts as measured only with the number of cases that pass and the number tried.

## How to respond

- Short replies in plain language: a few sentences or one small table, main point first. Long,
  dense replies kill the flow of a session (user, 2026-12-06).
- Be concise. Show, don't tell: prefer a diagram, table or short example to paragraphs.
- Write proper declarative sentences, in replies and in the README alike. No slogans, no tagline openers,
  no imperatives (user, 2026-12-18).
- State results with confidence, in replies and in documents. The evidence (digits, cases passed of cases tried)
  is stated once beside the result. No apologetic or defensive wording around it, and open items are written as
  next targets (user, 2026-12-19). A failed check or a step that did not happen is still reported, plainly and
  once.
- Headings are in title case (user, 2026-12-19).
- Documents are written in formal language: complete sentences, no promotional phrases such as "the results are
  in". The README states the conjectures, the results and the exploration directions under those headings, and its
  example section is headed "Example" (user, 2026-12-19).
- Plain, educated explanations. Assume graduate-level mathematical physics; do not assume
  specialist jargon without a one-line definition.
- Explain with a worked case that can be checked by hand, not by pointing to papers.
- Offer new ideas and disagree when warranted; nothing here is dogma.
- Plan systematically when a task has many variables: list them, show how they depend on
  each other, then narrow.
- Report only measured numbers as results. Label estimates as estimates.

## The route for one system

| Stage | What happens |
|---|---|
| 1. Cells | The system's lattice is taken as vertices, edges, faces and volumes, from a dataset where one exists. |
| 2. Equation | The field and the operator are placed on the cells. Step factors turn this into one whole-number equation, with the energy or temperature as a parameter. |
| 3. Family | The equation is studied along the parameter, and the values where it degenerates are found. |
| 4. Frobenius | Solutions are counted modulo p. Each prime gives a characteristic equation, and the spread over primes gives the group. |
| 5. Identify | The numbers are looked up in the LMFDB. An unknown L-function is recorded as new. |
| 6. Read | Values at each s are compared with direct sums on the mesh: phases, free energies, exact solutions. |

The route is one way to attach an L-function to a system, by its equation. It is not required. An agent that
attaches one another way, for example from the energy levels and the number of states on each, reports its own
stages.

Roles (user, 2026-12-18). Geometric algebra is for stages 1 and 2: reasoning about vertices, edges, faces and
volumes, and where the parts of differential operators and fields attach, to deduce the equation. The Langlands
tools work on that equation: Galois groups, Frobenius, characteristic equations. Materials datasets are used
wherever they help. The results collect into a knowledge base, one entry per system.

Themes to name when proposing or reporting a step: GA, GC, primal/dual, Langlands, Fourier, Galois.

Three principles carry over from the article (the user's, 2026-12-05): all mesh cells are treated equally; time
is not special; steps of prime size go with solutions modulo p.

Before counting, state where each equation comes from and check its sign and one simple limit. Before building
in a new direction, check the literature and report one-line verdicts.

## Where things are

| Path | Contents |
|---|---|
| [route](route/) | the shared code, one module per stage: `nets` (1), `equation` (2), `family` (3), `frobenius` (4), `identify` (5), `read` (6); `systems` lists the systems by area, `kb` writes the entries, `report` writes the index pages |
| [kb/COUNTING.md](kb/COUNTING.md), [route/count.py](route/count.py) | the counting techniques (ways to count modulo primes without plain enumeration) and the code for them; agents read the first before they count |
| [mining](mining/) | one folder per agent and model: findings, the row of the table, scripts; `mining/README.md` holds the layout and the rules |
| [mining/CARDS.md](mining/CARDS.md), `mining/cards.py` | the cards: every piece of an L-function found so far, one row each, written by the script |
| [kb](kb/) | the knowledge base: `INDEX.md` by physics area, `LFUNCTIONS.md` by L-function, one JSON entry per system and per family; `README.md` describes an entry |
| [experiments/mesh_lfunction](experiments/mesh_lfunction/) | earlier scripts (`INDEX.md`), measured results (`NOTES.md`), what was tried and failed (`TRIED.md`) |
| [docs/SEARCH.md](docs/SEARCH.md), [docs/RESULTS.md](docs/RESULTS.md) | the plan of the search (the axes of the table, the cards, the directions, the mass gap) and the detailed tables of results; the README holds the short version of both |
| [docs/lfunction](docs/lfunction/) | the article and working notes; its own `CLAUDE.md` holds the article's rules |
| [archive](archive/) | earlier hardware, rotor and chip work, with its own `CLAUDE.md` |

Systems are classified by physics area (user, 2026-12-18): QED, electroweak, strong, nuclear, Ising models,
semiconductor, plasmas. QED, electroweak and strong are taken on the 4D mesh only: no plane stand-ins. Made-up
theories on the 5D mesh of the conformal algebra are also in scope, and so is gravity. The route handles two step factors so far;
on a mesh of n dimensions the equation is not a curve, and for the free field each prime gives n numbers
(`free_ladder.py`). A cell with more vertices raises that number: a plane curve of genus g gives 2g.
A new system is added in `route/systems.py` and the knowledge base is rebuilt. Entries are never edited by hand.
There are no unit tests. `python3 -m route check` recomputes every entry and reports what changed.

## Commands

```sh
pip install -r requirements.txt       # numpy, scipy, mpmath, sympy, cypari, psycopg2-binary, numba
python3 -m route fetch                # download the RCSR files into data/rcsr (not kept in git)
python3 -m route build                # run every system through the six stages and rewrite kb/ (about 3 minutes)
python3 -m route build --no-rcsr      # the built-in nets only (about 1 minute)
python3 -m route check                # rebuild in a scratch folder and report every entry that differs
make -C docs/lfunction                # build the article (needs lualatex)
```

## Datasets

| Dataset | Use |
|---|---|
| LMFDB | identifying L-functions and curves by label, through its public read-only database copy (`route/identify.py`); its web interface refuses automated requests; answers are cached in `kb/cache` |
| RCSR (`rcsr.net`) | crystal nets with their tilings: all four kinds of cell |
| JARVIS-WTB | hopping models of real materials |
| Materials Project, AFLOW and others (OPTIMADE) | structures, bands, densities of states |

## Git

The user pushes straight to `main`. Commit and push only when asked.
