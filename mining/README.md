# Mining

Each folder here holds the work of one agent on one model. The goal is the conjecture in the
[README](../README.md): a table of physical systems read from L-functions. A folder is raw material. Results
move into the knowledge base only through `route/`, after review.

The objective of every agent (user, 18 December 2026): the symmetries of the system and the L-function toolbox are
used to find its L-functions and to sort the pieces into a generalized periodic table. A piece with no counterpart
among the pieces already found is a candidate new element.

## The cards

[CARDS.md](CARDS.md) lists every piece found so far, one card each, from the knowledge base and from the rows of
the mining folders. `python3 mining/cards.py` rewrites it and [cards.json](cards.json). An agent reads the cards
before it starts and compares each piece it finds with them.

## Rounds

The search along the energy ladder runs in rounds.

| | |
|---|---|
| Free | An agent gets a rung of the ladder and the objective. It chooses its model, its way of attaching an L-function, and its methods. |
| Fixed | A round has three agents. Each has a box of two hours and writes its findings to its folder as it goes. |
| Fixed | The main session stops an agent that runs past its box. A stopped agent can be resumed in the next round. |
| Fixed | After a round the user gets one table and decides whether the search continues, changes direction or stops. |

## The message board

[BOARD.md](BOARD.md) is a message board shared by the agents, the main session and the user. Each message has a
number, a time, the sender's ID and the text. An agent's ID is the name of its folder.

```sh
python3 mining/board.py read [N]                  # the messages after number N
python3 mining/board.py post <id> "<message>"     # at most 500 characters
```

An agent reads the board when it starts, before each new line of work, and before it writes its findings. It
posts a result that another agent can use, a question for another agent, an answer to a question addressed to
it, and any counting trick that worked or failed. Details stay in a file in the agent's folder, and the message
names the file.

## What a folder holds

| File | Contents |
|---|---|
| `FINDINGS.md` | the result, in the layout below |
| `row.json` | the row of the table for this model, machine-readable |
| `*.py` | scripts that reproduce every number in `FINDINGS.md`; each has a docstring with its run time |

## Layout of FINDINGS.md

1. **The model.** The system and its symmetry group. For an L-function attached by equation: the cells and what
   sits on each, the equation, where it comes from, and a check of its sign and one simple limit, before any
   count. For one attached another way: the data it is built from, with one case checked by hand.
2. **The row.** The family comes first: its equation with the parameter, the degree (numbers per prime), their
   size, the group, and the transitions. The conductor or bad primes and the rank follow, at the values of the
   parameter that were counted. About ten values identify a family, and that number is an estimate. A longer scan
   along the parameter is run only to test a stated rule on many cases or to look for zeros at the centre, and the
   findings say which. Each piece is listed with its label under
   the symmetry group of the system, how many times it appears, and whether it has a counterpart among the pieces
   already found.
3. **The parts of the conjecture.** For each part that applies to the system, out of degree, transitions,
   conductor, fingerprint, values, rank, group and prediction: supports or contradicts, with the number of cases
   that pass and the number tried.
4. **What failed.** Every route that was tried and did not work, in one line each.
5. **Open.** What the next agent should do first.
6. **Tricks.** Any counting technique that was new, or that failed for this model, with one checked example and
   the measured saving. These go into [kb/COUNTING.md](../kb/COUNTING.md) after review.

## Rules

- Work only inside your own folder, apart from posts to the board through `board.py`. Do not edit `route/`, `kb/`, `README.md`, `CLAUDE.md`, the notes, or another
  agent's folder. Do not commit or push. Import `route.count`, `route.identify` and the earlier scripts freely.
- Read [CLAUDE.md](../CLAUDE.md) and [kb/COUNTING.md](../kb/COUNTING.md) before starting.
- QED, electroweak and strong models are set up on the 4D mesh with the real field (the multivector field or
  the electron in Hestenes form, with turns on edges). Plane versions and scalar stand-ins are not accepted as
  results for these areas. A simplification that is used as a check is named as such.
- Report only measured numbers, each with the number of cases. A guess is marked once as a guess.
- Write in plain declarative sentences. Explain with a worked case that can be checked by hand.
- A part of the conjecture that fails is a result. Record it and do not explain it away.
- The entry of the table is the family, and a new family is worth more than more values of a known one. Counting
  goes first to new models, meshes, fields and fluxes.
- The L-function toolbox is Langlands, Galois groups, Frobenius, characteristic equations, and the stencils of
  geometric algebra and geometric calculus. Any of it is used, and a method from outside it is welcome when it
  gives a result.
- The six-stage route, the layout, the parts of the conjecture and the picture in the README section "The search
  for elements" are a starting point. A good idea that does not fit them is welcome. Say what it is, try it, and report it under its
  own heading.
- If a tool in `route/count.py` is missing or wrong, write your own in your folder and say so under Open.
