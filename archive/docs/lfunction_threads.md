# Earlier Threads of the L-Function Work

Two threads were set aside on 19 December 2026, when the table of L-functions took the geometry of a system
and its group as its axes. The text was moved here from the README with its wording unchanged. The scripts
stay in [experiments/mesh_lfunction](../../experiments/mesh_lfunction/), and the measurements stay in its notes.

| Thread | Why it was set aside |
|---|---|
| the L-function as the partition function of a gas, with s as an inverse temperature | It was worked out for the line only. In the table the transitions of a system lie along the parameter of its family, and s gives values. |
| counts for Feynman diagrams, and equations with one time direction | They came before the table, and none of their pieces has a card. |

## The Line, by Hand

The script is [line_gas.py](../../experiments/mesh_lfunction/line_gas.py). The wire's equation
V(k+1) = 3V(k) − V(k−1) keeps Q = a² − 3ab + b² for neighbouring values a, b.

| On the mesh | In the gas |
|---|---|
| a whole-number solution that crosses zero, such as …, −1, 2, 7, 19, … (shifts counted once) | a state |
| its Q (here 11) | energy = log Q |
| the solutions of x + 1/x = 3 modulo p | the kinds of particle at p |
| s | inverse temperature |
| Σ over states of 1/Q^s = ζ(s) L(s) | partition function |

```
p = 11:  x = 5, 9     two kinds of particle, energy log 11      states with Q = 11: 2     Q = 121: 3
p = 7:   none         one kind, energy 2 log 7                  states with Q = 7:  0     Q = 49:  1
p = 5:   x = 4        one kind, energy log 5                    states with Q = 5:  1     Q = 25:  1
```

The number of states with energy up to E is 0.4304 e^E. A direct count gives 431 states with Q up to 1000,
against 430.4. The sum is therefore finite for s > 1 and infinite at s = 1, so the gas has a hottest temperature.
The constant 0.4304 is mass/√5, where the wire's mass is log 2.618 = 0.9624.


## A Two-Loop Count (13 December, Open)

A diagram with two loops, an electron loop with one photon across it,
was counted modulo primes with each line on the plain mass equation. Modulo p the count equals the diagram with
every line cut off at p steps. Cut into slices at a fixed photon wave, the count along an axis follows one rule
for the whole family, with four numbers per prime, and the three equations have exact solutions in fractions.
The details are in [NOTES.md](../../experiments/mesh_lfunction/NOTES.md). The scripts are
[two_loop_count.py](../../experiments/mesh_lfunction/two_loop_count.py),
[one_line_counts.py](../../experiments/mesh_lfunction/one_line_counts.py),
[two_loop_split.py](../../experiments/mesh_lfunction/two_loop_split.py),
[two_loop_slices.py](../../experiments/mesh_lfunction/two_loop_slices.py),
[slice_family.py](../../experiments/mesh_lfunction/slice_family.py) and
[consistency.py](../../experiments/mesh_lfunction/consistency.py). An earlier attempt, which read QED as an Euler
product with the geometry inside s, was set aside the same day ([TRIED.md](../../experiments/mesh_lfunction/TRIED.md)).


## Rows Moved from the Table of 4D Results

| Model | Quantity | L-function → result | Compared against |
|---|---|---|---|
| one-loop bubble | loop value | no L-function yet; mesh sum approaches the standard value | [LoopTools](https://arxiv.org/abs/hep-ph/9807565) |
| field without mass, one time direction | closed loop of one line, real part | modular form g of level 12: (3/π²) L(g, 2) = 0.284035743 | direct integral, 24 digits |
| plain mass equation, m² = 1, one time direction | counts of solutions | four numbers per prime at good primes; factors at 2 and 5 not found, **no L-function yet** | counts over p³ |
| two-loop diagram from plain equations | counts of solutions | modulo p: the diagram cut off at p steps. Cut into slices at fixed photon wave: along an axis each slice is a plane curve plus a 3D part with four numbers per prime | two counting routes; slices add up to the whole |
