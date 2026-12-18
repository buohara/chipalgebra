# A learning cell for droids

A plan for a chip that lets a robot learn while it works, with no GPU in the loop, and the
first experiment toward it.

## Goal

Robots that speed up production of critical goods in the US, by adapting on the spot to each
new part instead of being retrained elsewhere. The first target is **coil winding**: wrapping
copper wire into the coils inside transformers and motors, where the pull on the wire must
stay steady and large units are still guided by hand.

The chip is one small **learning cell**. A droid's controller is many copies of it.

## The cell

```
            context from above                 surprise to above
                   │                                  ▲
                   ▼                                  │
 sensor ─► tokenize ─► predict ─► act ─► compare ─────┤
                          ▲                           │
                          └──── adjust weights ◄──────┘   (every step, local)
```

- **Output:** a weighted sum of its inputs.
- **Learning:** each weight moves by (the miss) × (the input it saw a moment ago). Nothing
  travels backward through a network, so no GPU is needed.
- **Slots:** a cell has a fixed number of weights. Each is attached to one input chosen from a
  larger pool of candidates.

This is the predict, compare, adjust loop of a JEPA model at its smallest scale.

## The hierarchy

```
 slow, abstract     cell       plans
                   ╱    ╲
                cell    cell   coordinates
                 │        │
 fast, concrete motor   motor  reflexes
```

Surprise travels up and context travels down, so links between cells stay narrow.

## Housekeeping

Learning runs every step. Housekeeping runs periodically, every few turns of the coil.

| Action | Trigger | Effect |
|---|---|---|
| Renewal | A slot carries under an eighth of the average load | Reattach it to a fresh input, weight zero |
| Unlock | Surprise has stopped falling and work is in tolerance | Allow more speed |
| Growth | Surprise has stopped falling and speed is fully unlocked | Switch on another cell |
| Stiffening | Surprise has stopped falling and nothing is left to grow | Halve the learning rate |
| Loosening | Surprise doubles | Restore the learning rate |

## Experiment: holding tension on a simulated winder

Code: [experiments/learning_cell](../experiments/learning_cell/).

```
 feed spool ──► wire (a spring) ──► coil on a square former
     ▲                │                    │
   brake         tension sensor       angle sensor
```

The square former tugs the wire four times per turn. The coil thickens as it fills. After 18
coils the wire is changed for a stiffer one on a heavier spool with a higher target tension.

Every learner uses whole-number arithmetic as a chip would: 8-bit inputs, 12-bit sensors and
brake, 24-bit weights.

### Learners

| Learner | What it is |
|---|---|
| Conventional controller | Standard feedback on the tension miss, gains tuned for the first wire |
| One large cell | A mild reflex plus one cell attached to every candidate input |
| Tree, all on at once | Two pattern cells (16 slots each, over angle) scaled by a context cell (over speed and coil fill) |
| Tree, no renewal | The same with slots fixed where they first landed |
| Tree, grown | Starts as one pattern cell at quarter speed; housekeeping unlocks speed and adds cells |
| Bit-pattern cell | Long random bit strings and counters; additions only, no multiplier |

### Results

Measured; mean of three runs. Errors are RMS tension error as a percentage of the target.

| Learner | First coil | First wire | Second wire | Turns to recover | Multiplies per step | Weight bits |
|---|---|---|---|---|---|---|
| Conventional controller | 2.16 | 2.19 | 9.11 | never | 0 | 0 |
| One large cell | 2.06 | 0.67 | 0.58 | 7 | 582 | 7,056 |
| Tree, all on at once | 2.97 | 1.01 | 0.60 | 2 | 46 | 1,056 |
| Tree, no renewal | 3.01 | 2.64 | 2.99 | never | 46 | 1,056 |
| Tree, grown | 0.62 | 0.70 | 0.72 | 3 | 46 | 1,056 |
| Bit-pattern cell | 2.85 | 0.91 | 0.82 | 52 | 0 (1,024 adds) | 10,240 |

"Recover" means three turns in a row under 1% after the wire change. The conventional
controller retuned by hand for the second wire reaches 3.56%.

![Tension error per coil](../experiments/learning_cell/results.png)

### What it shows

- **Learning on the spot works.** The cells hold tension three times tighter than the tuned
  controller, and after the wire change they settle within a few turns at a sixth of the error
  of a hand-retuned one.
- **A small tree matches one large cell** with a seventh of the weight storage and a twelfth
  of the multiplications.
- **Renewal is what makes the small tree work.** Without it the cells stay attached to
  whatever inputs they started with. With it they find the signals that repeat four times per
  turn, which is the former's symmetry, without being told.
- **Growing gives a gentle start.** The grown tree's first coil has a fifth of the error of
  the tree switched on all at once, for 9% more winding time, and ends at the same level.
- **The bit-pattern cell learns with no multiplier** but adapts more slowly and needs the most
  memory.

### Rough edges

- In one run the tree switched on all at once briefly lost accuracy when renewal replaced an
  input it still needed (the bump near coil 16 in the figure).
- The grown tree's error creeps up slowly over the last coils on the second wire.
- The cell here learns its action directly from the tension miss. A cell that first predicts
  its sensor and then acts on the prediction is the next version.
- The candidate inputs (smooth periodic signals of angle; speed and fill) and the mild reflex
  under each learner were chosen by hand.
- Growth follows a fixed order of steps, each triggered by stalled surprise.

## Hardware ladder

```
 simulation ──► FPGA on a bench rig ──► FPGA on a small arm ──► Tiny Tapeout cell ──► many-cell chip
 (done here)    one motor, one spool,   a cell per joint,       one cell in silicon,   a whole droid
                one tension sensor      brain cells above       on the bench rig       controller
```

Chip Algebra's part: the cell is specified as an algebra (whole numbers with saturation, the
update law), the Verilog is derived from it, and the proofs show the hardware performs the
specified update for every input and that no weight can overflow.

## Next steps

1. Specify the pattern cell with renewal as an algebra and derive Verilog.
2. Synthesize it and count Tiny Tapeout tiles.
3. Make the cell predict its sensor before acting.
4. Cure the two rough edges in housekeeping.
5. Build the bench rig: one motor, one spool, one tension sensor, one FPGA.

## Reproduce

```sh
python3 experiments/learning_cell/run.py --plot    # about three minutes; needs matplotlib for the figure
python3 experiments/learning_cell/run.py --tune    # re-derive the conventional controller's gains
pytest tests/test_learning_cell.py
```
