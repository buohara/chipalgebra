# Codes from gauge fields on a small graph

A low-density parity-check code is built from a small base graph (J checks, K bits) by putting
a group element on every edge and taking the lift: J·|G| checks and K·|G| bits. The usual
choice is the cyclic group (quasi-cyclic codes, as in 5G and WiFi). Here the labels are a gauge
field, and the question is which group to use.

## Principles

1. **Only holonomy matters.** Labels on a spanning tree can be set to the identity (gauge fixing).
   A closed walk in the base lifts to a cycle exactly when the product of labels around it is
   the identity.
2. **A group's laws force cycles.** If every element of the group satisfies an identity, every
   walk shaped like that identity has trivial holonomy, whatever the labels. Abelian groups
   satisfy xy = yx, so walks with zero net winding always lift to cycles.
3. **The number of constraints depends on what the group can see.** An abelian group sees only
   a walk's net winding, so many walks share one constraint and short cycles are cheap to avoid.
   A generic non-abelian group sees every walk separately, and their number grows exponentially
   with length. The Heisenberg group sees net winding plus enclosed flux: few constraints, and
   commutator walks are no longer forced.
4. **The spectrum splits by charge.** The lifted graph's eigenvalues are those of the base
   twisted by each irreducible representation of the group (its Ihara zeta function factors
   into L-functions, one per representation). For the Heisenberg group mod m these are the
   torus twists plus magnetic (Hofstadter) operators at flux k/m.
5. **The group product is the address generator.** A decoder routes each message by g -> s·g.
   Cyclic: one adder. Heisenberg: three adders and one multiplier, all mod m.

## Measurements

Base graph: 3 checks × 6 bits, all joined (rate 1/2). Ramanujan bound on the second eigenvalue:
√2 + √5 = 3.650.

Forced cycles (`forced.py`): walk classes that lift to cycles under every labelling.

| Length | Walk classes | Forced, abelian | Forced, Heisenberg |
|---|---|---|---|
| 4 to 10 | 45 to 9,360 | 0 | 0 |
| 12 | 85,965 | 75 | 0 |
| 14 | 703,080 | 360 | 0 |

So every abelian lift of this graph, of any size, has girth at most 12 and at least 75
twelve-cycles per fibre.

Best labels found by a short hill-climb (`lifts.py`; one search per row, so these are upper
bounds on what each group can do):

| Group | Order | Bits | Girth | 12-cycles per fibre | Second eigenvalue |
|---|---|---|---|---|---|
| Z/1331 | 1331 | 7986 | 12 | 91 | 3.738 |
| Heis(11) | 1331 | 7986 | 12 | 55 | 3.608 |
| Z/729 | 729 | 4374 | 12 | 140 | 3.636 |
| Heis(9) | 729 | 4374 | 12 | 129 | 3.609 |
| Z/660 | 660 | 3960 | 12 | 160 | 3.636 |
| PSL(2,11) | 660 | 3960 | 10 | — | 3.553 |

Heis(11) has fewer twelve-cycles than any abelian lift can have, and its spectrum is inside the
Ramanujan bound. The generic non-abelian group PSL(2,11) does worse on girth at this size, as
principle 3 predicts.

## Next

1. Decoding: frame error rate against noise for Z/1331 and Heis(11) under belief propagation.
2. Labels chosen algebraically from the flux form rather than by search.
3. The length of the Heisenberg group's first forced walks (double commutators).
4. Quantum codes: lifted products need a non-abelian group; try the Heisenberg group.
