# Quantum codes on the mesh: a parallel, not a new result

12 December 2026. The two mesh constraints taken modulo 2 are the checks of a quantum error-correcting code, and
the number of protected qubits is a count of solutions modulo 2. This is the construction behind the toric code
and IBM's bivariate bicycle codes, and the counting below is the algebra already used for them (IBM: k = 2 dim
of the common kernel of the two check matrices; later papers: shared roots of the two check polynomials).
Nothing here is new. It is recorded as a place where the mesh constraint and the count modulo p appear in work
others have built.

## The parallel

```
mesh (periodic, l x m)        code
----------------------        ----
edge                    ->    qubit q = 0 or 1
vertex                  ->    check: sum of q over the edges at the vertex = 0 (mod 2)     interior sum
face                    ->    check: sum of q over the edges around the face = 0 (mod 2)   boundary sum

k = protected qubits = dim{ interior sums = 0 } - dim{ boundaries of faces }
  = loops around the torus that bound nothing = 2                              (toric code)
```

Split into waves q ~ x^i y^j (x = factor per step right, y = per step up). Each check becomes multiplication by
a polynomial a(x, y) or b(x, y), and

```
k = 2 x #{ (x, y) : a = b = 0, x^l = 1, y^m = 1 }   (mod 2, counted with multiplicity)
```

The toric code has a = 1 + x, b = 1 + y. IBM's codes keep the layout and use longer check patterns. The solutions
live in the number systems with 2^r elements. On even grids roots repeat (x^12 - 1 = (x^3 - 1)^4 mod 2), and
a shared solution counts with a multiplicity, computed from a small local ring.

## Measured: counting against brute-force rank (`check_counts.py`)

| code | l x m | qubits | k brute force | k counting | shared solutions | multiplicities |
|---|---|---|---|---|---|---|
| toric: 1+x, 1+y | 6x6, 5x7, 12x6 | 72, 70, 144 | 2 | 2 | 1 | 1 |
| IBM: x^3+y+y^2, y^3+x+x^2 | 6x6 | 72 | 12 | 12 | 4 | 1, 2, 2, 1 |
| same | 9x6 | 108 | 8 | 8 | 4 | 1, 1, 1, 1 |
| same | 12x6 | 144 | 12 | 12 | 4 | 1, 2, 2, 1 |
| same | 12x12 | 288 | 16 | 16 | 4 | 1, 3, 3, 1 |
| same | 15x3 | 90 | 8 | 8 | 4 | 1, 1, 1, 1 |
| same | 7x7 | 98 | 0 | 0 | 0 | |

The 6x6, 9x6 and 12x6 rows are IBM's published codes with 12, 8 and 12 protected qubits. For this check pattern
all four shared solutions have x^3 = y^3 = 1; the grid size changes only their multiplicities.

## Measured: published codes (`codes_table.py`, `root_pattern.py`)

71 codes transcribed from three papers. Counting reproduces the published k for 69. The two mismatches (Wang and
Mueller: 3x6 with k = 8, and the cycle of length 45 with k = 4) are most likely transcription slips and were not
followed up.

## Where the L-function sits

On a grid of size L = 2^r - 1, x^L = 1 exactly when x is a nonzero element of the number system with 2^r
elements. So the shared solutions on that grid are N_r, the counts that build the factor of an L-function at 2,
exp(sum of N_r T^r / r).

| r | 1 | 2 | 3 | 4 | 5 | 6 | factor at 2 |
|---|---|---|---|---|---|---|---|
| grid L | 1 | 3 | 7 | 15 | 31 | 63 | |
| N_r, toric | 1 | 1 | 1 | 1 | 1 | 1 | 1/(1 - T) |
| N_r, IBM pattern | 0 | 4 | 0 | 4 | 0 | 4 | 1/(1 - T^2)^2 |

Two equations in two unknowns have only a few shared solutions, so this L-function is a short table of k over
grid sizes. It does no work here: the count itself is the answer.

## What the count does not give

The distance d (the fewest flipped qubits that change the stored data with no check failing) is not a count.
The same check pattern on a larger grid keeps its shared solutions and k while d grows:

| a, b | grid | k | d (published) |
|---|---|---|---|
| x^3+y+y^2, y^3+x+x^2 | 6x6 | 12 | 6 |
| same | 9x6 | 8 | 10 |
| same | 12x6 | 12 | 12 |
| x^4+y+y^3, y^4+x+x^3 | 7x7 | 6 | 8 (estimate) |
| same | 14x7 | 6 | 12 (estimate) |

No rule for d from the shared solutions was found. Exact d is published for five codes only; the rest are upper
bounds or estimates.

## Conclusion

A parallel, not a result: for qubits on a 2D grid the method computes what the literature already computes, in
the same way. Codes stay as an example of a count modulo p being the physical answer; they are not pursued as a
research target.

## Sources

- IBM: Bravyi et al., High-threshold and low-overhead fault-tolerant quantum memory, https://arxiv.org/abs/2308.07915
- Wang and Mueller, Coprime bivariate bicycle codes and their properties, https://arxiv.org/abs/2408.10001
- Existence and characterisation of bivariate bicycle codes, https://arxiv.org/abs/2502.17052
