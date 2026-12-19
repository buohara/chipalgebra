# A field in an SU(2) background on the 4D mesh (electroweak)

Agent `su2-background`, 18 December 2026. Every number below is printed by a script in this folder; the list is
at the end. chi(n) is the square test of n modulo p (1, -1 or 0), q is the number of elements of the field, and
u_i = X_i + 1/X_i for the step factor X_i of direction i.

## 1. The model

**Cells and field (GA).** The 4D cubic mesh has 16 cells at each site: 1 vertex, 4 edges, 6 faces, 4 volumes and
1 four-cell, the basis k-vectors of the mesh algebra. The field is a multivector on all 16, and each part is a
doublet: an even multivector 1, i, j, k of an internal 3D algebra. A site carries 64 real parts.

**Background.** Every edge of direction a = 1, 2, 3 carries the rotor R_a = (1 + q_a)/sqrt 2, a quarter turn,
with q = i, j, k. Direction 4 carries no turn. The flux through the face ab is the commutator [R_a, R_b] = q_c, a
unit bivector. The rotor round a face has scalar part 1/2 (a turn of 120 degrees). The three turns generate a
group of 48 rotors.

**Equation (GC).** The mesh derivative of `ga.py` with turns is
D = sum_i wedge_i (X_i R_i - 1) + contract_i (1 - (X_i R_i)^-1), and the field equation is D^2 psi = mu psi.
The source is the mesh itself; no formula is imported. With s = u1 + u2 + u3, r = u1^2 + u2^2 + u3^2 and the
whole-number mass M (fourth direction with step weight 1/sqrt 2, as in the notes):

| Field | Equation | M |
|---|---|---|
| real field, block A (32 of the 64 parts) | (M - s - u4)^2 + r = 12 | sqrt2 (mu + 5) + 2 |
| real field, block B (the other 32) | (M - s - u4)^2 + r = 20 | sqrt2 (mu + 7) + 2 |
| vertex field alone (a simplification, used as a check) | (M - s - u4)^2 + r = 12 | sqrt2 (mu + 6) + 2 |

The flux sends the vertex part to the faces, so the vertex field alone is the diagonal part of D^2 and not a
block of it. Block A is the vertex equation with the mass shifted; block B is new. For a general turn angle t
the blocks are (lam + 6 -+ 2 sin^2 t - s cos t)^2 + sin^2 t |d|^2 = 0 or 16 sin^4 t, with d_a = X_a - 1/X_a. An
isotropic form (all four directions alike, Y_a = X_a / sqrt 2, v = 2Y + 1/Y) is
(2(M - u4) - v1 - v2 - v3)^2 + sum v_a^2 = 24 or 40.

**Checks before any count** (`equation.py`).

| Check | Result |
|---|---|
| limit t -> 0 | both blocks become (lam + 6 - s)^2 = 0: two copies of the free equation u1 + u2 + u3 + u4 = M |
| sign | at X = 1 block A reads (M - 8)^2 = 0; on unit step factors M = s + u4 +- 2 sqrt(sum sin^2 theta_a) <= 2 + 4 sqrt 3, so a large mass has no wave |
| blocks, exactly | modulo 10007 at 40 random waves the product (A)(B) applied to D^2 is zero; 32 parts obey A and 32 obey B |
| blocks, any angle | 6 angles, 5 waves each: the values of D^2 are the roots of A and B, four times each (error 3e-14) |

**A count by hand.** With rho = M - s - u4 the equation is the quadric u1^2 + u2^2 + u3^2 + rho^2 = c with u4
linear on it. The mirrors X_i -> 1/X_i split the count into sums
T[j][e](M) = sum over the quadric of chi(u1^2-4)..chi(uj^2-4) chi(u4^2-4)^e, and
N(M) = sum_j binom(3, j) (T[j][0] + T[j][1](M)). At p = 5, M = 8, block A:
N = (120 - 20) + 3(-40 + 11) + 3(24 - 8) + (-16 + 4) = 49, the count of the notes.

## 2. The row

**Degree.** The equation is a threefold. Its Euler number is -240 for block A and -256 for block B at general M
(by hand, inclusion and exclusion over plane sections; the formula of each of the 9 identified kinds of piece has
the same alternating count). The numbers at a prime all have size p^(3/2). They fall into pieces by the symmetry
group of the equation: four mirrors and the permutations of directions 1, 2, 3, a group of 96 elements.

Block A (c = 12). "Times" is the multiplicity in the count N(M).

| Piece | Where | Times | Numbers | Identified | Cases |
|---|---|---|---|---|---|
| 96.a | T[1][0] | 3 | 2, as p x (size sqrt p) | y^2 = (x^2-4)(x^2-12) | 428 of 428 primes below 3000 |
| 32.a (complex multiplication) | T[2][0] twice each, T[3][0] twice | 8 | 2, as p x | y^2 = x(x-4)(x-8), y^2 = x^3-6x^2+x | 428 of 428 |
| 48.a (24.a twisted by -1) | T[2][0] | 3 | 2, as p x | y^2 = x(x-4)(x-8)(x-12) | 428 of 428 |
| 96.4.a.b, weight 4 | T[3][0], the background alone | 1 | 2, not divisible by p | a_5, a_7, a_11, a_13 = 2, -12, -60, -42 | 428 of 428 |
| E_M | T[0][1] | 1 | 2, as p x | y^2 = ((x-M)^2-4)(x^2-48); 1872.d at M = 8 | 427 of 427 (M = 8), 426 of 426 (M = 3), 427 of 427 (M = 5) |
| C_M, genus 3, twisted by -3 | T[1][1] | 3 | 6, as p x | y^2 = -(t^4-30t^2+9)((M+4)t^2-12t+3M-24)((M+8)t^2-12t+3M-12); not in the LMFDB | 74 of 74 (M = 8), 73 of 73 (M = 3, 5), p < 400 |
| six numbers of T+ | T[2][1], even under the swap | 3 | 6, as p x | not identified; equation at 4 pairs (p, M) | fit on 3 sums, 4th reproduced: 4 of 4 good pairs |
| E0_M | T[3][1], symmetric part | 1 | 2, as p x | y^2 = -(x^2-8)((x-M)^2-4); 5152.e at M = 8 | 3665 of 3665 pairs (p, M) |
| T- | T[2][1], odd under the swap | 3 | at most 19 | new, not divisible by p | |
| T_sgn | T[3][1], sign part | 1 | at most 25 | new | |
| T_std | T[3][1], two-dimensional part | 2 | at most 22 | new | |

The identified numbers make 70 of the 240, the new ones at most 126, and terms of the form +-p^k (classes of
planes and of the quadric) the other 44, in the signed count of the Euler number. The formulas also hold over
fields of p^k elements: 150 of 150 values (block A), 80 of 80 (block B). M = 8, where most checks were made, is
itself a special value of block A (the end of the line of touching points); the pieces identified there do not
see it.

Block B (c = 20).

| Piece | Where | Times | Numbers | Identified | Cases |
|---|---|---|---|---|---|
| 40.a | T[1][0] | 3 | 2 | y^2 = (x^2-4)(x^2-20) | 427 of 427 |
| 48.a | T[2][0] twice each | 6 | 2 | y^2 = x(x-4)(x-16) | 427 of 427 |
| 240.d (15.a twisted by -1) | T[2][0] | 3 | 2 | y^2 = x(x-4)(x-16)(x-20) | 427 of 427 |
| 96.a | T[3][0] | 3 | 2 | y^2 = x(x-4)(x-12) | in the fit of W |
| 24.a (48.a twisted by -1) | T[3][0] | 5 | 2 | y^2 = x(x-4)(x-12)(x-16), y^2 = x^3-14x^2+x | in the fit of W |
| W, the background alone | T[3][0] | 1 | 4, not divisible by p | new: not in the LMFDB (searched by the factors at 7 and 11) | equation at p = 7..23; fixed by two sums, reproduces 9 of 9 further sums |
| E_M | T[0][1] | 1 | 2 | y^2 = ((x-M)^2-4)(x^2-80); 4400.c at M = 8 | 426 of 426, 425 of 425, 425 of 425 |
| six numbers of T+ | T[2][1] even | 3 | 6 | not identified | 6 of 6 good pairs (10 of 10 further sums) |
| E0_M | T[3][1] symmetric | 1 | 2 | y^2 = -(x^2-24)((x-M)^2-4); 5472.g at M = 8 | 3665 of 3665 |
| T[1][1] | | 3 | 6 and two classes, by Euler number | same construction as C_M; not checked against a curve | moments only |
| T-, T_sgn, T_std | | 3, 1, 2 | at most 19, 29, 24 | new | |

W at p = 7: x^4 + 350 x^2 + 7^6; at p = 11: x^4 + 32 x^3 + 1430 x^2 + 32 * 11^3 x + 11^6 (the others are in
`pieces.py`). The exact formulas, for example T+ = -chi(-3)(q+1) - q chi(-1) - q (six numbers) and
T_triv = -q chi(-1) - q a(E0_M), are in the docstrings of `pieces.py`, `plus.py` and `symmetry.py`.

**Conductor and bad primes.** The fixed pieces have levels 96, 32, 48, 24 (block A) and 40, 48, 240, 96, 24
(block B). For the pieces that move with M the bad primes above 3 are the primes at which M meets a special
value of that piece: E_M and E0_M, M = 0..12, both blocks, 52 of 52 curves; C_M at M = 8, 3, 5 (bad 5, 13; 5,
23, 47; 13, 19, 23, all among the predicted primes), 3 of 3; the fit of T+ fails at 4 pairs (p, M), all predicted bad. A piece sees only some of
the special values: T+ at M = 8 is good at 13, which is bad for E_M.

**Special values (the strip).** A singular point has X4 = +-1, k space step factors at +-1 and the others at
u = rho with rho^2 = (c - 4k)/(4 - k). The list was compared with a search for singular points over all M
modulo p = 5..23: every singular M found is in the list at 7 of 7 primes for each block.

| Block | Special values of M (and their negatives) | Transitions |
|---|---|---|
| A | 0, 4, 8; 2 sqrt2 +- 2, 2 sqrt2 +- 6; 2 sqrt6, 2 sqrt6 +- 4; 4 sqrt3 +- 2 | all: every point has unit step factors. Band edge 2 + 4 sqrt3 = 8.928; 16 standing double points at every M, where the two values of the doublet touch |
| B | 2 sqrt2 + {0, +-4, +-8}; 2 sqrt6 +- 2, 2 sqrt6 +- 6; 4 sqrt3, 4 sqrt3 +- 4; 4 sqrt5 +- 2 | only 2 sqrt2 + {0, +-4, +-8}. The others have a step factor off the unit circle (u = rho > 2) and enter the bad primes only. Band edge 8 + 2 sqrt2 = 10.828 |

Along the strip the pieces E_M and E0_M change with M; conductor and order of vanishing for M = 0..12 are in
`row.json`. The second moments of T[2][1] and T[3][1] at each whole M = 1..12 lie between 1.7 and 2.2 and
between 4.9 and 6.7; at M = 0 they are 3.6 and 11.0 (A), 3.8 and 10.3 (B): the extra symmetry X -> -X at M = 0
splits each new piece in two.

**Group.**

| Piece | Moments 2, 4, 6 measured | Group |
|---|---|---|
| 96.4.a.b, 428 primes | 0.97, 1.90, 4.79 | SU(2) (1, 2, 5) |
| 32.a | 0.95, 2.80, 9.21 | complex multiplication (1, 3, 10) |
| 96.a, 40.a, E_8, E0_8 | 0.97 to 0.99, 1.87 to 1.99, 4.5 to 5.1 | SU(2) |
| W, 427 primes | 0.93, 2.63, 11.2 | nearest USp(4) (1, 3, 14); not converged |
| T[1][1] over all M, 191 primes above 1500 | 0.992, 2.944, 14.49 (A); 1.002, 3.010, 15.07 (B) | full symplectic on six or more numbers (1, 3, 15) |
| T[2][1] over all M | 1.987, 11.89, 119.6 (A); 1.992, 11.94, 119.4 (B) | two independent full pieces (2, 12, 120) |
| T[3][1] over all M | 5.949, 106.0, 3147 (A); 5.980, 105.8, 3088 (B) | one curve and two full pieces, one of them twice (6, 107, 3155) |
| T+, T-, T_sgn, T_std apart, 8 primes 149..499 | second 0.93 to 1.03, fourth 2.4 to 3.3 | each one piece; mean products of two parts at most 0.025 in size |
| T_triv apart | 0.99, 1.94, 4.74 (A); 1.00, 2.00, 5.03 (B) | SU(2) |

The gauge group SU(2) does not appear as the group of any piece. The SU(2) seen is that of every curve without
complex multiplication, the free field included. What the background contributes is the finite group of its
turns: the 48 rotors act on the mesh as the 24 rotations of the cube, and with the mirrors they give the group
of 96 elements whose representations index the pieces and fix the multiplicities (3, 3, 1 and 1, 1, 2). The new
pieces have the largest group their size allows. In the isotropic form the field of the turns' scalar part,
Q(sqrt 2), appears as the twist by chi(2) on the curves and the form that carry an odd number of marked
directions: T[1][0], T[2][0] and T[3][0] of block A each hold with the twist at 237 of 237 primes.

**Rank.** L(96.4.a.b, s) vanishes at its centre s = 2 to order 1 (sign -1; L'(2) = 1.7580921). 1872.d has order
1 and 4400.c order 2. Along M = 0..12 the order of E_M is 0, 2, 1, 1, 1, 1, 1, 2, 1, 1, 1, 0, 2 (A) and
1, 1, 1, 2, 2, 1, 1, 1, 2, 1, 1, 1, 1 (B). Waves with fraction step factors (numerator and denominator up to 6)
exist in block A at M = 0, 4, 8 only, all with X_a = +-1 (by hand: real step factors force r >= 12, so rho = 0),
and in block B at no M.

## 3. The parts of the conjecture

| Part | Verdict | Cases |
|---|---|---|
| degree | Contradicts "the degree is the dimension of the mesh"; supports "gauge turns raise it". | Euler number -240 and -256, against 15 in size for the free field. The background alone gives 2 numbers of full weight (A) and 4 (B). At most 126 (A) and 134 (B) new numbers are not identified. |
| transitions | Supports, with one condition: the singular point must have unit step factors. | Block A: band edge from the list = direct diagonalisation, 1 of 1. Block B: the largest special value is not a band edge, 0 of 1; with the condition, 1 of 1. |
| conductor | Supports, piece by piece. | 52 of 52 curves; 3 of 3 genus-3 cases; 4 of 4 failed fits at predicted pairs. Each piece sees a subset of the special values. |
| fingerprint | Supports weakly: classes recur, shared exact quantities were not tested. | 5 of the 11 identified classes occur in other systems: 15.a, 24.a, 48.a, 96.a in the knowledge base, 40.a in crystals-3d (bcu). |
| values | Does not bear. | One test: the mean of 1/omega of the free field in three directions against L(f,1), L'(f,2), L(f,3) and the norm of f = 96.4.a.b: 0 relations of 1014 tried. |
| rank | Contradicts the plain form in 4D. | A zero of a piece and a fraction wave of the 4D equation go together at 3 of 13 M in block A (M = 4, 8 both, M = 11 neither) and at 0 of 13 in block B. The zeros belong to curves that are pieces, and their points are not waves. |
| group | Contradicts "the gauge group appears in the group of the L-function"; supports "the group reflects the symmetry of the system" in the form of the split into pieces. | Second moments 2 and 6 = sums of squares of multiplicities, at 2 of 2 blocks and 24 of 24 whole M = 1..12; no group tied to the gauge SU(2) among the 14 pieces measured. |
| prediction | Supports, small cases. | Band edge of block A, mu = -(5 - 2 sqrt6) = -0.101021: read from the list, then found on a grid of 48^3 waves. The rank 9 of T+ from Euler numbers, before the fit found 6 + 2 + 1: 1 of 1. Bad primes of E0_M from its special values: 26 of 26 curves, of which 6 were seen before the rule was stated. One prediction failed (block B band edge, above). |

## 4. What failed

- `count.convolve` on the signed pieces: it refuses above q about 46000 (its bound uses absolute values).
- A fit of T[3][0] of block A as four numbers of full weight: c = 12 is degenerate, the piece is 2 numbers and classes.
- Euler factors of T-, T_sgn, T_std: ranks 19 to 29 need ten or more power sums; fields reach p^6 at most.
- A fit of T+ as eight mirrored numbers: 0 of 4 at p = 7. It is six numbers and the two classes chi(-1), chi(-3).
- The six numbers of T+ as those of the genus-3 curve C_M, with any sign or the twist by -3: no, at 7 primes and all M.
- LMFDB search for W and for C_8 twisted by -3: nothing found.
- The value test of part 3: 0 of 1014.
- The band edge of block B read as the largest special value: -(7 - 2 sqrt10) = -0.675 against -0.757 found.
- Isotropic T[2][0] without a twist: 176 of 237 primes. The twist by chi(2) on one of its curves is needed.
- PARI's point count for the genus-3 curve at p up to 3000: about 1.5 s a prime, so the check stops at p < 400.
- The first split by symmetry counted conjugate pairs wrongly; the parts were not whole numbers, which showed it.

## 5. Open

1. The numbers of T-, T_sgn and T_std at a prime. T- has a route of cost q^2 for one M (as `plus.py`, with one
   more square test), but 19 numbers are out of reach of power sums. A further split is the first thing to try:
   at M = 0 the second moments double, so each part splits again under X -> -X.
2. The curve behind the six numbers of T+ (ten equations at pairs (p, M) are printed by `plus.py`), and whether
   T[1][1] of block B is a genus-3 curve like C_M.
3. W of block B: four numbers of weight 3 from the background alone, not in the LMFDB. Its bad primes are not
   determined (5 divides c).
4. The isotropic block A at M = 0 has T[3][1] = chi(-1) p^2 + (size p^(3/2)); the term p^2 is not explained.
5. Values: a direct sum for this background (its own Green function), against L(96.4.a.b) and W.
6. `route/count.py`: `convolve` should bound signed pieces by their true totals; a tool for the joint
   distribution of a sum and a sum of squares is missing (`su2count.pieces` does it); `euler_factor` has no
   option for added classes +-1 (needed for T+); there is no tool for counts twisted by a permutation
   (`symmetry.py`); `Field.add` and `Field.sub` are slow inside loops.

## 6. Tricks

| Trick | Checked example | Saving |
|---|---|---|
| Quadric with a linear form: the mirror sums by one transform of length q for each b, all M at once (`su2count.py`) | equal to `torus_count` at 12 of 12 cases (p = 5, 7, 11) and to the notes at 9 of 9 primes | q^2 log q for q^4: p near 3000 in 0.5 s |
| Rows for b, b^p, b^(p^2).. are one row reordered | the eight sums equal enumeration over the quadric for q = 25, 49, 27 | k times, over a field of p^k elements |
| Counts twisted by a permutation: conjugate pairs for a swap, irreducible cubics for a 3-cycle (`symmetry.py`) | parts are whole numbers at 25 primes; T_triv formula 3665 of 3665 | the parts of one representation, without building the field of p^2 or p^3 elements |
| Sum first over a symmetric function that enters one square test (`symmetry.py`, `plus.py`) | T+ equal to the split at 97 of 97 pairs (p, M), both blocks | q^2 for q^3: fields to 5^6, 7^5, 17^4 in 5 minutes |
| The trace of a permutation is the Euler number of its fixed set | ranks 3 and 9, then 2 + 1 and 6 + 2 + 1 found | the rank of each part before any count |
| Warning: a mirrored fit with classes left in fails silently | T+ at p = 7: degree 8 fails, degree 6 with chi(-1), chi(-3) removed passes 2 of 2 | try A + B(-1)^k for small whole A, B |

## Scripts

| Script | What it reproduces | Run time |
|---|---|---|
| `equation.py` | section 1, the special values and the search modulo primes | 10 s |
| `su2count.py` | the fast count and its checks | 1 s |
| `collect.py` | `counts.json`: the eight sums at 428 primes (weighted), 237 (isotropic), 27 fields | 4 min, 1 min, 1 min |
| `pieces.py` (`--lmfdb`) | the identified pieces, W, the genus-3 curve, the LMFDB labels | 20 s |
| `symmetry.py` (`--lmfdb`) | the split by permutations, T_triv, E0_M | 2 min |
| `plus.py` | T+ over fields of p^k elements and its six numbers | 5 min |
| `group.py` | all moments, and the isotropic pieces with the twist by chi(2) | 3 s |
| `strip.py` | special values with the unit-step condition, band edges, the curves along M, fraction waves | 5 s |
| `values.py` | the value test | 5 s |
| `row.py` | `row.json` | 5 s |
