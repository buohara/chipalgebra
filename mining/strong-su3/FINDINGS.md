# Strong force: a colour triplet on the 4D mesh in fixed SU(3) backgrounds

18 December 2026. Every number below is printed by a script in this folder; the script is named with it.

Main results.

- Three fixed backgrounds are set up, and the equations of two (A, B) are derived and checked on the 48 × 48
  operator. With flux the vertex block is not the equation of the field: the flux couples vertex and face.
- Background B (clock and shift) is the same operator as a U(1) field with one third of a unit of flux.
  Background A (rotations of the cube) is the SU(2) quarter-turn background on spin 1. Neither is new as a
  gauge field, and the equation of A differs from the SU(2) equation.
- Numbers per prime were found for the vertex block of B at M = 0: pieces of 6 and 10 numbers of size p^(3/2),
  twice (a0 and a2). They are not in the LMFDB. One of the four, a2 plus, is p times six numbers of size p^(1/2):
  the numbers of an abelian variety of dimension 3. For all cells of B no numbers were found (three routes failed).
- The group of the measured pieces is consistent with the whole symplectic group. SU(3) does not appear. The
  gauge group shows only through its centre Z₃.

## 1. The model

**Cells (GA, primal/dual).** A site of the 4D mesh has 16 cells: 1 vertex, 4 edges, 6 faces, 4 volumes and
1 four-volume. The field is a multivector with three colour components on every cell: 48 parts per site. A turn
U_i in SU(3) sits on every edge of direction i. The flux U_i U_j U_i⁻¹ U_j⁻¹ sits on every face of the plane ij.

**Operator.** On a wave with step factors X_1..X_4 and T_i = X_i U_i,

```
nabla = sum_i  wedge_i (T_i - 1)  +  contract_i (1 - 1/T_i)
```

where wedge_i takes a cell one grade up and contract_i one grade down. The field equation is
nabla² psi = m² psi with M = 8 + m². The square is (checked at 3 of 3 random points for A, B, C; `equations.py` part 3)

```
nabla^2 =   sum_i (T_i + 1/T_i - 2)                         on every cell
          + sum_(i<j) wedge_i wedge_j [T_i, T_j]            vertex -> face: the flux
          + sum_(i<j) contract_i contract_j [1/T_i, 1/T_j]  face -> vertex
          - sum_(i!=j) wedge_i contract_j [T_i, 1/T_j]      cell -> cell of the same grade
```

Without flux only the first line is left and every cell obeys the free equation. With flux the cells are
coupled. Two equations are recorded for each background: the **vertex block** (the first line alone, a named
check) and **all cells** (the field).

**Backgrounds.** The turns are the same on every site. Their entries are whole numbers or cube roots of unity w.

| | turns on directions 1, 2, 3, 4 | flux | subgroup generated |
|---|---|---|---|
| A, octahedral | quarter turns of the cube about x, y, z; 1 | faces 12, 13, 23: a turn of order 3, not in the centre | the 24 rotations of the cube, inside SO(3) |
| B, clock and shift | shift S; clock C = diag(1, w, w²); 1; 1 | face 12: w² times 1, one third of a unit, in the centre | the Heisenberg group of order 27 |
| C, mixed | S; C; diag(1, −1, −1); 1 | face 12: w² times 1; face 13: a half turn; face 23: none | not inside SO(3) |

**Equations.** u_i = X_i + 1/X_i. A direction with turn 1 enters through s only. τ = X1³ + 1/X1³ + X2³ + 1/X2³.

| | vertex block (named check) | all cells (the field) |
|---|---|---|
| free, s = M − u1 − u2 − u3 − u4 | s³ = 0 | s⁴⁸ = 0 |
| A, s = M − u4 | (s−u1)(s−u2)(s−u3) + Σ_i (s−u_i)(u_i² − 4) = 0 | one equation of degree 12 in s that does not split (`all_cells_A.txt`) |
| B, s = M − u3 − u4 | s³ − 6s = τ | (2τ − 2s³ + 21s)² = 27 (16 − s²) |
| C, s = M − u4 | a whole-number cubic (`equations.py` part 4) | not derived |

The 48 × 48 condition is the eighth power of the all-cells equation for B and the fourth power for A.

**Source of each term, background B.** The vertex block is the 3 × 3 array s − X1 S − 1/(X1 S) − X2 C − 1/(X2 C).
The term s³ comes from the diagonal, −6s from the four products of a turn with its inverse, and X1³, 1/X1³, X2³,
1/X2³ from S³ = C³ = 1. All mixed terms cancel because S C = w C S and 1 + w + w² = 0. For all cells the vertex
and the face of the plane 12 are coupled by [T1, T2] = (1 − w) T1 T2, which gives a 6 × 6 array. Without the
coupling it would give (τ − s³ + 6s)² = 0, the vertex equation twice. With it the equation is
(2τ − 2s³ + 21s)² = 27 (16 − s²).

**A case to check by hand.** At X1 = X2 = 1 the vertex array of B is s minus the array with rows (2, 1, 1),
(1, −1, 1), (1, 1, −1). It has a solution when s³ − 6s − 4 = (s + 2)(s² − 2s − 2) = 0. This agrees with
s³ − 6s = τ at τ = 4, and the largest root 1 + √3 is the top of the band.

**Checks before counting** (`equations.py` parts 4 and 6, `count_B.py` part 1, `count_A.py` part 1).

- Turns set to 1 give three copies of u1 + u2 + u3 + u4 = M on the vertex and 48 copies on all cells (3 of 3 points).
- Sign and limit: the uniform wave X_i = 1 solves the free equation at M = 8, the field without mass.
- Conjugating every turn by one fixed SU(3) matrix with complex entries leaves both equations unchanged (A, B, C:
  3 of 3 points each).
- Multiplying a turn by w equals multiplying its step factor by w (3 of 3 points). In B the equation contains X1
  and X2 only through their cubes.
- B: the fast count equals plain enumeration and the number of singular arrays of the operator itself, at p = 7
  and 13: vertex block 20 of 20 values of M, all cells 20 of 20 by enumeration and 9 of 9 by the 48 × 48 arrays.
- A: the same at p = 5 and 7: vertex block 12 of 12, all cells 12 of 12 against the 48 × 48 arrays.

**What each background reduces to.**

- B is the same operator as a U(1) field with one third of a unit of flux through every face of the plane 12.
  The three colours are the three sites of the magnetic cell, S is the step along direction 1 and C is the
  phase of the step along direction 2. The vertex block s³ − 6s = τ is the known equation of that problem.
- A lies in SO(3). It is the SU(2) background of `su2_mesh.py` acting on spin 1 in place of spin 1/2. Its vertex
  equation is a cubic in s and the SU(2) equation is a quadric. The counts differ at 7 of 7 primes
  (p = 5 to 23, `count_A.py` part 2; at M = 8 and p = 13: 1588 against 1249).

## 2. The row

The row is background B. Background A has checked equations and counts at small primes only.

**Pieces.** The centre Z₃ × Z₃ acts on (X1, X2). Its nine characters split the count of the plane 12 into three
kinds of piece. Each is a curve with an explicit equation (`count_B.py` part 2: 190 of 190 cases for each).

| piece | times | curve | genus |
|---|---|---|---|
| a0 | 1 | X + 1/X + Y + 1/Y = t, the free square net at t | 1 |
| a1 | 4, with its twist by −3 | z² = (y³ − 3y − t)² − 4 | 2 |
| a2 | 4, with its twist by −3 | y² = x³ − 48x + 16t² − 128 | 1 |

Here t = s³ − 6s for the vertex block, and t is a root τ of the all-cells equation for the field. The plane 12
alone is a curve of genus 13 with 2 + 2·8 + 2·4 = 26 numbers per prime. On the 4D mesh the count is a sum over s
of products: (piece of the plane 12 at t(s)) × (free plane 34 at M − s).

**Multiplicities.**

| where | piece | times |
|---|---|---|
| 48 × 48 operator against the field's equation | all-cells equation of B; of A; free equation | 8; 4; 48 |
| 3 × 3 vertex array | vertex equation of B, A, C; free equation | 1; 3 |
| plane 12, count over p = 1 modulo 3 | a0; a1; a2 | 1; 4; 4 |
| plane 12, L-function | L(a0); L(a1) and its twist by −3; L(a2) and its twist by −3 | 1; 2 and 2; 2 and 2 |
| 4D mesh, vertex block | (a0, a1, a2 at s³ − 6s) × (free plane 34 at M − s) | 1; 4; 4, each split into plus and minus at M = 0 |

**Degree and size.**

| equation | M | numbers per prime of the piece a0 | status |
|---|---|---|---|
| vertex block | 0 | 6 + 10, size p^(3/2) | measured: 6 at 8 of 8 primes (7 to 37), 10 at 2 of 2 primes (7, 13) |
| vertex block | 0, piece a2 | 6 + 10, size p^(3/2) | measured: 6 at 8 of 8 primes, 10 at 2 of 2 |
| vertex block | ±2 | 14 | computed; measured: more than 12 at M = 2, p = 7 (`mass2_B.py`) |
| vertex block | ±4, ±6 | 16 | computed, not measured |
| vertex block | general | 18 | computed from the special fibres; measured: more than 8 at M = 1, p = 17 |
| all cells | 0 | 16 + 20 | computed; measured: the second piece has more than 12 numbers at p = 7 |
| all cells | general | 40 | computed, not measured |

The split at M = 0 comes from the mirror s → −s. Every accepted set of numbers has whole coefficients, roots of
size p^(3/2), and reproduces at least one count that was not used to find it (`euler_B.py` part 2). Example,
a0 plus at p = 7: x⁶ − 4x⁵ + 189x⁴ − 9016x³ + 189·7³x² − 4·7⁶x + 7⁹ = 0, with four further counts reproduced.
None of the four pieces splits: each has an equation that does not factor over the fractions at one prime or more.
The piece a1 was not counted on the 4D mesh.

**Kinds of number in each piece** (`hodge_B.py`). The powers of p that divide the coefficients give the p-adic
sizes of the numbers at p: p⁰, p¹, p² or p³. The totals are computed before any count: the number of size p⁰ is
d₁ + d₂ − 1, with d the degree of each family of curves over the line of s. This gives 3, 5, 5, 3 for the sixteen
numbers of a0 and 1, 7, 7, 1 for a2. The division between plus and minus is read from the counts.

| piece | numbers of p-adic size p⁰, p¹, p², p³ | primes where the measured slopes are these |
|---|---|---|
| a0 plus | 1, 2, 2, 1 | 7 of 8; at 13 two slopes are ½ in place of 0 and 1 |
| a0 minus | 2, 3, 3, 2 | 1 of 2; at 13 two slopes are ½ |
| a2 plus | 0, 3, 3, 0 | 8 of 8 |
| a2 minus | 1, 4, 4, 1 | 2 of 2 |

The piece a2 plus has no number of size p⁰: all six are p times a number of size p^(1/2), at 8 of 8 primes. At
p = 7 the six numbers divided by 7 are the roots of x⁶ + 2x⁵ + 6x⁴ + 8x³ + 42x² + 98x + 343. This is the pattern
of an abelian variety of dimension 3, for example of a curve of genus 3, and not of a new kind of object. At the
bad primes 5 and 11 it has four such numbers and the number −p: one number −1 after division. The other three
pieces each have a number that is not divisible by p, so they are not of this kind.

**Bad primes at M = 0** (`euler_B.py` part 3). The special values of M are x + y, with x in
{0, ±2, ±√6, ±1 ± √3} and y in {0, ±4}. A prime is predicted bad when M meets a second special value modulo p.
For M = 0 these are 2, 3, 5 (√6 = 4 modulo 5) and 11 (1 − √3 = −4 modulo 11).

| prime | a0 plus | a0 minus | a2 plus | a2 minus |
|---|---|---|---|---|
| 7, 13 | 6 | 10 | 6 | 10 |
| 17, 19, 23, 29, 31, 37 | 6 | not reached | 6 | not reached |
| 5 | 4 and the number +5 | 8 and +5 | 4 and −5 | 8 and −5 |
| 11 | 4 and +11 | 8 and +11 | 4 and −11 | 8 and −11 |

At a bad prime each piece loses one number, and one number has the size p in place of p^(3/2): 8 of 8 cases.
The primes 2 and 3 cannot be tested with the toolkit.

**Group** (`euler_B.py` part 4). x_p is the first sum divided by p^(3/2), over 2258 primes from 7 to 20000.

| piece | mean x² | mean x⁴ | mean x⁶ | mean of second sum / p³ (74 primes) |
|---|---|---|---|---|
| a0 plus (6) | 0.917 ± 0.026 | 2.36 ± 0.14 | 9.6 ± 1.0 | −0.91 |
| a0 minus (10) | 1.033 ± 0.031 | 3.21 ± 0.21 | 16.2 ± 2.0 | −0.97 |
| a2 plus (6) | 0.992 ± 0.028 | 2.81 ± 0.18 | 12.8 ± 1.5 | −1.18 |
| a2 minus (10) | 0.998 ± 0.029 | 2.93 ± 0.20 | 14.2 ± 1.9 | −1.01 |
| whole symplectic group | 1 | 3 | 15 | −1 |

The errors are those of the sample. Three pieces agree with the whole symplectic group, USp(6) or USp(10). The
piece a0 plus is low in all three moments, by about three standard errors of the reference group (0.03, 0.21,
2.1). No group has moments below 1 and 3, so this is recorded as open and not as a smaller group. SU(3) does not
appear. The gauge group shows through its centre only: the pieces come 1 + 4 + 4, and the twisted ones carry
the twist by −3.

**LMFDB.** The 4D pieces a0 plus (degree 6, weight 3) and a0 minus (degree 10) are not in the LMFDB: one search
each by the factors at 7 and 13 found nothing. The piece a2 plus, divided by p, was searched as degree 6 and
weight 1: nothing (a control search by the same route finds 15.a). They are recorded as new. The plane check
finds known curves:

| E | t = E³ − 6E | a0, once | a2, twice | a2 twisted by −3, twice | a1 (genus 2), twice, and its twist by −3, twice |
|---|---|---|---|---|---|
| 1 | −5 | 15.a, zero of order 0 | 135.a, order 1 | 135.b, order 0 | 18225.c.54675.1, group SU(2)×SU(2); twist not looked up |
| 3 | 9 | 195.a, order 0 | 585.a, order 1 | 195.d, order 0 | not found under conductor 47385 |
| 4 | 40 | 1320.f, order 1 | 11880.c, order 1 | 11880.o, order 1 | no curve of conductor 200475 |

This table is the plane 12 alone. It is a named check and not a result for the strong force.

**The strip along M** (`strip_B.py`).

```
vertex block   plane 12, s:   edges ±(1+√3), ±2, ±(√3−1)   saddles 0, ±√6       plane 34, M − s: edges ±4, saddle 0
               M:  −6.73 ........ −6  −4  −2   0   2   4   6 ........ 6.73      25 special values, 7 whole
                   band edge                   └ 6 + 10 | 6 + 10                the field without mass at 5 + √3
all cells      plane 12, s:   bands [−3.59, −3.32] [−3.11, −0.62] [0.62, 3.11] [3.32, 3.59]
               M:  −7.59 ........ −8  −6  −4  −2   0   2   4   6   8 ..... 7.59  46 special values and 0, ±4, ±8
```

No whole number M is the massless point in this background: the flux gives the field a gap.

## 3. The parts of the conjecture

| part | verdict | counts |
|---|---|---|
| degree | **contradicts** "degree = dimension of the mesh". It supports the note that more sites per cell raise the number. | 4D, vertex block, M = 0: 16 numbers for a0 and 16 for a2, in 20 of 20 (piece, prime) cases. Six of the 32 (a2 plus) are p times the numbers of an abelian variety of dimension 3. All cells: more than 12. Plane: 26. |
| transitions | **supports**. The special M are the sums of the band edges and saddles of the two planes. All are known physics. | The degree read from the special points was right in 12 of 12 cases: 6, 10, 6, 10 at good primes; 4, 8, 4, 8 at p = 5 and at p = 11. |
| conductor | **supports**. | At M = 0 the predicted primes 5 and 11 are bad in 8 of 8 (piece, prime) cases. 20 of 20 cases at 7, 13, 17, 19, 23, 29, 31, 37 are good. |
| fingerprint | **supports**, by construction. | B and U(1) with one third of a unit of flux have the same arrays. The piece a0 of the plane at energy E is the free square net at E³ − 6E: 190 of 190. 15.a (E = 1) and 195.a (E = 3) are already in the knowledge base under other systems. |
| values | does not bear on it. | No value was computed. |
| rank | plane check only: **contradicts** the reading by fraction waves. | a2 has a zero at s = 1 at 3 of 3 energies (its twist by −3 at 1 of 3). Its point (x, y) = (8, 4t) comes from the points at infinity of the plane curve, where step factors are 0 or infinite. The plane curve has genus 13, so it has finitely many fraction waves. |
| group | **contradicts** for this background. The test is weak, because the flux lies in the centre. | 4 of 4 pieces have a symplectic pairing; 3 of 4 fit the whole symplectic group and one is open. SU(3): 0 of 4. |
| prediction | does not bear on it as stated. In the other direction it held. | The degrees and the bad primes were read from the transitions before the count: 12 of 12 and 8 of 8. At p = 11 the first reading of the count disagreed; a sixth sum showed that the count had been misread. |

## 4. What failed

- Numbers per prime for all cells of B, route 1, direct sums at a general M: 40 numbers need sums over p to p²¹.
  The vertex block needs p to p¹⁰; at M = 1, p = 17 five sums fit no equation of degree 2 to 8.
- Route 2, small primes with long ladders of fields: at p = 5, 7, 11, 13 every M modulo p is a special value
  (5 of 5, 7 of 7, 11 of 11, 13 of 13 residues; `euler_B.py` part 5). The first prime with a general M is 17.
- Route 3, the mirror at M = 0: it works for the vertex block. For all cells the minus piece fits no equation of
  degree up to 12 at p = 7 and up to 10 at p = 13 (`cells_B_attempt.py`). Twenty numbers need 7¹¹ = 2.0 × 10⁹ elements.
- A second mass: M = 0 is the only mass with the mirror. At M = 2 the piece a0 has 14 numbers (computed), and at
  p = 7 seven sums fit no equation of degree up to 12 (`mass2_B.py`). The eighth sum, the check of 14, needs
  7⁸ = 5.8 × 10⁶ elements, above what `count.Field` holds under 2 GB.
- The pieces of 10 numbers at p = 17 and 19: five sums give a candidate, and a sixth sum needs 17⁶ = 2.4 × 10⁷
  elements. `count.Field` peaks at 1.4 GB for 4.8 × 10⁶ elements. These primes are not counted as measured.
- The size test of `count.euler_factor` with exactly d/2 sums: at p = 11 it passed for degrees 10, 8 and 6 on the
  same sums. Only a further sum decides.
- The bookkeeping of local terms on the free field failed at M = 0 in 9 of 93 cases until the point where two
  singular fibres coincide was given its own term (84 of 84 without M = 0).
- sympy on the 6 × 6 and 12 × 12 arrays with √−3 in the entries did not finish in 3 minutes. PARI with
  w = Mod(t, t² + t + 1) and cleared denominators took under 1 minute.
- PARI's factorisation of the degree-12 equation of A in four variables did not finish in 5 minutes.
  Factorisation at three whole-number points showed that it does not split.
- A third clock-and-shift turn S C on direction 3 gives complex coefficients at first (`third_turn.py`). After X3
  is multiplied by a cube root of unity the equation is real again: s³ − 9s = Σ_i (X_i³ + 1/X_i³) − 3 (X1X2/X3 + X3/(X1X2)).
  No background with a complex equation was found, so no piece with complex numbers and a unitary group.
- Background A: no route faster than q³ was found for the vertex block, and none for all cells.

## 5. Open

1. A field of p^k elements with small tables (no table of digits, 32-bit entries) would reach 17⁶ and 7⁹. It would
   settle the pieces of 10 numbers at more primes and the plus piece of all cells (16 numbers) at M = 0.
2. The piece a1 on the 4D mesh at M = 0. Its curve is z² = (y³ − 3y − t)² − 4. For the non-squares W = n r² the
   mirror needs the twisted curve z² = n (n y³ − 3y − r)² − 4, which is one more transform.
3. The period-series method for a general M: 18 numbers (vertex block) and 40 (all cells) are out of reach of counting.
4. The piece a0 plus: its moments are low by three standard errors. The sums over all M at one prime are low in
   the same way and rise with p (0.899 at 1009, 0.954 at 10007, 0.990 at 100003; `euler_B.py` part 5), so a
   correction that fades with p is the first candidate. A second oddity (`split_B.py`, three sums at 21 primes from
   7 to 97): the equation of six numbers has a factor x² − p a x + p³ over the fractions at p = 19 and 37
   (a = −8, −10). An estimate of the number expected by chance is 0.08. For a2 plus the same happens at 17, 19
   and 71, where the estimate is 1.3, so that piece shows nothing unusual. No rule in p was found.
5. The abelian variety of dimension 3 behind a2 plus: a curve of genus 3 with good reduction outside 2, 3, 5, 11
   would identify the piece. The factors at 7 to 37 are in `euler_B.json`.
6. Background A: numbers per prime. The part of its vertex count without sign characters is the cubic threefold
   (s−u1)(s−u2)(s−u3) + Σ (s−u_i)(u_i² − 4) = 0, which does not depend on M.
7. A test of the group part needs flux that is not in the centre and turns outside SO(3). Background C is the
   first candidate: its all-cells equation is not derived.
8. The parts of size p of the 4D count were not separated: the sums over s of a_j(s³ − 6s) alone (the plane 12
   over the line of s), with multiplicities 1, 4, 4.
9. The values at s = 2 of the pieces at M = 0, against the density of states at the centre of the band.

Gaps in `route/count.py`.

- `Field` stores a table of digits of q × k 64-bit numbers. It reaches about 5 × 10⁶ elements under 2 GB.
- `euler_factor` reports `sizes` and `checks` as true with exactly d/2 sums for wrong degrees. It has no test
  for a bad prime, where one number has a smaller size.
- There is no function for the traces of a whole family by one transform, and none that checks an equation
  against the operator's arrays. Both are in `su3lib.py` (`legendre_trace`, `shifted_trace`, `singular_counts`).

## 6. Tricks

| Trick | Checked example | Saving |
|---|---|---|
| **A family of curves by one transform.** The number a_q of y² = x (x + c)(x + W), for every W of the field, is −(φ ∗ χ)(W) with φ(x) = χ(x (x + c)). The same holds for y² = f(x) + cW with the value counts of f. | c = 16 gives the free square net at W = t²: equal to the count-based a0(t) at every t ≠ 0 in 9 fields (p = 7, 11, 13; p, p², p³). | q log q for all W in place of q² (one curve at a time): 13⁶ = 4.8 × 10⁶ elements in 30 s. It also covers the W that are not squares, which the step factors never reach. |
| **Compose a plane table with a map, then one more transform.** For f(flux plane) = g(s) with s = M − (free directions): count the flux plane once as a table N(τ), read it at g(s), convolve with the free plane. | B at p = 7, 13: equal to enumeration at 40 of 40 (M, equation) cases. | q log q for every M in place of q³. Found independently by qed-electron (board #8). |
| **Split by the centre with three tables.** N2 (no cubes), N31 (one step factor cubed), N33 (both): a1 = (N2 − N31)/2, a2 = (2 N31 − N2 − N33 − 8)/4 for q = 1 modulo 3. | 190 of 190 against PARI for each piece. | Three pieces of degree 2, 4, 2 in place of one of degree 26. |
| **Mirror of the parameter at its symmetric point.** At M = 0 the sum over s becomes a sum over W = s², once plain and once with χ(W). | 16 numbers split into 6 + 10; accepted at 8 and 2 primes. | Fields up to p⁴ and p⁶ in place of p⁹. |
| **Degree before counting.** For two families of genus-one curves over a line, degree = 2 × (special points, infinity included) − 8; a point twisted by a sign counts double. | Free field 6 = 4 + 2; B: 6, 10 and, at bad primes, 4, 8: 12 of 12. | No search over degrees. qed-electron has the same rule (board #8). |
| **Kind of number before counting.** For two families of genus-one curves over a line, the number of numbers not divisible by p is d₁ + d₂ − 1 (d = Euler number of the family's surface / 12). A piece with none is p times a piece of smaller size. | 3 for a0 and 1 for a2: equal to the measured totals of plus and minus at p = 7; at p = 13 the a0 pieces have slopes ½, which is allowed. | Says which pieces can be an abelian variety before any search. |
| **A bad prime.** Take off (±p)^k and test for d − 2 numbers. | p = 5 and 11 at M = 0: 8 of 8, with 2 to 5 further counts reproduced. | Gives the factor at a bad prime from the same sums. |
| **Check on the operator.** Count the step factors for which the 48 × 48 array is singular (batched rank modulo p). | A and B at p = 5, 7, 13. | 9 s at p = 7; independent of every derived equation. |
| **Failed: the size test alone.** A mirrored equation built from exactly d/2 sums has all roots of the right size very often. | p = 11, a0 minus: degrees 10, 8 and 6 all pass on five, four and three sums; the true count is 8 numbers and the number 11. | One further sum is required before a set of numbers is accepted. |
