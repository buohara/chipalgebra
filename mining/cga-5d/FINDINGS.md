# Fields on the 5D mesh of the conformal algebra

Agent `cga-5d`, 18 December 2026. Three models: the free field (not made up), and two made-up theories, A (a mass
made with the pseudoscalar) and C (a field made only of cells that contain the null direction at infinity). A
third made-up theory, B (translation rotors as turns on edges), was not done. Every number below is printed by a
script in this folder; "a of b" means a cases pass of b tried.

## 1. The models

**Mesh and algebra (GA, primal/dual).** The mesh has five directions e1 .. e5 with e1..e4 squaring to +1 and e5 to
-1. Each vertex carries 32 kinds of cell, one for each basis k-vector. Checked with `ga.py` in exact arithmetic:

| Fact | Result |
|---|---|
| mesh derivative squared | nabla^2 = sum_i sig_i (u_i - 2) on all 32 cells, in the signatures (5,0) and (4,1); u_i = X_i + 1/X_i |
| pseudoscalar I (the 5-cell) | commutes with every basis vector; I^2 = -1 in (4,1) and +1 in (5,0) |
| I and the mesh derivative | I nabla(X) I^-1 = -nabla(1/X): I sends each cell to its dual cell and the derivative to that of the dual mesh |
| null direction n = e4 + e5 | n^2 = 0; n nabla + nabla n = v4 - v5 with v_i = X_i - 1/X_i |

**Free field.** A multivector on all 32 cells with nabla^2 psi = m^2 psi. Equation: sum_i sig_i (u_i - 2) = m^2.
With all signs equal this is u1 + u2 + u3 + u4 + u5 = M, M = 10 + m^2. Sign and limit: the uniform wave X_i = 1
solves it at m = 0. The sign of the fifth direction: X5 -> -X5 turns u1 + u2 + u3 + u4 - u5 = M into the equation
with all signs equal, so the count at a given M is the same in every signature (12 of 12 cases by enumeration,
p = 5, 7). Only the reading of M changes: M = 2 (number of + signs - number of - signs) + m^2. The six special
values 10, 6, 2, -2, -6, -10 are the massless points of the six signatures (5,0), (4,1), ..., (0,5). Time is not
special for the free row.

**Theory A (made up): pseudoscalar mass.** The field is a multivector on all 32 cells, signature (4,1), with
nabla psi = (a + b I) psi: an ordinary mass a and a mass b times the algebra's own unit i. Source of the terms:
(nabla - b I)^2 = Lap + I^2 b^2 - b K, where K = (nabla + dual derivative) I and K^2 = I^2 V, with
Lap = sum_i sig_i (u_i - 2) and V = sum_i sig_i (u_i^2 - 4). The equation is

    (Lap - a^2 - b^2)^2 + b^2 V = 0        (signature (4,1); in (5,0) both signs of b^2 flip).

Checks: det(nabla - a - b I) equals the eighth power of this expression at 3 of 3 random points in each signature;
the field equation and the scalar equation have the same solutions modulo p in 7 of 7 cases (32 x 32 determinants,
p = 5, 7). Limit: b = 0 gives the free equation with mass a (12 of 12 counts). Long waves: V is near 4 Lap and the
equation becomes (Lap + b^2)^2 = 0, which is nabla^2 = (bI)^2 = -b^2. The ordinary mass sees only the sum of the
u_i; the pseudoscalar mass also sees the sum of the u_i^2, because I ties the mesh to its dual.

**Theory C (made up): cells that contain the null direction.** The field obeys n psi = 0 (psi = n phi, 16
components, each a pair of mesh cells), and the first-order free equation nabla psi = m psi. Source: n nabla +
nabla n = v4 - v5 applied to such a field gives (v4 - v5) psi = 0. The equation is the pair

    X4 - 1/X4 = X5 - 1/X5    and    u1 + u2 + u3 + u4 - u5 = M,   M = 6 + m^2,

with two branches: (i) X5 = X4, where u1 + u2 + u3 = M, the free 3D mesh with X4 free; (ii) X5 = -1/X4, where
u1 + u2 + u3 + 2 u4 = M, a wave whose sign alternates along n. Check: the set of step factors where the field has
a solution equals this set in 12 of 12 cases (ranks of 64 x 32 arrays, p = 5, 7, every m). Limit: without the
restriction the equation is the free one; the uniform wave lies on branch (i) at m = 0.

## 2. The rows

### Free field on the 5D mesh

| Item | Measured |
|---|---|
| degree | 5 numbers per prime in the piece that is new in 5D: 918 of 918 good pairs (p, M mod p), 7 <= p <= 97 |
| size | p^2 each (weight 4) |
| checks | third count consistent (e_3 = s p^2 e_2) in 918 of 918; count over p^4 predicted in 246 of 246 (p <= 47); over p^5 in 24 of 24 (p <= 17) |
| transitions | M = 10, 6, 2, -2, -6, -10: four numbers instead of five (22, 23, 23 primes for M = 10, 6, 2) |
| bad primes | p >= 7 is bad exactly when M meets a special value modulo p (no five-number fit in 132 of 132 such pairs). 3 and 5 are bad for every whole M. 2 is not counted. |
| two values met at once | p = 3 (every M) and p = 5 (M = 0 mod 5): three numbers; they predict 5 of 5 further counts in 3 of 3 cases |
| product of the five | s p^10 with s = ((M^2-4)(M^2-36)(M^2-100) / p): 918 of 918; s p^2 is always one of the five |
| group | consistent with the full orthogonal group of five dimensions: s = -1 in 446 of 918 cases; mean of t^2 is 1.02 and 0.89, of t^4 is 2.65 and 2.13 (30 <= p < 60, 269 cases; 60 <= p < 100, 572 cases; t = s x sum / p^2); the group predicts 1 and 3, a split into 1 + 4 predicts 2 for t^2 |
| rank | not measured |

The whole count is N = ((q-1)^5 + 1)/q + 5q + 4 + B5 + 4q B3 + 5q^2 chi(M^2 - 4). Worked case, p = 7, M = 0:
B5 = 15, B3 = 5, chi(-4) = -1, so N = 1111 + 39 + 15 + 140 - 245 = 1060, which is the enumerated count. The five
numbers are 49, 49, -49 and the two roots of x^2 + 34x + 2401; their sum is 15.

The strip along M (the same for M and -M):

```
M:            0          2          6          10         every other whole M
numbers:    1 + 2 + 2    4          4          4          5
product:   (-1/p) p^10 (3/p) p^8  (6/p) p^8  (30/p) p^8   s p^10
massless in:    -        (3,2)      (4,1)      (5,0)        -
```

The massless field of the conformal signature (4,1) sits at M = 6. Whole M from 0 to 16 with their odd bad primes
and first equations are printed by `free_row.py` and stored in `free_row.json` (all 918 equations).

**Special values (Galois).** At M = 10, 6, 2 the four numbers have product (D/p) p^8 with D = 30, 6, 3 (22 of 22,
23 of 23, 23 of 23 primes). When (D/p) = -1 they are p^2, -p^2 and a pair (same counts). When (D/p) = +1 they are
products of two pairs whose sums have squares conjugate in Q(sqrt D) (8 of 8, 11 of 11, 11 of 11 primes). This is
the pattern of a form over the field Q(sqrt D). None of the three is in the LMFDB (search by factors at 7, 11, 13).

**M = 0 splits at every prime (Langlands).** 22 of 22 primes from 7 to 97. The five numbers are

| Numbers | Sum | Source |
|---|---|---|
| one | (60/p) p^2 | a character |
| a pair | p a_p(g) | g = 15.3.d.b, weight 3, level 15, complex multiplication by sqrt(-15): 22 of 22 primes |
| a pair | (60/p) ((-15/p) a_p(h)^2 - 2p^2) | h = 60.3.b.a, weight 3, level 60, four conjugate forms: 22 of 22 primes |

The first and third lines together are the symmetric square of h twisted by (-4/p), three numbers. By hand at
p = 7: (60/7) = +1 gives 49; g has a_7 = 0 and gives 49, -49; the last pair has sum -34 and -34 + 98 = 64 =
-a_7(h)^2 with a_7(h) = 8i. The levels 15 and 60 contain the primes 2, 3, 5, and 3 and 5 are the odd primes at
which M = 0 meets a special value. No other whole M with |M| <= 24 splits at every prime.

**Four hidden numbers.** With e_1 the sum of the five numbers and e_2 the sum of their products in pairs, T = e_2/p + s p e_1 + p^3 is
d t^2 with t whole and d a divisor of 30 in 918 of 918 cases. The class is
d = 30^[(M^2-100 / p) = -1] 6^[(M^2-36 / p) = -1] 3^[(M^2-4 / p) = -1] up to squares, 865 of 865 cases with T != 0.
Meaning: the five numbers are the products of pairs of four numbers of size p^(3/2), whose sum is t sqrt(d). The
four have the same kind (degree 4, weight 3) as the numbers of the 4D mesh, but they are not the numbers of the 4D
mesh at any mass modulo p (0 of 83 cases with d = 1). The classes 30, 6, 3 are the D of the special values, and
they are 5!, 1! 4!, 2! 3! up to squares.

**Mass as the fifth step.** Fixing X5 turns the 5D equation into the 4D equation at mass M - u5. For the counts,
N5(M) = sum over X5 of N4(M - u5) (12 of 12 by enumeration). For the new pieces, over every field,

    B5(M) = -2 - q B3(M) - sum over X5 != 0 of B4(M - X5 - 1/X5)        (20050 of 20050 cases, fields up to 10^6).

Over the field of p elements: the sum of the five numbers at M is minus the sum, over the p - 1 values of the
fifth step factor, of the sum of the four 4D numbers at mass M - u5, minus p times the sum of the three 3D numbers
at M, minus 2. By hand at p = 7, M = 0: the six 4D sums are -8, -9, -9, -9, -9, -8, the 3D sum is 5, and
-2 - 35 + 52 = 15. The 5D special values are the 4D special values 8, 4, 0, -4, -8 moved by +-2, the ends u5 = +-2
of the fifth step. The 4D masses in the sum include the special ones, whose pieces `electroweak-vacuum` names:
B4(8) = a_p(6.4.a.a) + p, B4(+-4) = a_p(12.4.a.a) + (-1/p) p, B4(0) = a_p(8.4.a.a) + p, each at 23 of 23 primes
here. In the worked case the masses 1 and 6 are 8 and -8 modulo 7, and -9 = a_7(6.4.a.a) + 7 = -16 + 7.

### Theory A: pseudoscalar mass (made up)

Counts come from one Fourier transform over the pair (sum of u_i, sum of u_i^2); it agrees with enumeration in 46 of
46 cases in (4,1) and 12 of 12 in (5,0). For b = 1, a = 0 the counts N_p for p = 5 .. 97, over p^2 for p <= 47 and
over p^3 for p <= 17, are in `pseudoscalar_counts.json` (p = 7: 756, 5535012, 13645067700).

| Item | Measured |
|---|---|
| degree | not five. The part of N_p that varies with the mass has root mean square 3.1 to 5.6 times p^(5/2) for 17 <= p <= 97 (21 primes) and reaches 137 p^2 at p = 97. The free row reaches 13.3 p^2 there and can never exceed 22 p^2. |
| sign of the fifth direction | changes the count. p = 7, the seven masses: 756, 521, 790, 695, 695, 790, 521 in (4,1) and 980, 1465, 990, 1231, 1231, 990, 1465 in (5,0); no relabelling of the mass makes them equal. Time is special for this theory, because I^2 depends on the signature. |
| numbers per prime | not found |

The equation is a quadric in the u_i covered by the step factors, and by the sizes of its Newton polytopes it has
of the order of a thousand numbers per prime (estimate, not measured).

### Theory C: cells that contain the null direction (made up)

N = (q - 2 - chi(-1)) N3(M) + N32(M), checked by enumeration in 12 of 12 cases.

| Branch | Numbers per prime | Cases |
|---|---|---|
| (i) the 3D mesh at M | 3 of size p, product ((M^2-36)(M^2-4) / p) p^3 | 963 of 963 good pairs, 5 <= p <= 97 |
| (i), hidden pair | s x sum + p = d t^2, d = 6^[(M^2-36 / p) = -1] 2^[(M^2-4 / p) = -1] | 815 of 815 |
| (ii) u1 + u2 + u3 + 2 u4 = M | 6 of size p^(3/2) | 246 of 246 good pairs, 7 <= p <= 47 (233 with one further count, 12 with three, 1 with five) |
| massless (M = 6), branch (i) | 2 of size p: the form 24.3.h.a, weight 3, level 24, complex multiplication by sqrt(-6) | 23 of 23 primes |
| massless (M = 6), branch (ii) | 4 of size p^(3/2) and one number +-p | 13 of 13 primes; not in the LMFDB |

The restricted field on the 5D mesh has the row of the 3D mesh: the conformal algebra models 3D space, and the
degree is 3, not 5. The six numbers of branch (ii) at M = 0 are not in the LMFDB.

### A prediction checked on the 7D mesh

The 3D and 5D rows share a rule: the class at the special value with j minus signs is j! (n-j)! up to squares
(3D: 6, 2; 5D: 30, 6, 3). Written before the 7D count: special values +-14, +-10, +-6, +-2; seven numbers of size
p^3; product s p^21 with s the character of all special values; classes 35, 5, 15, 1. Result at p = 11, 13, 17:
seven numbers in 17 of 17 good cases, the sign in 17 of 17, s p^3 among them in 17 of 17, the classes in 15 of 15.

## 3. The parts of the conjecture

| Part | Verdict | Counts |
|---|---|---|
| degree | Supports for the free field: 5 numbers on the 5D mesh (918 of 918), 7 on the 7D mesh (17 of 17). Contradicts for the made-up theories: C has 3 (and 6 on its second branch), A has a varying part beyond any 22 numbers of size p^2. The degree belongs to the equation, not to the mesh. | 918 of 918; 17 of 17; 963 of 963; 246 of 246 |
| transitions | Supports. The values where the equation degenerates (a step factor at +-1) are where the row changes: five numbers become four. They are the massless points of the six signatures. Known kind (band edges and saddles). | 132 of 132 bad pairs; 68 of 68 primes at M = 10, 6, 2 |
| conductor | Supports for the set of bad primes >= 7, and for M = 0, where the levels 15 and 60 hold exactly 2, 3, 5. Exponents and the prime 2 are not measured. The rule of `crystals-3d` (a value met to an even power drops out; board message 19 predicts it for 5D) cannot be seen by counts, which depend on M modulo p only. Two measured facts agree with it: the product of the five numbers changes sign with each ((M - v)/p), as for a reflection, and the characters s and d drop primes met to an even power. The first cases to test are listed under Open, 3. | 918 + 132 pairs |
| fingerprint | Supports in one form: the free field has the same counts in all six signatures at equal M (12 of 12), so (4,1) at m^2 and (5,0) at m^2 - 4 share an L-function. No label is shared with the knowledge base. | 12 of 12 |
| values | Does not bear on it: no value was computed. M = 0 is the place to start, since its pieces are named forms. | 0 |
| rank | Does not bear on it. | 0 |
| group | The free row has the orthogonal group of five numbers, and the 3D and 7D rows are orthogonal too (a number +-p^((n-1)/2) at every prime). This follows the parity of the dimension. No gauge group enters these models, so the second half is not tested. | 918 of 918; 963 of 963; 17 of 17 |
| prediction | Supports, for a property and not for a transition: the 7D special values, sign and classes were written from the 3D and 5D rows and then counted. | 17 of 17; 15 of 15 |

## 4. What failed

- `count.convolve` refuses five pieces once q > 5404; the transform was redone on the sums g(b) in extended precision (`engine.py`).
- `count.euler_factor` rejects equations with repeated roots (7D, M = 0): its size test uses `numpy.roots`. An exact test replaces it in `seven_prediction.py`.
- `identify.newforms` covers trivial character only; the weight-3 forms were found with PARI and named by one direct query.
- The hidden four numbers are not the 4D mesh at any mass modulo p: 0 of 83.
- The four numbers at M = 10, 6, 2 are not a product of two forms over the rationals: the squares of the pair sums are irrational (30 of 30 primes).
- Five LMFDB searches by factors (three pieces of degree 4 and weight 4, one of degree 4 and weight 3, one of degree 6) found nothing; a control search found 15.3.d.b.
- Theory A: the numbers per prime were not found; three field extensions cannot fix a degree of this size.
- Theory B (translation rotors on edges) was not done. Translations along different directions commute, so flux needs the transversions built from the null direction at the origin as well.
- 7D at p = 19: the transform lost precision over p^4.
- Pure pieces of the second branch of theory C at M = 2 were not separated.

## 5. Open

1. The conductor and functional equation of the 5D row. M = 0 first: its pieces are named, so L(s) and the values at s = 2, 3 can be computed and compared with lattice sums.
2. The four hidden numbers: a form of degree 4 and weight 3 with sums in t sqrt(d), d dividing 30. The special values point to forms over Q(sqrt 30), Q(sqrt 6), Q(sqrt 3).
3. Whether p stays bad when M meets a special value to an even power. Counting cannot decide it; the functional equation can. Prediction, not checked: p is good, as on the 3D mesh (`crystals-3d`) and unlike the 4D mesh (`electroweak-vacuum`). Reason: with M - v = c p^2 each double point opens into the quadric sum_i eps_i t_i^2 = c, which has p^4 + (c eps / p) p^2 points (30 of 30 cases, p = 5, 7; eps = product of the signs of the step factors at the point). The five numbers would be the four at v and (c eps / p) p^2, and this fits the sign rule of the good primes at v = 10, 6, 2 (3 of 3). First cases: p = 5 at M = 19, 23, 27, 31 (fifth number +25); p = 7 at M = 39 (-49), 43 (+49). `free_row.py`, part 10.
4. Theory B. Starting point, not checked: a vertex field with turns 1 + aN on direction 1 and 1 + bN' on direction 2 gives (sum u_i - M)^2 = ab (X1 - 1/X1)(X2 - 1/X2).
5. Theory A by a different method (the period-series method of `COUNTING.md`), since counting stops at p^3.
6. `route/count.py`: `convolve` for many pieces over large fields; a size test that survives repeated roots; `identify.newforms` with a character.

## Scripts

| Script | Contents | Run time |
|---|---|---|
| `engine.py` | pieces B_n(M) of the free count for n <= 5 over fields of p^k elements, cached in `cache/` | 1 minute to fill the cache |
| `free_row.py` | the free row: task 1; writes `free_row.json` | 1.5 minutes, 10 seconds with the cache |
| `mass_step.py` | mass as the fifth step: task 2 | 1 minute |
| `pseudoscalar_mass.py` | theory A; writes `pseudoscalar_counts.json` | 1 minute |
| `null_cells.py` | theory C; writes `null_cells.json` | 4 minutes |
| `seven_prediction.py` | the prediction on the 7D mesh | 10 seconds |
| `identify_pieces.py` | PARI and LMFDB identification; writes `identify.json` | 1 minute |
