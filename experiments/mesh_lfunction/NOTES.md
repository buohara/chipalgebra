# Constraints beyond the free field

Working notes for `docs/lfunction/lfunction.tex` (first draft) and `docs/lfunction/lfunction2.tex`
(second draft). The electron and turning-field results are in both; the general rotor formula is in
neither. Results found for the second draft are in the last section.

## The rule

On a wave with step factors X, Y the mesh operator becomes one element K(X, Y) of the algebra.
A wave exists when K has no inverse, and an element has no inverse exactly when its norm
(K times its reverse, a plain number) is zero.

    constraint:   norm of K(X, Y) = 0

For a field with no internal direction K is already a number, and this is the free-field
constraint. This is the mesh form of (p - m)(p + m) = p^2 - m^2. No matrices are needed; the
scripts use 2 x 2 arrays only as an independent numerical check.

Write u = X + 1/X, v = Y + 1/Y.

| field | K(X, Y) | constraint | L-function | free energy |
|---|---|---|---|---|
| free scalar | M - u - v | u + v = M | degree 2 | (45/2pi^2) L(2) at M = 5, measured, 15 digits |
| scalar in uniform flux | same, M replaced | u + v = Pi_Q(M) | degree 2 | measured, 9 digits |
| electron (Wilson-Dirac) | m - u - v + e1(X - 1/X) + e2(Y - 1/Y) | (u - m)(v - m) = (m^2 - 8)/2 | degree 2 | log 2 + 3 L'(E, 0) at m = +-2, measured, 25 digits; no such relation at the other masses tried |
| turning field (quarter turns) | m - u - v - i(X - 1/X) - j(Y - 1/Y) | (m - u - v)^2 + (u^2 - 4) + (v^2 - 4) = 0 | pieces: three of degree 2, one of degree 4 | not a rational multiple of the degree-4 L-value (m = 5, measured) |

## Electron: `electron_lvalue.py`, `electron_masses.py` (measured)

- e1, e2 are the two unit vectors of the plane: e1^2 = e2^2 = 1, e1 e2 = -e2 e1.
- log det on a 5 x 5 mesh equals the sum of log(norm) over the 25 waves, 12 digits.
- At m = 2 the constraint is (X - 1)^2 (Y - 1)^2 + 2XY = 0. Solutions mod p with X, Y nonzero:
  N_p = p - 3 - a_p for every prime 5 to 47, the same rule as the free field, with a_p the
  per-prime number of y^2 = x(x + 1)(x - 8), conductor 24.
- Free energy per site = log 2 + 3 L'(E, 0), with L'(E, 0) = 24 L(E, 2) / (4 pi^2).
  Wave integral 1.534272201160511166849823, ratio to L'(E, 0) is 3.0 to 25 digits.
- m = 2 is bare mass -1, the middle of the phase between the massless points m = 0 and m = 4.
- PARI confirms the curve (conductor 24) and L(E, 2) = 0.8412588705023799313.
- Mass scan (`electron_masses.py`): a whole-number relation among [wave integral, L'(E, 0), log 2]
  with coefficients up to 10^5 exists at m = 2 and m = -2 and at none of m = 1, -1, 3, 5, 6, 1/2
  (conductors 210, 210, 42, 510, 840, 1302).
- Reading: the outer terms of the constraint are X^2 - mX + 1 (and the same in Y). Their roots
  are roots of unity only for m = 0, +-1, +-2. At m = +-1 they are, but the corner coefficient
  of the whole-number constraint is 2, and the relation fails there too. m = 0 is a massless
  point. So m = +-2 is the one clean case in this family. The free scalar passes the same test
  at every whole M.
- Derived, not run: P is positive on every wave unless m is 0 or +-4. At m = 2 a change of
  variables turns the constraint into the free-scalar one with M^2 = -2.
- Derived, not run: the Dirac field without the Wilson term has norm equal to the free-scalar
  constraint in X^2, Y^2 with M = m^2 + 4. Every solution appears four times (the doublers).

## Turning field: `rotor_constraint.py`, `turning_lvalue.py` (measured)

- Hop elements 1 + i and 1 + j: every step in x is a quarter turn about one axis, every step in
  y a quarter turn about another. The two turns do not commute.
- log det on 4 x 4 and 5 x 5 meshes equals the sum of log(norm), 12 digits. Band top 2 sqrt 6,
  so P > 0 on all waves for whole m >= 5.
- Count mod p splits exactly into four pieces: N_p = conic + S1 + S2 + S12 (tables for m = 5, 6).
- The part of S12 odd under u <-> v belongs to the genus-2 curve
  y^2 = (-3s^2 + 4ms - 2m^2 + 16)(2s^2 - 2(m+2)s + m^2)(2s^2 - 2(m-2)s + m^2), s = u + v.
  Its factor at each prime has degree 4 and needs two counts (mod p, and in the field with p^2
  elements). It splits into two quadratics at a share of primes that falls as p grows (m = 5:
  14 of 21 below 100, 14 of 53 from 100 to 400, 15 of 90 from 400 to 1000, 20 of 135 from 1000
  to 2000), so it is a new L-function and not two free-field ones.
- Derived, not run: this is the piece the free energy can see (the symbol {X, Y} is unchanged
  by the quarter turn (X, Y) -> (Y, 1/X) and odd under X <-> Y).
- No whole mass from 5 to 60 makes the degree-4 factor split at every prime (PARI, about 70
  good primes below 400 for each m: it splits at between 14 and 30 of them).
- The full L-function at m = 5 (`turning_lvalue.py`): factor at 2 is 1 - T, conductor
  2^5 * 3 * 5 * 41 = 19680, sign +1; the functional equation holds to 141 bits.
  L(2) = 1.43512759066209953399, L''(0) = 36.2431661722046956644 = N L(2) / (8 pi^4).
- Free energy at m = 5: wave integral 2.60632709587294150347. No relation
  a * integral + b * L''(0) + c * log 2 = 0 with whole numbers up to a million. The free energy
  is not a rational multiple of the L-value.

Derived by hand, checked only for the quarter-turn case: for any two rotors R1 (x steps) and
R2 (y steps) the norm depends only on four numbers, twice the scalar parts of R1, R2, R1 R2 and
R1 / R2, written t1, t2, t+, t-:

    P = X^2 + X^-2 + Y^2 + Y^-2 + t-(XY + 1/XY) + t+(X/Y + Y/X) - M(t1 u + t2 v) + M^2 + t1^2 + t2^2 - 4

All four equal to 2 gives the free constraint squared. Whole-number, well-behaved cases that
truly do not commute: quarter turns (after scaling), and the 24 unit quaternions with halves
(t1 = t2 = t+ = 1, t- = 0, whole M).

## Open

1. For the turning field one wave integral is not enough (measured above). The expectation
   from the mathematics of such curves is that L''(0) is a rational multiple of a 2 x 2
   determinant of wave-type integrals, the free energy being one entry. Untested: the second
   row of that determinant needs a second independent function pair on the curve, and none is
   known here. PARI is available through `cypari` (installed 2026-12-05).
2. Electron in a turning field (the electroweak-shaped case): norm in the product algebra.
3. Storage codes (dropped from the article 2026-12-05; the target is quantum codes). The
   solutions of a constraint mod p as symbol positions: built and measured in
   `experiments/mesh_codes` (results.txt, results_grouped.txt): same strength as the standard
   codes, 9 to 12% longer.

## Paths and checks, modulo p: `paths_mod_p.py`, `projector_mod_p.py` (measured)

Write a constraint as N = M' - S, S a sum of steps with whole-number weights. On the periodic
mesh with p - 1 sites per side, mod p:

    P = 1 - N^(p-1) = 1 - sum_{j<p} S^j / M'^j      projector onto the fields with N phi = 0

- Waves: rank P = N_p (p = 7, 11, 13 as explicit arrays). Paths: P at one site = N_p mod p, i.e.
  N_p = 1 - (closed paths of fewer than p steps on the periodic mesh), every prime 7 to 31, for
  the free field (M = 3, 5), the electron (M = 2, 3, 5) and the turning field (M = 5, 6).
- Paths that do not wrap round the mesh give a_p for the free field and the electron. For the
  free field the wrapped ones are the 4 straight paths, which is the 3 in a_p = p - 3 - N_p.
- N^(p-2) = sum_j (j+1) S^j / M'^(j+1) is the inverse of N off the solutions (p = 7).
- Refinement: A_s = closed paths shorter than p^s. A_2/A_1 = alpha_p mod p^2 and A_3/A_2 =
  alpha_p mod p^3 for p = 11, 13, 17, 19, 29 (M = 5 lifted so that M^p = M). Free fields mod 7
  on the 48 x 48 mesh: 60 = p^2 - 3 - (a_p^2 - 2p).
- Grouping. One step at a time, with the ordinary-number part of the step factors as weight,
  the sum does NOT give a_p for flux 1/2, the electron or the turning field. In pairs it does:
    flux 1/2:  S^2 = 4 + (double steps); corner turns cancel; mass M^2 - 4.
    electron:  K Kbar = (M^2 + 8) - 2M S + 2 D; straight-on pairs cancel; D = diagonal steps.
    turning:   K Kbar = M^2 - 2M S + 2 (double steps) + 2 D.
- Turning field: the constraint has 5 inner points, so the non-wrapping sum is one entry of a
  5 x 5 array, not a_p or b_p. Which paths give which piece of the count is open.
- Codes. Checks [A | B] and [B^T | -A^T] for any two operators built from steps. Protected
  systems = 2 x (common solutions of A = B = 0). Mesh code A = X - 1, B = Y - 1: 2 (p = 2, 3,
  5, 7). Stack, A = constraint in a layer, B = Z - 1: 2 N_p (p = 7, 11, 13; free and electron).
  Four dimensions, A = K(X, Y), B = K(Z, W): 2 N_p^2 = 32 of 2592 at p = 7.
- Fewest nonzero sites of a free field mod 7 on the 6 x 6 mesh: 16 of 36 (all 7^4 listed).
  Estimate, not measured: by the usual rule for product codes the four-dimensional code at
  p = 7 would have distance 16, and the stack distance at most p - 1.

## Second draft: every kind of cell, steps in any direction, steps of size p (measured, 2026-12-05)

Scripts: `cell_walks.py`, `prime_steps.py`, `turning_all_cells.py` (`make check2` in `docs/lfunction`).
The field has a number on every cell (vertex, two edges, face per site); nabla = coboundary + boundary;
a hop is one application of nabla.

**All cells.**
- nabla^2 = (four neighbours of the same kind) - 4 on vertices, x edges, y edges and faces, with
  nothing between kinds (8 x 8 mesh). An edge reaches the edge round the corner through the vertex
  (-1) and through the face (+1); the two cancel.
- 1/(m + nabla) = sum over walks of hops (m = 3, 400 terms). Walks that survive alternate coboundary
  and boundary hops: vertex-edge-vertex (paths), face-edge-face (dual paths), edges both ways.

**Any direction as the stacking direction** (symbolic).
- (m + nabla) psi = 0 written along x or along y: two half steps 1 + N1, 1 + N2 with N N = 0, so each
  is exactly e^N. Layer map T = (1 + N2)(1 + N1), det T = 1,
  det(lambda - T) = (lambda^2 - (M - v) lambda + 1)^2. The constraint is the eigenvalue equation.
- One unit vector squaring to -1: det(m + nabla) = (m^2 + (u - 2) - (v - 2))^2. Under X -> -X this
  is u + v = m^2, so the counts are those of the Euclidean constraint with M = m^2 (primes 7 to 47).

**Steps of size p.**
- S^p = S(p) modulo p (S(p) = sum over the four sites p away) as arrays, p = 3, 5, 7, 11, 13, on
  meshes of side 2p + 3. Reason: the 4^p paths of p steps fall into sets of p under shifting the
  first step to the end, except the 4 straight ones (counted at p = 5: 1020 and 4).
- Mesh with p - 1 sites per side: K^p = K, K^(p-1) = (1 - S/M)^(p-1), rank(1 - K^(p-1)) = N_p
  (p = 7, 11, 13, M = 5).
- First-order operator D = m + nabla on all cells of that mesh (m = 1): D^p = m + Q nabla,
  Q = (nabla^2)^((p-1)/2) = +1, -1, 0 as u + v - 4 is a square, not a square, zero mod p.
  Fields with D psi = 0: 2 N_p; the same for m - nabla.
- Layer map: T(Y)^p and T(Y^p) have the same characteristic polynomial mod p (p = 3, 5, 7).
- Half flux: S^p is NOT S(p); (S S)^p = S(p) S(p) (p = 3, 5, 7, 11). Pairs first, then the prime.

**Half a unit of flux, all cells.**
- Two coboundary hops (vertex to face) no longer cancel: one entry of size 2 per face, from the
  far corner. General flux W: 1 - W (derived, not run for other fluxes).
- (nabla^2 + 4)^2 = 8 + S2 as arrays (S2 = double steps); vertices only: (neighbour sum)^2 = 4 + S2.
  Constraint in two-step factors: u + v = M^2 - 8 on all cells, M^2 - 4 on vertices only.
  log det (m^2 - nabla^2) = 2 x sum over waves of log(M^2 - 8 - S2), at m^2 = 0 and 1 (9 digits).
- Massless (M = 4): u + v = 8, conductor 24. Average over waves of log(8 - u - v)
  = 2.04569626821401488913 = (24/pi^2) L(2) to 19 digits (PARI, curve [0, 14, 0, 1, 0]).
  This is log det(m + nabla) per site.
- The electron at M = 2 (first draft) has the same N_p as u + v = 8 at every prime 5 to 199, and
  PARI finds the two curves joined by an isogeny. Reason not understood.
- u + v = 1 and u + v = 5 have the same count for primes 7 to 199 (M = 3: all cells and vertices only).

**Turning field, all cells** (symbolic). With M = sqrt 2 (4 + m^2):
- vertices only: det = ((M - u - v)^2 + u^2 + v^2 - 8) / 2, the first draft's constraint;
- all cells: det(m + nabla) = ((M - u - v)^2 + u^2 + v^2 - 10)^2 / 4.
- Two coboundary hops, vertex to face: X Y (R1 R2 - R2 R1), and R1 R2 - R2 R1 = k (size 1).
- Counts mod p of the all-cells constraint, p = 7..31: M = 5: 0 12 0 0 12 26 24 24;
  M = 6: 13 12 12 34 32 8 8 52. Not split into pieces; no L-function identified.
- Pattern in both gauge cases: all cells = vertices only with the constant lowered by the square of
  the vertex-to-face hop (4 for half flux; 1 for the turning field before the scaling by 2).
  Two cases only; no general argument.

**Checks on every kind of cell.** Systems with p levels on the k-cells of a periodic mesh, checked
from the (k-1)- and (k+1)-cells: protected = 1 2 1 (two dimensions), 1 3 3 1 (three), 1 4 6 4 1
(four); p = 2, 3, 5 (p = 2, 3 in four dimensions).

**Open after this.**
1. Diagrams with a fluctuating potential (matter walk plus potential walk sharing an edge): not summed.
2. The all-cells turning-field count: pieces and L-function.
3. General flux 1/Q on all cells (the analogue of M^2 - 8).
4. Why the Wilson electron at M = 2 and the massless all-cells field in half flux share an L-function.
5. Mesh/dual swap (X -> 1/X) against s <-> 2 - s: untested.

### Worked examples for the second draft (measured, 2026-12-05, `worked_examples.py`)

- Massless free field, M = 4: N_p = p - 3 - a_p with a_p = +1 (p = 1 mod 4), -1 (p = 3 mod 4), p up to 31.
  Free energy 4G/pi = 1.166244 = growth rate of spanning trees (n x n periodic: 11664, 42467328, 1562500000000 for n = 3, 4, 5).
- M = 5, constant along rows: Y = (3 - sqrt 5)/2 = 0.381966 per row; rows 0, 1, 3, 8, 21, 55, 144; modulo 11, Y = 5 or 9.
- Three steps: 1 path to (3,0), 3 to (2,1), 9 to (1,0).
- Return sum at M = 5: sum w_k / 5^(k+1) = 0.254050 = average of 1/(5 - u - v).
- L(2) at M = 5 = 0.661475; a_1..a_6 = 1, -1, -1, -1, 1, 1.
- Half flux on vertices: E^2 = 4 + 2 cos 2a + 2 cos 2b (8 x 8 mesh).
- Code on edges, two levels, n = 2, 3, 4: 8 - 3 - 3, 18 - 8 - 8, 32 - 15 - 15 = 2.
- The line, X + 1/X = 3: N_p = 2 for p ending in 1 or 9, 0 for 3 or 7 (p up to 31); sqrt 5 L(1, chi_5) = 2 log((1 + sqrt 5)/2) = 0.962424;
  determinant of the combined equation on rings of 1..6 vertices: 1, 5, 16, 45, 121, 320.
- a_p is the coefficient of q^p in q prod (1-q^n)(1-q^3n)(1-q^5n)(1-q^15n) for u + v = 5, and in
  q prod (1-q^2n)(1-q^4n)(1-q^6n)(1-q^12n) for u + v = 8 (checked p = 7..37).
- On a wave, boundary(X, Y) = I^-1 coboundary(1/X, 1/Y) I with I = left multiplication by e1e2.
