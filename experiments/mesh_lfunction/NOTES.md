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

### Ising model on the chain (measured, 2026-12-05, `ising.py`)

Spins on vertices, s = sinh 2K, t = tanh K. Loops with a half-angle turn at each corner (Kac-Ward):
det(1 - t Lambda) = (1+t^2)^2 - t(1-t^2)(X + 1/X + Y + 1/Y) (symbolic). So the Ising equation is the
free one, u + v = k, k = 2(s + 1/s), and log Z per site = log 2 + (1/2) log(s/2) + (1/2) f(k).
Mesh <-> dual is s <-> 1/s (Kramers-Wannier); k is unchanged. Critical point s = 1 is k = 4 (Catalan).

Transfer matrix on cylinders, circumference 14: 1.447138 (s = 2), 0.753991 (s = 1/2); formula the same.

| k | s | tanh K | conductor | f(k) / L'(E,0) | log Z per site |
|---|---|---|---|---|---|
| 5 | 2 | 0.618033989 (1/golden ratio) | 15 | 6 | 1.447138482 = log 2 + (45/4 pi^2) L(2) |
| 6 | 2.618033989 | 0.688500258 | 120 | 1/2 | 1.691441292 |
| 7 | 3.186140662 | 0.734237835 | 231 | 1/2 | 1.876300368 |
| 8 | 3.732050808 (2 + sqrt 3) | 0.767326988 | 24 | 4 | 2.027900673 |
| 9 | 4.265564437 | 0.792676911 | 195 | 1/2 | 2.157370691 |
| 10 | 4.791287847 | 0.812836066 | 840 | 1/8 | 2.270779002 |
| 12 | 5.828427125 (3 + 2 sqrt 2) | 0.843038997 | 48 | 2 | 2.463227113 |
| 16 | 7.872983346 | 0.881017686 | 15 | 11 | 2.760609510 |

Curve y^2 = x^3 + (k^2 - 8) x^2 + 16 x; its a_p equal the counts of u + v = k (p up to 41).
L'(E,0) = N L(E,2) / (4 pi^2). Ratios are numerical (8 digits), not proved here.
Open: a model whose sum over configurations is not already a determinant (three-state clock, Z_p flows).

### Three-state clock (Potts) model (measured, 2026-12-05, `clock.py`)

- Step of size p for any model: Z_{pL x N}(y) = Z_{L x N}(y^p) modulo p, coefficient by coefficient
  (orbits of a shift by L). Checked for 2, 3, 4, 5 states, p = 2, 3, 5, 7.
  Example, 3 states, 2 sites round: Z_1 = 6y^2 + 3y^4, Z_2 = 18 + 24y^2 + 36y^4 + 3y^8.
- Critical point y = 1 + sqrt 3: Baxter's integral = 2.0701871625766974315 (cylinders with the
  c = 4/5 correction: 2.07043, 2.07026, 2.07022 at 6, 8, 10 sites round). PSLQ at 50 digits:
  log Z per site = log 2 + (1/2) log 3 + (1/3) log(2 + sqrt 3) + (1/3)(4G/pi). Numerical, not derived;
  not checked against the literature.
- Open: off-critical three-state model (no equation known). Next idea: its series modulo primes.

### Four-dimensional mesh (measured, 2026-12-05, `ga.py`, `mesh4d.py`)

- `ga.py`: basis k-vectors as bitmasks, wedge and contraction arrays, mesh derivative on a wave in any
  dimension, optional gauge turns. For n = 1..4: nabla^2 = sum(X + 1/X - 2) on every kind of cell;
  boundary = +-I^-1 coboundary(1/X) I; I nabla(X) I^-1 = +-nabla(1/X) (the pseudoscalar, which in
  four dimensions is the handedness operator, is the exchange of mesh and dual with steps reversed).
- Massless field in 4D, u1 + u2 + u3 + u4 = 8. For p = 5..97:
  N_p = p^3 - 4p^2 + 3p - 7 - a_p(f) - 3p a_p(E), with
  f = q prod (1-q^n)^2 (1-q^2n)^2 (1-q^3n)^2 (1-q^6n)^2 (weight 4, level 6) and E the conductor-24
  curve of u + v = 8 in two dimensions. Closed 4D walks shorter than p, weighted 1/8^k, give a_p(f) mod p
  (w_k = 1, 8, 168, 5120 for k = 0, 2, 4, 6).
- 4D massless free energy (spanning-tree growth rate of the 4D mesh):
  1.999707644517312559687899304023408156922419 (two cutoffs agree to 50 digits).
- No whole-number relation found (coefficients up to 20000) between it and L(f,4)/pi^4, L(E,3)/pi^4,
  zeta(3)/pi^2, with or without log 2, log 3, L(E,2)/pi^2, G/pi, L(f,3)/pi^3. Open.
- Not done: gauge turns in 4D (the helper supports them); a field of one handedness.

### SU(2) field on the 4D mesh; the rotation at each prime (measured, 2026-12-05, `su2_mesh.py`)

- Turns (1+i)/sqrt 2, (1+j)/sqrt 2, (1+k)/sqrt 2 on directions 1, 2, 3, none on 4. Vertex to face by two
  coboundary steps = commutator of the turns (k, j, i in planes 12, 13, 23; zero in planes with 4).
- Vertex field (weight 1/sqrt 2 on direction 4): (M - u1 - u2 - u3 - u4)^2 + u1^2 + u2^2 + u3^2 = 12; M = 8 massless.
- Counts N_p, 4D, M = 8, p = 5..31: 49, 119, 1143, 1249, 3505, 5403, 9855, 21841, 27599.
  3D (no fourth direction), M = 6: 7, 9, 133, 123, 139, 261, 673, 643, 897. Not yet split into L-functions.
- Each solution with s != 0 carries a direction n = (i d1 + j d2 + k d3)/s, n^2 = 1, on the sphere
  n1^2 + n2^2 + n3^2 = -1 mod p (p^2 + p points). The count per direction is far from uniform
  (4D, p = 31: 896 of 992 directions occur, 13 to 119 solutions each).
- Curve u + v = 5: a_p = 2 sqrt p cos(theta_p); over 5130 primes mean cos^2 = 0.2470, mean cos^4 = 0.1215
  (SU(2) values 1/4, 1/8). L(Sym^2, 2) N / (pi w1 |w2|) = 1 (u + v = 5), 4 (u + v = 8).
- User's idea (2026-12-05): the L-function may be rotation-valued (bivector, su2, so3), not scalar.

### Electroweak fields on the 4D mesh, second order about the Higgs vacuum (measured, 2026-12-05, `electroweak.py`)

- Cells: Higgs phi on vertices (even multivector of an internal 3D algebra); W (bivector, acts on phi
  from the left) and B (one number, acts from the right in the e1e2 plane) on edges; F = dW, dB on faces;
  dF = 0 on volumes (primal); delta F = J on edges (dual), J the Higgs current.
- At phi = v the edge term (g/2) W phi - (g'/2) phi B e1e2 gives mass-squared eigenvalues
  g^2 v^2/4 (twice), (g^2 + g'^2) v^2/4, 0; the photon is (0, 0, g', g). Symbolic.
- Whole second-order action on a wave (20 parts per site): eigenvalues 0 (x4), k^2 (x3), k^2 + M_W^2 (x8),
  k^2 + M_Z^2 (x4), k^2 + m_H^2 (x1), k^2 = 8 - u1 - u2 - u3 - u4. Numerical, at a random wave.
- Whole-number choice g^2 : g'^2 = 10 : 3 (sin^2 theta = 3/13 = 0.2308): equations sum u = 8 (photon),
  18 (W), 21 (Z), 32 (Higgs, m_H^2 = 24). For each, -(T_p + 3) = closed 4D walks shorter than p, mod p (p = 5..61).
  Photon fully split (weight-4 level-6 form plus 3 p times the curve u + v = 8). W, Z, Higgs: the 4D piece
  is known modulo p only; expected to be a degree-4 L-function; not pinned down.
- f4(18) = 2.8775984900127218532, f4(21) = 3.0352255536129814917, f4(32) = 3.4617887814036441751.
  One-loop vacuum energy per site: photon 1.999708 + W 8.632795 + Z 4.552838 + Higgs 1.730894 = 16.916236.
- With one direction as physical time the equations are sum u = 4 + M^2 instead of 8 + M^2 (not counted yet).

### W self-interaction: a W in a W background (measured, 2026-12-05, `w_self.py`)

- The W is turned by a background rotor R as a vector, w -> R w R~ (so(3)); for the quarter-turn field
  these are quarter turns about the axes, arrays of 0 and +-1 (no sqrt 2).
- Blocks of nabla^2 on the 4D mesh (turns on directions 1, 2, 3): vertex block = hopping - 8,
  hopping = diag(u1, u2, u3) + u4 + cross-product array of d = X - 1/X; fourth-direction edges obey
  the vertex equation; space edges (9 x 9) carry an extra term from the background flux.
- Vector equation (s = M - u4): prod (s - u_a) + sum (s - u_a)(u_a^2 - 4) = 0.
  Doublet in the same background: (s - sum u)^2 + sum u^2 = 12.
- Two directions, counts N_p (p = 7..47): s = 4: 12, 12, 20, 16, 12, 20, 16, 20, 68, 8, 52, 20;
  s = 5: 7, 8, 0, 20, 8, 20, 20, 32, 52, 28, 68, 84; s = 6: 16, 8, 0, 20, 0, 28, 24, 60, 20, 36, 56, 28.
  N_p = four sums over the cubic in (u1, u2): the cubic itself is an elliptic curve (conductor 2520,
  23310, 4230 for s = 4, 5, 6, from PARI), plus sums twisted by chi(u1^2-4), chi(u2^2-4) and both. The
  twisted sums are not identified. At s = 3 the cubic has about 2p points (it breaks into pieces).
- One loop at M_W^2 = 10, 14^4 waves: vertex (ghost) 8.632997 (no background 8.632795); space edges
  25.841133 (25.898386); W total 8.604068 against 8.632795. The flux term lowers the energy by 0.0287.
- Largest hopping eigenvalue in three space directions is about 4.09 (grid estimate), not 6.

### L-functions of the W, Z and Higgs (measured, 2026-12-05, `wzh_lfunction.py`)

- Correction. The first version of this section used N_q = q^3 - 4q^2 + 3q - 7 - t_q - 3q a_q(E_M).
  That was tested only with q = p, p^2 and fails at q = p^3. The right split has 4q:
  N_q = q^3 - 4q^2 + 4q - 7 - t_q - 3 q a_q(E_M), E_M the 2D curve u + v = M, good primes = those not
  dividing 2M(M^2 - 16)(M^2 - 64). The factor 1 - t_p T + e_p T^2 - p^3 t_p T^3 + p^6 T^4 is fixed by
  q = p, p^2; counts at p^3, p^4 (p <= 19) then match it, and all roots have absolute value p^(-3/2),
  for M = 18, 21, 32. (The old t_p values listed here were off by p.)
- Higgs (M = 32), t_p for p = 11..43: 24, -92, 4, 32, -96, 12, 96, 204, -76, -456.
  Other primes: 2: 1 - 2T (by search); 3: 1 - 9T^2; 5: (1 - 5T)(1 - 6T + 125T^2);
  7: (1 + 7T)(1 - 8T + 343T^2). Conductor 5040 = 2^4 3^2 5 7, sign +1, gamma shifts (-1, 0, 0, 1):
  the functional equation s <-> 4 - s holds to 139 bits (30000 coefficients).
- Values: L(2) = 2.2084857662325186660, L(3) = 1.4345149627891528453, L(4) = 1.1631519291316477538,
  L(0) = L'(0) = 0, L''(0) = -291.92400797791771837. Curve u + v = 32: conductor 42,
  L(E,3) = 1.0810897578962317082.
- Comparison with f4(32) = 3.4617887814036441751: no whole-number relation (coefficients up to 1000,
  22 digits) among f4(32), L''(0)/2, L'(E,-1), zeta(3)/pi^2, log 2, log 3.
- Open: what number the L-value does equal. The double zero at s = 0 suggests (my reading of
  Beilinson's conjecture, not computed) that L''(0) is a product-type combination of two integrals
  over the mesh waves, f4 being one of them. W and Z: conductor and bad factors not done.

### The massless tadpole in 4D is an L-value (measured, 2026-12-05, `mesh4d.py` D)

- G(8) = average of 1/(8 - u1 - u2 - u3 - u4) over waves (the propagator back to its starting
  vertex; the 4D Watson integral) = 0.15493339023106021408483720810737509 = (3/pi^2) L(f, 2),
  f = eta(t)^2 eta(2t)^2 eta(3t)^2 eta(6t)^2, the form whose a_p count u1+u2+u3+u4 = 8. 32 digits.
- Same test for the Higgs, G(32) = 0.03149930206082870658 against L(2) pi^j of its degree-4
  L-function (also with the first three derivatives of G): no relation.
- Not checked: whether G(8) = (3/pi^2) L(f,2) is in the literature.

### The massless vacuum energy in 4D is an L-value (measured, 2026-12-05, `mesh4d.py` C)

- f4(8) = average of log(8 - u1 - u2 - u3 - u4) = 1.99970764451731255968789930402
  = 162 L(f,4)/pi^4 + (14/3) zeta(3)/pi^2, same f. PSLQ at 40 digits returns [-3, 486, 0, 14]
  on (f4, L(f,4)/pi^4, L(E,3)/pi^4, zeta(3)/pi^2); L(E,3) does not enter.
- The earlier "no relation" entries for f4(8) in these notes were wrong: the L-values had been
  read out of PARI at 19 digits. They are now evaluated inside PARI at 45.
- Still unmatched: the massive cases (W, Z, Higgs), where the L-function has degree 4.

### W and Z L-functions completed (measured, 2026-12-05, `wzh_lfunction.py --all`, about 5 minutes)

- Primes dividing M are bad (the first pass treated them as good; the functional equation failed).
  Their factors come from the exact recurrence of the raw counts over p^k elements (k up to 12 at 3):
  3 | M: (1 - 3T)(1 + 4T + 27T^2); 7 | 21: (1 - 7T)(1 - 24T + 343T^2).
- At 2 with M odd the counts over 2^k elements (k <= 17) give a full degree-4 factor
  1 + T - 2T^2 + 8T^3 + 64T^4: 2 is a good prime for the Z. With M even the counts have no part of
  the right size; the factor is 1 for the W and 1 - 2T for the Higgs (found by search).
- W (M = 18): conductor 480480 = 2^5 3 5 7 11 13, sign -1; functional equation to 135 bits.
  L(2) = 0, L'(2) = 6.5628008531116472538, L(3) = 1.0575820537063389478, L(4) = 1.0065927773443896219.
- Z (M = 21): conductor 672945 = 3 5 7 13 17 29, sign -1; functional equation to 137 bits.
  L(2) = 0, L'(2) = 4.7842039598944947433, L(3) = 0.86040053103403224456, L(4) = 0.92775921308435808595.
- Higgs for comparison: sign +1, L(2) = 2.2084857662325186660.
- Comparison with f4(18), f4(21) and the tadpoles G(18), G(21): same searches as for the Higgs,
  no relation.

### Prime refinement with interactions (measured, 2026-12-06, `refinement_tests.py`)

- Digits: Z(p^k L) = Z(p^(k-1) L) with y -> y^p, modulo p^k, coefficient by coefficient, for the
  three-value model (strips 2 and 3 round) and the 3D Ising model (slabs 2x2, 2x3); p = 2, 3, 5,
  k up to 3. All 32 cases hold.
- Ising, own variable t = tanh K: S(t)/S(t^p) mod p is rational ((1+t^2)^(2p-2) times it is a
  polynomial of degree <= 4(p-1)), p = 3, 5, 7, 11, and its value at t0 is a_p of u + v = k(t0)
  (p = 7: 4 points, p = 11: 8 points). Cutting S at order p in t does not give a_p; nor does
  (cut at p^2)/(cut at p) for p = 11, 13.
- The loop series E(t) = 4t^4 + 12t^6 + 36t^8 + 120t^10 + 448t^12 + ... (no solution needed):
  E(t)/E(t^p) mod p has no recurrence of length < 84 in 167 terms, p = 3, 5, 7, 11.
- Reading: the refinement rule itself holds for unsolved models, but it fixes low digits only. Getting
  a_p needs the right series, and so far the right series comes from the solution. Not an exact
  result out of reach of other methods. Related published work: series of unsolved lattice models
  reduced modulo primes (Guttmann, Maillard and others, Ising susceptibility); not checked in detail.

## The plane cell by cell (`plane_grades.py`)

Multivector per site (vertex number, edge vector, face bivector), field equation (1 + nabla) psi = source,
(1 - nabla)(1 + nabla) = 5 - u - v. E = curve of the plane free field, conductor 15.

- nabla^2 = u + v - 4 on every grade, so the free energy is the same on vertices, edges, faces: (45/2 pi^2) L(E,2).
- Every response (source on one cell, value on another) is a whole-number sum of lattice Green values G(a,b).
- Same cell, same site (vertex->vertex, face->face): G(0,0) = L(E_-4, 1)/(2 pi), E_-4 the twist of E by -4
  (conductor 240), 40 digits. Not a rational multiple of L(E,1)/pi (that is the other, real period).
- Vertex->edge at the same site: (1 - G(0,0))/4.
- Across a face, G(1,1) = (17 G(0,0) - 6 eta/pi)/24, eta the second-kind period of E: a third number, not an L-value.
- So s = 1 and s = 2 do not split by grade. s = 2 (top) goes with the free energy; s = 1 (centre) with responses,
  as in 4D (free energy at L(f,4), tadpole at the centre L(f,2)).

## Tilted grids: refinements that scale and turn (`tilted_grids.py`)

Idea under test (user's question, 2026-12-06): the refinements in the L-function are even multivectors
(scale and turn), a + b e12 on the plane, quaternions in 4D. Z(L) = product over patterns repeating on L.

- Plane, c = 5, tilted grids of p = 5, 13, 17, 29 cells: Z = 6^4, 131^4, 596^4, 55681^4 (a fourth power: the
  quarter turn maps the grid to itself). Mirror image gives the same Z. Z(tilted) Z(mirror) divides Z(p x p).
- One step of p cells leaves Z unchanged mod p: holds for tilted steps, and equally for sheared and stretched
  steps at any prime (36 of 36). So Fermat's trick does not single out the tilted grids.
- Solutions mod p on the grid of p + 1 sites (x^(p+1) = 1) = those on p - 1, plus 4: same a_p, no sign flip.
- The vertex response G(0,0) matches the twist by -3 as well as by -4 (plane_grades run), so the sign pattern
  of the twist is not tied to the quarter turn. That link is withdrawn.
- Massless plane (classical): (1/4) sum over all a + b e12 of (cells)^-s = zeta(s) L(chi_-4, s); spanning-tree
  growth = (4/pi) L(chi_-4, 2). Here the L-function is literally the list of tilted grids.
- 4D massless, quaternion grids of p^2 cells, p = 5, 7, 11, 13: p + 1 right and p + 1 left grids; every pattern on
  them has squared length 0 mod p; Z (trivial pattern left out) = p^24 * 2^16 (p = 5), 7^40 * 13^8 (p = 7).
  No relation to a_p(f) found (cofactor is 1 mod p on every grid).

## Two readings of mass (`mass_tests.py`)

- Hidden direction (2b): conductors of x + 1/x + y + 1/y = 4 + m^2 for m^2 = 1..12: 15, 120, 231, 24, 195, 840,
  1155, 48, 663, 840, 3135, 15. The loop masses 1-4 are not simpler as a group (m^2 = 3 gives 231; 8 and 12 give
  48 and 15). m^2 = 1 and m^2 = 12 share conductor 15. Reading not supported by this test.
- Tie to the dual (3c), triangular mesh / honeycomb: with plain mass, det(D + m) = (m^2 + 6 - T)(m^4 + 6m^2 + 6 - T),
  T = sum of the six neighbour steps (vertex part and triangle part). With equal cell weights the swap J
  anticommutes with D, so the tied mass gives exactly the same equations. With true cell sizes it does not, and
  the tied mass adds factors 6 + 9m^2/4 - T and 6 + 3m^2/8 + m^4/256 - T: the same kind of equation, only the
  constant moves. No new equation from this reading.

## The library (`meshga.py`, checks in `meshga_check.py`)

Mesh(n, time) for n = 1..5 with optional time directions; multivectors with whole-number parts; Constraint
K = interior + boundary + mass (mass as a number, or as the volume element I); count(con, p) and
count(con, p, q) (modulo a multivector q of norm p: fields counted up to (anything) q); grids and Z.

- Recovers: line c = 3, plane c = 5 (two independent fields per pattern), 4D massless count law (p = 5..13).
- In every dimension 1..5, with or without a time direction: I nabla(X) = +- nabla(1/X) I. The volume element
  carries the mesh constraint to the dual's, with every step reversed.
- Correction: (nabla + m I)^2 is NOT nabla^2 - m^2 on the mesh (true only when steps and reversed steps agree).
  Mass as the volume element gives a new equation; plane: (u + v - 4)^2 - m^2 (u(u-2) + v(v-2)) + m^4 = 0.
- With a time direction and plain mass the plane's equation is u_space - u_time = m^2.
- Withdrawn: counts "modulo q = a + b e12" (3, 3, 11 at p = 5, 13, 17). Multiplying the field by q from the right
  does not commute with the constraint, so that quotient was not a legitimate operation.
- What does hold (n = 2, 3, 4, massless constraint N): right multiplication by the volume element satisfies
  R_I N(X) = -N(1/X) R_I. With mass (either kind) this gives R_I K(X, m) = -K(1/X, -m) R_I: multiplying by I maps a
  solution on the mesh to one on the dual, steps reversed and the sign of the mass flipped. A bivector such as e12
  has no such relation in 3D or 4D. So a "prime multivector" has to be built from 1 and I, and dividing by it mixes
  the mesh with its dual.

## Each prime as a turn (`angles.py`)

Each prime acts on the solutions as one operation, the count is its trace; its eigenvalues give angles.
- Plane (c = 5) and 4D massless: one angle per prime (e.g. plane 77.1, 90.0, 127.1 deg at 5, 7, 11).
- W, Z, Higgs: two angles per prime, all real at every good prime tried (true turns in 4D, eigenvalues of size
  p^(3/2)). The 4D turn does not split into two plane turns with whole-number counts (W, Z: 2 of 9 primes;
  Higgs: 0 of 9), nor into left and right turns that are whole-number counts (0 of 9 for each).
  So it is a genuine 4D turn, not two plane turns put together.
- Angles depend only on M mod p (Z and Higgs agree at p = 11, where 21 = 32 mod 11).

## Test set and references (agreed 2026-12-06)

| # | Test | Reference value | Source |
|---|---|---|---|
| T1 | free fields, any dimension | direct sum over patterns on a small mesh (8^d) | our own brute force |
| T2 | 4D one-loop tadpole on the mesh | Z0 = 0.154933390231060214... (known to ~400 digits; "no closed form known" in 2008) | Capitani, Lattice perturbation theory, hep-lat/0211036; Laporta, arXiv:0803.1007 |
| T3 | 2D Ising free energy | Onsager's exact formula | Onsager, Phys. Rev. 65 (1944) 117 |
| T4 | 2D gauge fields, plaquette | U(1): I1(b)/I0(b); SU(2): I2(b)/I1(b) (exact, any lattice size; check the b convention) | e.g. hep-lat/9806017 |
| T5 | 3D Ising transition | K_c = 0.221654626(5) | Ferrenberg, Xu, Landau, Phys. Rev. E 97 (2018) 043301, arXiv:1806.03558 |
| T6 | electroweak one loop | B0, C0 functions; W loop in Higgs -> two photons, as mesh spacing shrinks | LoopTools (Hahn, hep-ph/9807565); Djouadi, hep-ph/0503172 |

Note: our 4D formula G = (3/pi^2) L(f,2) is a closed form for Z0. Searches found no prior closed form; check further
before claiming it (Laporta 2008 reduces Z0 to a triple elliptic integral).

## Comparison against references (`compare.py`, `references.py`; 24 of 24 pass, under a minute)

- Field count (rank of K, meshga) = fast count, in 1D to 4D, with and without a time direction.
- L-function coefficients read from meshga counts, primes < 200: line (5/p); plane c = 5, a_p = p - 3 - N_p
  (curve of conductor 15); massless plane, p - 3 - N_p = (-4/p); 4D massless, the eta product; W, Z, Higgs agree
  with the earlier count law.
- Values: L-value formulas = averages over patterns on the infinite mesh (Bessel integrals, no primes) to 30 digits,
  for line, plane (c = 4, 5) and 4D (free energy and Z0). Z0 agrees with the published digits.
- 2D Ising: mesh/L-value = Onsager's formula at sinh 2K = 2 and at the transition.
- B0: our formula agrees with published LoopTools output. The bubble on the 4D mesh tends to the continuum
  B0(0; W, H) - B0(0; Z, Z) as the spacing shrinks: difference 4e-5 at spacing^2 = 4^-9, falling about 3.5x per step.
- Not built yet: gauge fields (T4), 3D Ising (T5), electroweak diagrams beyond the bubble.

## Gauge fields in meshga (T4 in compare.py; 32 of 32 checks pass, 90 s)

- A rotor on every edge (U(1): rotors in one plane; SU(2): unit rotors of Cl(3)); face flux = product of the
  rotors around the face; Wilson action beta * (scalar part of face rotor); Metropolis by checkerboard.
- 2D plaquette on a 16 x 16 periodic mesh agrees with the exact I1/I0 (U(1)) and I2/I1 (SU(2)) at beta = 1, 2, 4,
  within 3 standard errors (errors about 0.001).
- GaugeConstraint: the constraint in a fixed background of turns, for counting; equals ga.nabla with turns.
  Quarter turns about two axes (flux through every face), mass 1: patterns 6, 4, 8, 4 at p = 5, 7, 11, 13.
- Open: how the prime-counting method applies to the interacting gauge field (the Monte Carlo is only the check).

## Loop with two propagators from prime counts (T7 in compare.py)

- At zero outside momentum the loop is a difference of tadpoles: B(A, B) = (G(A) - G(B))/(B - A).
- Plane: for every mass tried (c = 5..10) the tadpole is G(c) = q L(E_c twisted by -4, 1)/pi, E_c the curve whose a_p
  are the mesh counts, q = 1/2, 1/2, 1/4, 1/2, 1/4, 1/8 (found by matching, not yet predicted). So the loop with two
  masses comes from prime counts; agrees with the direct sum to 15 digits (c = 5,7; 6,9; 8,10).
- 4D with mass (Higgs, M = 32, L-function of degree 4 with functional equation to 193 bits): the tadpole is not a
  rational combination of L(2)/pi^k (k = 1, 2, 3), L(E_M, 1)/pi, L(E_M twisted by -4, 1)/pi, L(E_M, 2)/pi^2, 1/pi^2.
  Expected reading (not verified): for a degree-4 L-function the s = 2 value is a 2 x 2 determinant of periods, so
  it should match a pair of loops (e.g. the tadpole and the equal-mass loop -dG/dm^2, over two cycles), not one.

## Tilted refinement as a map on solutions (`tilted_refinement.py`) -- negative

lambda = a + b e12 acting on patterns modulo p, (x, y) -> (x^a y^-b, x^b y^a) (a permutation of patterns, since
a^2 + b^2 = p is prime to p - 1). Plane c = 5, both kinds of mass, p = 5..41: the map keeps 0, 4 or 12 solutions,
no pattern, same for lambda and its mirror. Reason: straight refinement works because raising to the power p
respects addition modulo p, (x + 1/x)^p = x^p + x^-p; the tilted map mixes directions and does not. So in this
form a prime multivector cannot act as a refinement of the counts. It can enter only through the number system
(Z[e12] modulo lambda, i.e. whether p splits), or through a constraint that uses the volume element as a number.

## A mass where the counts are prime multivectors (`rotation_mass.py`)

- Tilted refinement as a map on solutions fails at generic mass (above). Looking instead for masses where the plane's
  curve has a quarter-turn symmetry: j(c) = (c^4 - 16c^2 + 16)^3 / (c^2 (c^2 - 16)) equals the quarter-turn value
  only at c^2 = 8 (inside the band) and c^2 = 32, i.e. c = 4 sqrt 2, m^2 = 4 sqrt 2 - 4. No rational mass works.
- At c = 4 sqrt 2, p < 200 with sqrt 2 mod p: a_p = 0 for p = 7 mod 8 (primes that stay prime as multivectors);
  for p = 1 mod 8, a_p = +-2a where p = a^2 + b^2, a odd: a_p = lambda + lambda-bar for the prime multivector
  lambda = a + b e12 (one sign choice). E.g. 41 = 5^2 + 4^2, a_p = 10; 97 = 9^2 + 4^2, a_p = 18.
- So at this mass each prime acts on the solutions as its own prime multivector. Open: the sign rule, primes where
  sqrt 2 does not exist, where sqrt 2 comes from geometrically, and the free energy at this mass.
- Free energy at c = 4 sqrt 2: f = 16 L(E64, 2)/pi^2 = 1.6586644983819140890494961931594832 (agrees to 40 digits),
  E64: y^2 = x^3 - 44x - 112 (conductor 64, the quarter-turn curve twisted by 8). Its L-function is a sum over
  prime multivectors a + b e12. Probably known: the quarter-turn (CM) cases of this family were treated by
  Rodriguez-Villegas (1999); this entry not yet found.

## 4D: no mass with simple counts (`scan4d_masses.py`)

- u1 + u2 + u3 + u4 = M for whole M = 9..80 (primes < 48): the degree-4 count t_p never vanishes, and splits into two
  plane turns at 0 to 4 of 7 to 12 primes (no mass where it always splits).
- M^2 = 1..1599, not a square (primes < 140 with sqrt(M^2) mod p): t_p never vanishes on a class of primes.
- So the 2D phenomenon (a mass where the counts are prime multivectors) does not occur for the 4D scalar equation.
  At M^2 = 32 only the 2D piece E_M of the 4D count is built from prime multivectors; the degree-4 piece is not.
  The scalar equation only sees the four axes, not the 4D mesh's turns; a field with turns in its equation
  (GaugeConstraint) is the place to look next.

## Mass written with the volume element (`volume_mass.py`)

- Plane: (u + v - 4)^2 - m^2 (u(u-2) + v(v-2)) + m^4 = 0 (from meshga, symbolic). At long wavelengths the same as
  plain mass; differs at the mesh scale. At m = 1: (u - 3)(v - 3) = 1/2, the same form as the Wilson-electron row
  (which had c = 2).
- Counts (meshga field count), p = 7..157: patterns = p - a_p(E) - 3 - 4 (5/p), E of conductor 42
  ([1,1,1,-104,101]); (5/p) is the line's character.
- Free energy 1/2 avg log det K = 1.25339511058608726436612443851 (direct sum agrees). No relation with L(E,2)/pi^2,
  log 2, log 3, log of the golden ratio, the line's L(2), or twists of E by -3, -4, 5, -7, +-8, 12, -24, 21, -20.

## Mesh and dual as two fields, mass as the coupling (`dual_mass.py`, meshga DualPair)

- Partner coupling (each cell to its dual partner at the same place, strength g): det K = (u + v - 4 - g^2)^4.
  Exactly the plain massive field with m = g; counts equal the plain plane (p = 5..59). Mass = the tie between
  each cell and its dual partner.
- Neighbour coupling (each cell to the four dual cells of its kind half a diagonal away, strength g):
  16(u + v - 4) = 16 g^2 (2 + u)(2 + v). At g = 1/4 (plain average of the four neighbours): (u - 14)(v - 14) = 128,
  long-distance mass^2 = 4/3, and the curve is y^2 = x^3 - 4x (conductor 64, quarter-turn symmetry): a_p = 0 at
  p = 3 mod 4, counts built from prime multivectors. Same L-function as the plain plane at c = 4 sqrt 2.
  Other strengths (1/3, 3/5, 1, 2, 1/8) give curves without the symmetry; g = 1/2 has it but no long-distance mass.
- Free energy at g = 1/4: avg log((u-14)(v-14) - 128) = 4.11880737038855050155407487986; no relation with the
  conductor-32/64 quarter-turn L(2)/pi^2, log 2, log 3, log(1 + sqrt 2), Catalan/pi.

## Partner coupling in 2 to 5 dimensions (`dual_mass_nd.py`, meshga DualPairN)

- Mesh and dual as two fields, each cell tied to its dual partner (cell times the volume element, same centre)
  with strength g. Counts modulo p equal the plain massive field sum_i sig_i (u_i - 2) = g^2 in every case run:
  n = 2, 3, 4 (g = 1, 2, 3) and n = 5 (g = 1), with and without a time direction; primes up to 37 (2D),
  23 (3D), 11 (4D), 7 (5D). So in every dimension, mass is exactly the tie between the mesh and its dual.
- Consequence: the W, Z and Higgs equations are this coupling at g^2 = 10, 13, 24; the counts and L-functions are
  the same as before, so this reframes the masses but gives no new values.

## Neighbour coupling in 4D (`neighbour_nd.py`, meshga NeighbourPairN)

- Each cell linked to the 16 dual cells of its kind half a diagonal away, averaged (g = 1/16). Reduced equation
  sum_i (u_i - 2) = prod_i (2 + u_i)/256 (field count = reduced count at p = 5, 7). Long-distance mass^2 = 4/3.
- Counts p = 5..61: no quarter-turn pattern. Split into pieces (sums of prod chi(u_i^2 - 4) over the equation), the
  genuinely 4D piece (|S| = 4) is -11, -10, -25, 162, -244, -116, 85, ... at p = 5, 7, 11, 13, 17, 19, 23: not zero at
  primes 3 mod 4. The 2D effect does not carry over at the averaged strength. Other strengths not scanned.

## The DSTA electron on the 4D mesh, neutral and charged (`electron4d.py`, `electron4d_equation.py`)

- Hestenes form, nabla psi I sigma3 = m psi gamma0 with psi even: on the mesh it does NOT square to the plain mass
  equation (counts 61, 169, 1362 against 57, 188, 729 at p = 5, 7, 11). Reason: right multiplication does not
  commute with the mesh derivative, whose interior part steps forward and boundary part backward. The DSTA note's
  layered meshes and partner pairing are its way round this; not reproduced here.
- Whole-multivector form, (nabla + m) psi = 0 (16 parts): uncharged counts equal the plain equation.
- Charged, half a unit of flux through every face of the 1-2 plane (edge turns -1 on alternate rows), signature
  (+,-,-,-): the equation is
      (u0 - u3 - m^2 + 4)^2 = U1 + u2^2 + 6,        U1 = X1 + 1/X1 for the two-site step along direction 1,
  checked against the field count at p = 5, 7, 11 (50, 234, 570). In the flux plane, nabla^2 has eigenvalues lam
  with (lam + 4)^2 = U1 + u2^2 + 6 (symbolic). The plain charged-particle guess has 2 in place of 6; the extra 4
  is the flux acting on the multivector's parts.
- So charge does put the turns into the 4D equation: one step term is squared and one direction is doubled.
  Not yet done: the counts' structure (pieces, L-function) and values.

## Placement of gauge turns and mass, the plane with half flux (2026-12-06, `placement2d.py`)

Field on all cells, K = interior + boundary + mass, turns of +1/-1 on edges, flux -1 through every face,
2 x 2 block, counts over the two-step factors.
- Gauge test (three sets of turns, same flux, p = 5..13): turns in the interior sum only FAIL, in the
  boundary sum only FAIL, in both PASS. Same for scalar and volume-element mass.
- Mesh <-> dual swap (X -> 1/X): same counts, both masses, m = 0, 1.
- Scalar mass m (vertices, grade 0): det K = ((4 + m^2)^2 - 8 - u - v)^4. One equation u + v = c.
  a_p = p - 3 - N_p matches the curve y^2 = x^3 + (c^2/4 - 2) x^2 + x for p up to 59.
  Free energy per site f = average of log(c - u - v):
    m = 0: c = 8,  conductor 24,    f = 24 L(2)/pi^2 (known from before)
    m = 1: c = 17, conductor 4641,  f = (4641/96) L(2)/pi^2   (ratio 1/96 to 15 digits)
    m = 2: c = 56, conductor 10920, f = (10920/256) L(2)/pi^2 (ratio 1/256 to 15 digits)
- Volume-element mass m (faces, grade 2): det K = Q^2 with s = u + v and
  Q = (m^2-1)^2 s^2 - 2 (m^6 - 3 m^4 - 4 m^2 + 8) s + (m^4 - 4 m^2 + 8)^2  (fitted from exact determinants).
  Two values of s, joined by sqrt(m^4 - 8 m^2 + 8). m = 1: one value, s = 25/4, counts match, conductor
  1230, law holds, but f pi^2/(N L(2)) = 0.011002717... is not a simple fraction. m = 2: needs sqrt(-2);
  solutions only at p = 11, 17, 19 (of p up to 37), the primes where -2 is a square.
- J: with a fixed background there is no separate J to place; in a linear model the source is the mass
  term (J = m^2 A on the same cells as A). A J built from the matter field makes the problem non-linear.

## The same placement in 4D (2026-12-06, `placement4d.py`)

All 16 kinds of cell, turns on edges used in both sums, mass on vertices, half flux.
- Gauge test (p = 5, 7; flux in plane 0-1): turns in both sums PASS for every re-gauging tried; interior-only
  and boundary-only FAIL (e.g. 77 against 34 patterns at p = 5). Some re-gaugings do not tell them apart.
- Reduced equations, each equal to the field count at p = 5, 7 (m = 0, 1). U = two-step factor in a flux
  plane, u = one-step factor elsewhere:
    one plane (0-1), all space:  (m^2 + 8 - u2 - u3)^2 = 8 + U0 + U1
    one plane, direction 2 time: (m^2 + u2 - u3 + 4)^2 = 8 + U0 + U1
    two planes (0-1, 2-3):       sqrt(8 + U0 + U1) +- sqrt(8 + U2 + U3) = +-(m^2 + 8)
  So the flux plane enters only through w^2 = 8 + U0 + U1, the plane's own half-flux equation (u + v = w^2 - 8).
- Pieces of the one-plane count, p up to 73: S1 (flux plane alone) is of size p, T (all four directions) of
  size p^1.5, as a weight-3 and a weight-4 object would be. S1 + p (1 + (2/p)) stays within 2p but is not zero
  on the inert primes of any field tried (so not a quarter-turn-type form), and no named L-function was matched.
- Status: placement and equation settled in 4D; the law for the counts is not found (same wall as the
  uncharged massive 4D case: four numbers per prime).

## Right multiplication as a half-step slide; Hestenes' equation on the mesh (2026-12-06, `slides.py`)

Slide S_j: right multiplication by e_j, with the cell moved half a step along j (vertex -> edge ahead,
edge -> vertex at its far end). On a pattern the entries that cross a site carry 1/x_j. Symbolic, 4D, + - - -:
- S_j commutes with nabla (all four directions); S_i S_j = -S_j S_i; S_j^2 = sigma_j / x_j (two slides = one step).
- Hestenes, uncharged, psi even (8 parts): K psi = nabla S(I sigma3) psi - m S(gamma0) psi. I sigma3 = -e23 in the
  library's labels (the spin plane, directions 1 and 2), S(I sigma3)^2 = -1/(x1 x2).
  det K = Q^4 exactly (three numeric points), with
      Q:  sum_i sig_i (u_i - 2) = - m^2 x1 x2 / x0
  = the plain mass equation (correct sign, k0^2 = k^2 + m^2 near x = 1) times a step factor x1 x2 / x0.
- The step factor is the mismatch between where the two sides land: S(I sigma3) moves psi by (e1 + e2)/2,
  S(gamma0) by e0/2. It goes to 1 on a fine mesh but breaks the mesh <-> dual symmetry (x -> 1/x).
- Earlier failure explained: the old run moved an edge back to its own vertex instead of on to the next one.

## Mass term as one trivector; cells labelled by their centres (2026-12-06, `trivector_mass.py`)

Hestenes' equation rewritten: nabla psi = m psi T, T = g0 g1 g2 (T^2 = -1), psi even, 4D, + - - -.
- A. Corner labels (factor x_i per whole step), T as the slide S0 S1 S2: S_T^2 = -1/(x0 x1 x2), and
  det K = (sum sig_i (u_i - 2) + m^2/(x0 x1 x2))^4 (two numeric points). Still a leftover factor.
- B. Centre labels: the value on a cell with directions a carries prod_{j in a} y_j, with y_j the factor per
  half step (x_j = y_j^2). Exact, symbolic:
    nabla = sum_i (y_i - 1/y_i) g_i   (plain left multiplication: interior and boundary sums merge)
    slide S_j = (plain right multiplication by g_j) / y_j
  With the mass term as plain right multiplication by T:
    det K = (sum sig_i (y_i - 1/y_i)^2 + m^2)^4   (two numeric points)
  and sum sig_i (y_i - 1/y_i)^2 = sum sig_i (u_i - 2). So the constraint is the plain mass equation, no
  leftover factor. The equation is k psi = m psi T with the vector k = sum (y_i - 1/y_i) g_i.
- Not done: counts in the y variables (x = y^2 covers only the squares modulo p); the gauge field.

## Counts for the centre-label Hestenes equation (2026-12-06, `trivector_count.py`)

k psi = m psi T, patterns in the half-step factors y_i, m = 1, signature + - - -.
- Field count (8 x 8, even -> odd) = count of sum sig_i (y_i - 1/y_i)^2 = -m^2 at p = 5, 7, 11:
  96, 448, 1248 patterns, 4 fields on each.
- Counts in y, p = 5..29: 96, 448, 1248, 656, 3456, 4960, 9216, 24960 (all multiples of 16). The plain equation
  in whole-step factors x gives 70, 176, 1056, 1593, 3760, 5248, 10208, 21232: different, as x = y^2 reaches
  only the squares.
- With w = y - 1/y the constraint is a quadric, w0^2 - w1^2 - w2^2 - w3^2 = -m^2, and each w carries the weight
  1 + chi(w^2 + 4). Pieces by number of directions carrying chi are in the script's output (p up to 59).
  No law looked for yet.

## Rules in the counts of the centre-label Hestenes equation (2026-12-06, `trivector_law.py`)

N^y = sum over subsets S of the four directions of R_S, R_S = sum over solutions x of the plain equation of
prod_{i in S} chi(x_i) (chi = square/non-square sign mod p; x = y^2). t = time direction, s = a space direction.
m = 1, all primes 7..97 except 13 (exceptions expected at primes dividing 3, 5, 13), e = chi(-1):
- R_s = e R_t, R_ss = e R_ts, R_sss = e R_tss.
- R_tsss = -16 e p.
- R_tss = e p [A3(4 - m^2) + 3 A3(-m^2) + 3 A3(-m^2 - 4) + A3(-m^2 - 8)], A3(K) = sum_a chi(a (a + 4)(a + K)).
- R_ts = p [2 A4(m^2) + A4(m^2 + 4) + A4(m^2 - 4)] - 4, A4(K) = sum_a chi(a (a + 4)(K - a)(K + 4 - a)).
  (A3, A4: elliptic curves, one angle per prime each.)
- No rule for R_() (the plain 4D massive count, the old wall) or R_t (a new piece of the same kind; too large
  to be a single weight-4 form: |R_t| reaches 5.5 p^1.5).
- So N^y = R_() + (1 + 3e) R_t + (terms with rules).

## Mirrored-pair test of the two angles per prime (2026-12-07, `mirrored_pair.py`)

Idea (from STA): Spin(4) = SU(2) x SU(2), and the volume element swaps the two halves like complex conjugation,
so the left and right halves of each prime's 4D turn might be a conjugate pair r +- q sqrt(d), one d for all primes.
Test on W, Z, Higgs (M = 18, 21, 32), 9 good primes each, halves 2 cos((th1 +- th2)/2) scaled by p^(i/4), p^(j/4)
(i, j = 0..6, both orders): conjugate pair at 0 of 9 primes for every mass and every scaling.
Reason (algebra): with equal scaling the sum of the halves squared is p^(3/2)(2 + e/p^3) + 2t, irrational unless
e = -2 p^3; mirrored halves of equal weight need even total weight, and these L-functions have odd weight 3
(eigenvalues of size p^(3/2)). Together with the earlier tests (two plane turns; left x right with whole-number
halves), the SU(2) x SU(2) split does not show in the counts of the scalar 4D massive field.

## 4D massive field: L-value = cross-product of periods (2026-12-07, `periods4d.py`)

The tadpole G(M) = average of 1/(M - u1 - .. - u4) = y0(z)/M, z = 1/M^2, y0 = sum w_n z^n (w_n closed walks).
y0 satisfies an order-4 equation (fitted to the w_n, exact):
  [th^4 - 4z(2th+1)^2(5th^2+5th+2) + 256z^2(th+1)^2(2th+1)(2th+3)] y = 0,  th = z d/dz,
singular at z = 1/64, 1/16 (M^2 = 64, 16: the bad primes). Order 4 = degree of the L-function. Frobenius solutions
at z = 0: y0 (the tadpole), y1, y2, y3 (with log z, log^2 z, log^3 z). Cross-products W_ij = y_i th y_j - y_j th y_i.
- Higgs (M = 32, sign +1): L(2) = -(pi^2/32) W02, to 70 digits. W02 = c0 + W01 log z (no log^2 term), with
  W01 = 1.0366302991575988925..., c0 = 0.024849150899132986512..., log z = -10 log 2.
- W (M = 18) and Z (M = 21), sign -1 so L(2) = 0: L'(2) and L(3) match no combination of the W_ij (split by powers
  of log z, plus log 2, 3, 7 times W01; coefficients up to 2000, 19 digits). Expected to need a different kind of
  quantity (as L'(E,0) in 2D needs a log-type quantity rather than a period).

## 4D massive field: free-energy tests for W, Z (and Higgs as control) (2026-12-07)

- `freeenergy4d.py`: L'(2) against cross-products of the free-energy family F_k (integrals of the y_k) with the
  loop family (y_k, th y_k), groups of 1 to 3, powers pi^-4..4, coefficients up to 3000, 17 digits: no relation for
  Higgs (control, L'(2) = -0.9549), W or Z.
- `freeenergy_lvalues.py`: free energy f(M) against L(4)/pi^4, L(3)/pi^2, L(E_M,3)/pi^2, L(E_M,2)/pi^2, zeta(3)/pi^2
  and logs, groups of 1 to 4 (E_M: the curve u + v = M, conductors 42, 1848, 1785). Higgs at 38 digits: none.
  W, Z at 18 digits: three hits with 4-digit coefficients in groups of 4, which is what chance gives at that
  precision (the W, Z L-values are only good to about 20 digits); not counted.
- Free energy as entropy: D = m^2 + Laplacian (m^2 = M - 8), so det = weighted number of rooted spanning forests
  (each tree weight m^2; matrix-forest theorem). Free energy per site = log of that count per site.

## W, Z with 400,000 coefficients (2026-12-07, `wz_precise.py`)

L-functions good to about 60 digits (functional equation 247 and 246 bits); values in `lvalues_W.json`, `lvalues_Z.json`.
L'(2) and L(3) against groups of up to three of {cross-products y_i th y_j - y_j th y_i split by powers of log z,
W01 log q for q = 2, 3, 5, 7, 11, 13, 17, 29}, times pi^-4..4, coefficients up to 10^5, 38 digits: no relation for
W or Z. The Higgs-shaped formula does not carry over to the sign-minus cases; precision is no longer the limit.

## M = 32 identity: literature and precision (2026-12-07)

- Precision: L(2) + (pi^2/32) W02 = -1.8e-114 at 115 digits (80,000 coefficients, functional equation 365 bits).
- Literature (searches, abstracts only): L-values equal to period combinations are Deligne's conjecture. For one-parameter
  Calabi-Yau threefold families it has been checked numerically (Yang, "Deligne's conjecture and mirror symmetry",
  arXiv:2001.03283; Candelas, de la Ossa, Elmi, van Straten, arXiv:1912.06146, at rank-two attractor points;
  Bonisch, Klemm, Scheidegger, Zagier, arXiv:2203.09426, at conifold points). The 4D hypercubic lattice Green
  function's order-4 equation is a known Calabi-Yau operator (Guttmann, arXiv:1004.1435). No source found that
  states this identity for the 4D lattice family. So: likely a new instance of a known phenomenon, not a new phenomenon.

## Mass as a limit of ratios on the 4D mesh (2026-12-12, `mass_limit4d.py`)

Free massive field, constraint u1 + u2 + u3 + u4 = M. Along one axis it reduces to y + 1/y = M - 6, larger root x.

A1. Mesh response along an axis, G(r) = int e^{-Mt} I_r(2t) I_0(2t)^3 dt. At M = 32 (x = 13 + 2 sqrt 42 = 25.9615):

| r | 16 | 32 | 64 | 128 | 256 |
|---|---|---|---|---|---|
| G(r)/G(r+1) | 28.847 | 27.433 | 26.619 | 26.276 | 26.116 |
| r (ratio/x - 1) | 1.78 | 1.81 | 1.62 | 1.55 | 1.52 |

The ratios converge to x; the last row approaches 3/2 (the 4D spreading factor r^{-3/2}). Coarse quadrature
breakpoints gave a wrong value at r = 64; fixed with breakpoints every 0.5 up to t = 60. M = 18 the same (x = 11.916).

A2. Counts of y + 1/y = M - 6 modulo p (primes to 20000) repeat with period q = 168 (M = 32) and 140 (M = 18).
The L-function built from the counts gives L(1) = 1.00501288551789 (M = 32), 0.837679281258859 (M = 18), and
L(1) sqrt(q) / (2 log x) = 2 exactly in both (15 digits): mass log x = sqrt(q) L(1) / 4.
The whole number 2 is the class number of Q(sqrt 42) and Q(sqrt 35) (reference only; it came out of the counts).

## Loop family at M = 16, 32, 64 (2026-12-12, `mass_family.py`)

Fix: the search capped the exponent of 2 in the conductor at 4 minus the degree of the factor at 2. The prime 2 is
not bound by that (M = 32 has 1 - 2T with 2^4). With the cap lifted, the search finds M = 32 from scratch.

| M | conductor | sign | factor at 2 | functional eq. | r = L(2) / (pi^2 W02) |
|---|---|---|---|---|---|
| 16 | 720 = 2^4 3^2 5 | + | 1 - 2T | 195 bits | -1/64 |
| 32 | 5040 = 2^4 3^2 5 7 | + | 1 - 2T | 193 bits | -1/32 |
| 64 | 85680 = 2^4 3^2 5 7 17 | + | 1 - 2T | 189 bits | -3/128 |

r is an exact fraction to 30 digits at all three. The guess r = -M/1024 fails at M = 64 (predicted -1/16).

## Counting levers for STA gauge fields (2026-12-12, plan)

For fixed A the equation is linear in psi, so the cost is in A, about p^(edges).
1. Count psi by row-reduction: p^(free directions). 2. Gauge: only fluxes matter. 3. Torus of N steps with
p ≡ 1 mod N: N-th roots of unity exist mod p; constant flux splits K into N^4 blocks of 8 x 8.
4. Gauge wave of order d mod p links step factors into rings of length d. 5. Hypercube symmetry (384) and shifts.
6. Charge order by order (count with e^2 = 0, e^3 = 0, ...): each order about one loop. Untested idea.
- M = 128: conductor 4173840 = 2^4 3^2 5 11 17 31, factor at 2 is 1 - 2T, sign -1, functional equation 190 bits
  (400000 coefficients). L(2) = 0, so it is outside the L(2) identity, like M = 18, 21.

## Gauge field: 4D charged field, half flux in one plane, m = 1 (2026-12-12, `gauge_lfunction.py`)

- Count T = sum_r A(r) A(f(r)), f(r) = (c - r)^2 - 8, c = m^2 + 8: the massive-field sum (f(r) = M - r) with the
  flux polynomial x^2 - 8 inserted. Matches the field count (placement4d) at p = 5, 7, 11, 13. Fields of size up to
  5^9, 7^7, 11^6, 13^5 in seconds.
- With a(s) = -1 - A(s): T = q + P1 + P2 + P3; P1 = -q - 1 exactly; P2 = -q - 1 + Y, Y = sum chi(s + 8) a(s).
- Y at p = 5: recurrence of order 4, factor (1 - 25T^2)(1 + 2T + 25T^2).
- T, P3, P3 over generic r: no short recurrence and no symmetric (weight 3) factor up to degree 2(K - 2), even with
  corrections n1 + n2 (-1)^k + n3 q + n4 (-q)^k + nY Y (|n| <= 4), at p = 5, 11, 13. One fit at p = 7 (degree 8),
  likely a bad prime (7 | 161 = f(-4)). Trial-and-error fitting dropped.
- Next: redo the derivation of the massive-field correction formula with x^2 - 8 in place of x.

## Two-loop count: an electron loop with one photon across it (2026-12-13, `two_loop_count.py`)

Numbers below are for the right sign of the mass (redone the same day; see the consistency section).

- Set-up: 4D mesh, one time direction (+, -, -, -). X and X' are the step factors of the two electron lines.
  Electron line: u0 - u1 - u2 - u3 + 4 = -m^2 (m^2 = 1), at X and at X'. Photon line: u0 - u1 - u2 - u3 + 4 = 0
  at X/X'. T_p = number of (X, X') modulo p satisfying all three; N_E, N_Ph = the counts for one line alone.
- N_E = 70, 176, 1056, 1593, 3760, 5248 and N_Ph = 36, 188, 892, 1524, 3732, 5660 at p = 5, 7, 11, 13, 17, 19.
- T_p = 1090, 4180, 107872, 203441, 834532, 1520596, 4624932, 15809596, 22009276, 58253292, 90682528, 120040384
  at p = 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43. Two routes agree for p up to 13.
- Modulo p the count is the diagram drawn on the mesh of p - 1 sites per side, each line cut off at p steps:
  T_p = N_E^2 N_Ph - sum over sites c != 0 of g_E(c) g_E(-c) g_Ph(c), g(c) = paths of fewer than p steps from 0
  to c, a path of j steps counting 1/M'^j (M' = 5 for the electron, 4 for the photon). Holds at every prime 7 to 31
  (p = 5 divides M').
- T_p (p - 1)^4 / (N_E^2 N_Ph) = 1.58, 0.93, 1.08, 1.09, 1.037 at p = 5, 7, 11, 13, 17 and 1.004 at p = 43.
- The diagram by Feynman's rules (continuum), with the geometric product: the two meeting points give the scalar
  part of sum_a a (k + m) a (k' + m) = 4 m^2 - 2 k.k' = 2 m^2 - E - E' + Ph, with E = k^2 - m^2, E' = k'^2 - m^2,
  Ph = (k - k')^2 (checked with meshga's product). So
      diagram = 2 m^2 [three lines together] - 2 [electron loop][photon loop] + [electron loop]^2,
  up to an overall constant. On the mesh the photon's k comes from X/X' and is not k - k'; the mesh's own meeting
  point enters there.
- Not done: a direct sum to compare a value with (`qed_e2.py` has one for another form of the electron).
- Literature (three searches): counts modulo p for the polynomials of continuum phi^4 diagrams are known, and
  modular forms appear (Brown and Schnetz). Nothing found for QED diagrams or for diagrams on a mesh.

## The one-line counts of the two-loop diagram, split (2026-12-13, `one_line_counts.py`)

Changing the sign of the step factor along time turns each line's equation into u1 + u2 + u3 + u4 = M: photon
M = 4, electron (m^2 = 1) M = 5.

- Photon line. N_p = p^3 - 4 p^2 + 4 p - 7 - a_p(g) - 4 chi(p) p at every prime 5 to 59. g is the weight-4 form of
  level 12 (q + 3q^3 - 18q^5 + 8q^7 + 9q^9 + 36q^11 - 10q^13 ...); chi(p) = +1 or -1 as x^2 + 1 = 0 has or has not
  a solution modulo p. Counts over p, p^2, p^3, p^4 fit the factor (1 - a_p T + p^3 T^2)(1 - chi(p) p T) at
  p = 5, 7, 11, 13. Two numbers per prime: M = 4 is the second special value of the family (M^2 = 16); the first
  is the Euclidean M = 8, with the form of level 6.
- A value. The photon line's closed loop, the average over all waves of 1/(4 + u0 - u1 - u2 - u3) with the waves
  that satisfy the equation passed on one side: real part 0.28403574251834516734 = (3/pi^2) L(g, 2) (difference
  3e-25 at 30 digits). Imaginary part -0.17867832160721513197 (minus pi times the density of waves on the
  equation): not matched by L(g,1)/pi, L(g,3)/pi^3 or the twists by -3, 8, -8, 12 at s = 1, 2, 3 (quick tries).
- Electron line. Four numbers per prime, by the law of `wzh_lfunction.py`:
  N_q = q^3 - 4 q^2 + 4 q - 7 - t_q - 3 q a_q(E_5), E_5 the plane curve u + v = 5. Good primes: not 2, 3, 5, 13.
  (p, t_p, e_p, a_p(E_5)) = (7, -8, -210, 0), (11, -40, 1078, -4), (17, -44, 7174, 2), (19, 8, 10982, 4),
  (23, -72, -2162, 0), (29, 76, 26158, -2), (31, 144, 4030, 0), (37, 204, 2590, -10), (41, 180, 1558, 10),
  (43, -112, 66134, 4). All four roots have size p^(3/2); law = direct count for p up to 31; the counts over p^3
  fit at p = 7, 11, 17, 19.
  Whole L-function (`mass_family.build(5)`): factors from counts at 3 ([1, 0, -9]) and 13
  ([1, -51, 2691, -28561]); the search at 2 and 5 found nothing (best functional equation 12 bits). Not found.
  (The first run, with the wrong sign, was M = 3: conductor 1155, sign +1, 191 bits. Not the electron.)
- Literature (one search, on the 4D lattice sums at their special values): nothing found on the level-12 value.

## The two-loop count with the one-line pieces taken away (2026-12-13, `two_loop_split.py`)

- Leftover, defined without fitting: regard T_p as a function of the three constants of the three lines and take
  away every part that depends on only one or two of them (counts with fewer lines). What remains depends on all
  three lines at once. T_p by the new route (a convolution over p^3 entries) equals `two_loop_count.py` for p up
  to 43; primes 7 to 199 except 13 used below.
- Whole count: leftover = 10.3 p^3 + a part of size p^2.5 x (rms 8.5 on the first half of the primes, 11.2 on
  the second, largest 26).
- The part the diagram's integrand can see (each point of the cubic u^2 + u'^2 + w^2 - u u' w = 4 counted once,
  i.e. unchanged when X and X' are both inverted in one direction): leftover = 3.85 p^3 + a part of size
  p^2.5 x (rms 2.9 and 4.6, largest 10).
- One-line numbers explain a little of it: p^2 a_p(E_5) enters with coefficient -5.5 (whole) and -2.8 (counted
  once) in a fit over the primes 11 to 109, lowering the rms from 9.2 to 7.4 and from 3.9 to 2.75. This is the
  plane part of the slices below (six families of photon waves along an axis, each about p waves, each with
  -(p - 1) a_p(E_5)). p t_p and p a_p(g) add nothing.
- One L-function with two numbers per prime allows at most 2 p^2.5. So the leftover holds many numbers per prime.
  Its factor at each prime cannot be found by counting over p, p^2, ... alone.
- Not done: the remaining symmetries (swap of the two electron lines, permutations of the space directions).

## The two-loop count cut into slices at fixed photon wave (2026-12-13, `two_loop_slices.py`)

T_p = sum over photon waves Z of n(Z), n(Z) = number of electron waves X with X and X/Z both allowed: the electron
in one fixed wave of A, to second order in e. Checked: the slices add up to T_p at p = 7, 11, 13.

- Photon along one space direction, Z = (z, z, 1, 1) (on the photon's equation for every z). The difference of
  the two electron equations factors, (x0 - x1)(x0 x1 + z) = 0, so the slice is two parts minus an overlap
  (checked for every z at p = 7 to 19):
    plane part  x1 = x0: x0 free and u2 + u3 = 5, the plane with mass m^2 = 1 (curve E_5), the same for every z;
    3D part     x0 x1 = -z: L (s + 1/s) + u2 + u3 = 5, L = y + 1/y, y^2 = z, s = x0/y: a 3D mesh equation whose
                step along the photon is weakened by L (L = 2 cos(half the photon's angle per step)).
  At z = -1 (photon wave of period 2), L = 0 and the slice is the plane curve alone: n = 2 (p - 2) x plane count.
- The 3D part follows a small rule. Over q = p^k elements, count = q^2 + N q + 5 + (k-th powers of four numbers of
  size p, in pairs r, p^2/r), N a small whole number depending on the parity of k. Two counts fix the four
  numbers; the others agree exactly, for every z: p = 7 (counts to p^7; 4 of 4 slices), 11 (to p^6; 8 of 8),
  17 and 19 (to p^5; 14 of 14, 16 of 16). Of the four numbers, 0, 2 or 4 are not +-p, depending on p and z
  (p = 19: two in every slice).
- General photon waves (no step factor equal to 1): n(Z) = p^2 - 4 p + a part that varies from wave to wave by
  about 1.2 to 1.45 p (p = 17, 23, 31); 99% of the waves lie within 4 p of the mean. How many numbers per prime
  that is has not been pinned down (counts over p^k for a general slice cost q^2).
- So the "many numbers per prime" of the three-line count is, along the axes exactly and elsewhere by size, a
  family of small rules, one for each photon wave. Not done: how the rule changes with z (the family), a general
  slice exactly, and the split by the remaining symmetries.

## The family of slices along an axis (2026-12-13, `slice_family.py`)

The 3D part of an axis slice depends on the photon's step factor z only through l = z + 2 + 1/z (= L^2;
l = (2 cos(half the photon's angle per step))^2):  S_l: x0 + l/x0 + u2 + u3 = 5.

- One rule for the family. Over q = p^k elements, count = q^2 + (-3 + c1^k) q + 5 + (k-th powers of four numbers
  of size p), c1 = chi(25 - 4l). The four numbers come from four counts with no assumption and the later counts
  agree (p = 7 to p^7, 11 to p^6, 13, 17, 19, 23 to p^5), for every l except l = 1/4, 25/4, 81/4, where it fails
  at every prime. (z = 4 is l = 25/4. In L these are 2L = 1, 5, 9: where the constant 5 meets the 3D mesh's
  special values 2L + 4, 2L, 2L - 4 ... up to signs.)
- Two signs fix the shape, c1 = chi(25 - 4l) and c2 = chi((4l - 1)(4l - 81)); primes 7 to 59, every l, 375 cases,
  no exception:
    c1 c2 = -1 (205 cases):   p, -p and one pair r, p^2/r;
    c1 = c2 = +1 (76):        products of two pairs with sums a1, a2, both whole numbers;
    c1 = c2 = -1 (94):        the same with a1, a2 whole numbers times sqrt 2.
  The product of the four is c1 c2 p^4. So each slice carries two square roots, sqrt(25 - 4l) and
  sqrt((4l - 1)(4l - 81)), and at each prime the p-th power either keeps or swaps each of them.
  Example, z = 2 (l = 9/2): p = 11: sqrt 2 x (4, 2); 13: sqrt 2 x (4, -2); 19: pair with sum -26; 23: sqrt 2 x (4, 0);
  29: pair 10; 31: whole (8, 0); 37: pair -22; 41: pair 46; 43: pair -10.
- Special waves. l = 0 (z = -1): the plane curve alone. l = 1 (z^3 = 1, the 3D mesh with equal steps) and
  l = 9/4: a1 = +-a2 at every prime tested, so one number where the others have two (search over l = n/d,
  |n| <= 40, d <= 8). l = 9/4 was not expected.
- Exact solutions in fractions (checked in fractions):
    plane part: X = (t, t, 2, 2), X' = (t/z, t/z, 2, 2), Z = (z, z, 1, 1) for any fractions t, z
      (2 + 1/2 = 5/2, twice: 5 = 4 + m^2);
    3D part, through plane curves u2 + u3 = c whose L-function vanishes at s = 1 (`plane_families.py`;
      c = 10, 18): z = 4: X = (2, -2, -3/4, 12) and X = (10, -2/5, -4/5, 20). Each such curve gives infinitely
      many by its combining rule.
- Not done: which curve gives a1, a2 (they behave like one curve over the numbers with the two square roots);
  the whole L-function of one slice; general photon waves; what l = 9/4 is.

## The plane with mass: a zero at s = 1 against exact fraction waves (2026-12-13, `plane_families.py`)

- Plane, X + 1/X + Y + 1/Y = c (c = 4 + m^2), c = 5 to 24. L(1) = 0 at c = 10, 11, 13, 15, 17, 18, 19, 21; waves
  with fraction step factors (search up to 60) at exactly those c except 19 (none found yet), e.g. c = 13:
  X = 5/2, Y = 10. L(1) not 0 at the other c: no fraction waves found, except c = 5, which has exactly four
  (X, Y each 2 or 1/2).
- c = 13: the curve's rule for combining points turns one exact wave into more: (1/10, 2/5), (35/528, -165/112),
  (156818/1347965, 924169/228730), ... each obeys the equation exactly. So a zero at s = 1 goes with an infinite
  family of exact waves, and s = 2 gives the free energy: different s read different facts about one equation.
- The line, for comparison (worked by hand in the session): x + 1/x = 3; the sum over whole-number solutions of
  1/Q^s, Q = a^2 - 3ab + b^2 kept along a solution, is zeta(s) L(s); at s = 1 the number of solutions with Q up
  to N is N x mass / sqrt 5 (431 at N = 1000, against 430.4).

## The line read as a gas: the L-function as a partition function (2026-12-18, `line_gas.py`)

- The wire V(k+1) = 3V(k) - V(k-1) keeps Q = a^2 - 3ab + b^2. A whole-number solution with Q > 0 crosses zero
  once; by the two values either side, -c and b (c >= 0, b >= 1), Q = c^2 + 3cb + b^2, each solution once.
- State = one such solution; energy = log Q; s = inverse temperature. The number of states at each Q, counted
  directly, equals the number of ways to make log Q from particles fixed by the solutions of x + 1/x = 3 modulo
  p (two solutions: two kinds of energy log p; none: one kind of energy 2 log p; one, at p = 5: one kind), for
  every Q up to 4000. Examples: Q = 11: 2 states; 121: 3; 7: 0; 49: 1; 5: 1; 25: 1.
- So the partition function is zeta(s) L(s): sum over states of 1/Q^s = 1.161671 at s = 2 and 1.027548 at s = 3,
  both equal to zeta(s) L(s) to the digits shown (states with Q up to 2,000,000).
- States with Q up to N: 44, 431, 1717 at N = 100, 1000, 4000, against N x mass / sqrt 5 = 43.0, 430.4, 1721.6
  (mass = log 2.618 = 0.9624). The sum is finite for s > 1 and infinite at s = 1: a hottest temperature.
- Not done: the same reading for the plane and 4D models (the numbers at a prime carry signs there; the states
  are not identified).

## Are the two-loop equations the mesh's own? (2026-12-13, `consistency.py`)

- Sign of the mass: `two_loop_count.py` and `one_line_counts.py` at first put the electron on
  sum sig (u - 2) = +m^2 (counts 57, 188, 729 at p = 5, 7, 11); both now use -m^2. Energy^2 = mass^2 + momentum^2 needs -m^2 (counts 70, 176, 1056; M = 5 in
  u1 + u2 + u3 + u4 = M, not M = 3). With +m^2 a wave at rest grows or decays in time. So the first electron-line
  L-function (conductor 1155) and the first three-line leftover were for the wrong sign. The photon line is not affected.
- Photon from the DSTA paper (F on faces, interior sum 0 on volumes, boundary sum 0 on edges): the patterns with a
  nonzero F are exactly the solutions of the plain equation with c = 0 (36, 188, 892), two independent F on each
  and six on the constant pattern. So the photon line is the mesh's own.
- Electron: the DSTA paper puts psi on the mesh and on its dual in the spin plane and ties each cell to its
  partner at the same place. The repo has three other forms (corner labels, slides, centre labels) and none is
  this one. Not reproduced yet.
- Meeting point: the DSTA paper leaves e A psi open. In the repo the gauge test passes for the 16-part field with
  turns on edges; it has not been run for psi even. A current J built from psi is nowhere.

## Free field on meshes of 2 to 5 dimensions: n numbers per prime (2026-12-18, `free_ladder.py`)

- Equation: u_1 + ... + u_n = M, u_i = X_i + 1/X_i, M = 2n + m^2 (the second difference on every kind of cell,
  `ga.py`). Limit checked: the uniform wave solves it at M = 2n. n = 4 is spacetime; n = 5 is the mesh whose 32
  kinds of cell match the basis k-vectors of the conformal algebra.
- Method: c(u) = number of X with X + 1/X = u over a field of q = p^k elements; a Fourier transform over u turns
  the n-fold sum into an n-th power, which splits by size into the pieces of the meshes of n, n - 2, n - 4, ...
  dimensions. The whole count for all M takes one transform, so fields up to 11^6 elements take seconds.
- Checks: the pieces rebuild the direct count N_p(M) in 92 of 92 cases (p = 5, 7, 11; n = 2..5; every M). For
  n = 4, M = 32 the first number is 24 at p = 11 and -92 at p = 13, as recorded for `wzh_lfunction.py`.
- Result: the new piece in n dimensions consists of exactly n numbers per prime, each of size p^((n-1)/2). Cases
  that pass with n numbers (whole coefficients, right sizes, next count predicted): n = 2: 74 of 74; n = 3: 48
  of 48; n = 4: 16 of 16; n = 5: 6 of 6. With n - 1 numbers no case passes. A case is one prime and one M
  modulo p, leaving out the special values M = 2n, 2n - 4, ..., -2n.
- Examples at m^2 = 1: n = 4, p = 7: x^4 + 8x^3 - 210x^2 + 2744x + 117649 = 0; n = 5, p = 11:
  x^5 + 41x^4 - 19602x^3 - 2371842x^2 + 72634001x + 25937424601 = 0.
- Not done: the conductor and the functional equation in 5D; any gauge turn in this method.

## The conjecture, and the conductor as a record of transitions (2026-12-18, `python3 -m route build`)

- The user's picture: a periodic table of physical systems from L-function phase diagrams ("periodic table
  meets standard model"). The parts of the conjecture and their state are in the README.
- Conductor part, measured in the knowledge base: for a curve of a family at parameter t, the primes of the
  conductor are the primes dividing a factor of the family's discriminant at t, which are the primes at which t
  meets a special value. Square family (special values -4, 0, 4) at E = 5: distances 9, 5, 1, primes 3 and 5,
  conductor 15. The counts of curves that pass are in `kb/INDEX.md`, written by the build.
- The earlier 4D counts agree with it: for u1 + u2 + u3 + u4 = M the good primes were those not dividing
  2M(M^2 - 16)(M^2 - 64), and the special values of that family are M = 0, +-4, +-8.
- Group part (Claude's guess, untested): in 4D the gauge group appears in the group of the L-function.

## The geometry of the system against the features of the card (2026-12-19, read from `mining/cards.json`)

The system is u1 + u2 + ... + un = M with u_i = X_i + 1/X_i, on a mesh of n directions. Each geometric feature
fixes one feature of the card. The rows are read from the deck after the round of 18 December (folders
`crystals-3d`, `electroweak-vacuum`, `cga-5d`, `cga-5d-2`, `nuclear`, `gravity`). The mining rows are not reviewed.

| Geometry | What it fixes on the card | Measured |
|---|---|---|
| the dimension n | n numbers per prime, each of size p^((n-1)/2) | n = 2, 3, 4, 5, 6, 8 |
| n odd or even | the group is orthogonal for odd n and symplectic for even n | 3D, 5D against 2D, 4D, 8D |
| the same parity | a zero at the centre occurs only for even n | 2D: 83 of 169 with a zero. 4D: sign − at 20 of 49. 5D: sign + and no zero at 32 of 32. 3D is not determined. |
| the corners, where every X_i = ±1 | the special values M = 2(n − 2k); the number of corners at each is the number of basis k-vectors, C(n, k) | every n |
| the distance from M to those values | the bad primes are the primes dividing M − 2(n − 2k) | 94 of 94 in 3D, 38 of 38 in 4D |
| M at the top corner, M = 2n | the card has n − 1 numbers for odd n and n − 2 for even n, and its bad primes are exactly the primes up to n | n = 3, 4, 5, 6, 8: 5 of 5, with conductors 24, 6, 120, 1440, 10080 |
| a curved mesh with a symmetry group | a level in a number field of degree d gives 2d numbers per prime | d = 1, 2 (178 of 178 counts), 3 (27 of 27) |
| a pair of particles, 2n directions | the piece with 2n − 2k active directions enters C(2n, k) − C(2n, k−1) times | n = 4: 1, 7, 20, 28, 14; 1240 of 1240 counts |

- The top-corner row was read on 19 December from the five cards 24.3.h.a, 6.4.a.a, the 5D card at M = 10, and
  the 6D and 8D edge cards of the nuclear folder. The rule on the bad primes follows from the row above it, since
  the distances from M = 2n to the other special values are 4, 8, ..., 4n.
- The LMFDB sorts L-functions by degree, size, conductor, sign and group. Each of these has a geometric reading in
  the table: dimension, dimension, distance to a corner, parity, parity.

## The special values of a net as the special elements of a group (2026-12-19, by hand)

- An element U of SU(2) has eigenvalues X and 1/X, so its trace is u = X + 1/X, the same u as a step on the mesh.
  The corners X = ±1 are U = ±1, the centre of SU(2): the two elements that commute with every other. The free
  field on the mesh of n directions, u1 + ... + un = M, is a sum of n traces of SU(2).
- An element of SU(3) has eigenvalues X, Y and 1/(XY). Then
  tr U + tr U^-1 = X + 1/X + Y + 1/Y + XY + 1/(XY), which is the equation of the triangular net. Its critical points
  on the diagonal elements are six, and their values are the special values of the triangular family in the
  knowledge base (−3, −2, 6):

  | Element | Value | Points |
  |---|---|---|
  | U = 1 | 6 | 1 |
  | U = ω and ω², with ω³ = 1: the rest of the centre | −3 | 2 |
  | eigenvalues 1, −1, −1 in any order | −2 | 3 |

  The fibre at each of these values has that many nodes. The fibre at infinity has 6, and 1 + 2 + 3 + 6 = 12.
- At the value 6 the two numbers of the card are lost. The node at U = 1 has tangent directions a² + ab + b² = 0,
  which exist modulo p when −3 is a square, so what is left is the character of Q(√−3), the field of ω. For the
  square net the same step gives a² + b² = 0 and the character of Q(i).
- The constant wave multiplies every edge of direction i by one element g_i. A face changes by
  g1 g2 g1^-1 g2^-1, so the constant wave costs nothing when that product is 1. On the circle every element
  commutes with every other, which gives a continuous family of constant waves and m = 0. In SU(3) only 1, ω and
  ω² commute with every element. Of its 8 directions, 2 commute with each other (the diagonal ones, which carry
  the triangular net) and 6 do not.
- Claude's guess for the mass gap in this language: m = 0 means that M sits at the top special value, where the
  card has lost numbers, and that needs a symmetry holding it there. The photon has one and SU(3) has none. Not
  tested.

## The first level of a group as a mesh, as the mesh is refined (2026-12-19, `group_gap.py`)

The mesh {N,3} has three faces of N sides at each vertex and rotation group PSL(2, Z/N); N = 3, 4, 5 are the
tetrahedron, cube and dodecahedron. The circle of N points has the commutative group Z/N. The first nonzero level
of the mesh Laplacian is the smallest cost of a wave that is not constant.

| N | Group order | Vertices | First level, mesh {N,3} | First level, circle of N points |
|---|---|---|---|---|
| 3 | 12 | 4 | 4.0000 | 3.0000 |
| 4 | 24 | 8 | 2.0000 | 2.0000 |
| 5 | 60 | 20 | 0.7639 | 1.3820 |
| 7 | 168 | 56 | 0.5858 | 0.7530 |
| 11 | 660 | 220 | 0.3820 | 0.3175 |
| 13 | 1092 | 364 | 0.3249 | 0.2291 |
| 17 | 2448 | 816 | 0.2907 | 0.1351 |
| 23 | 6072 | 2024 | 0.2067 | 0.0742 |
| 29 | 12180 | 4060 | 0.1822 | 0.0468 |
| 37 | 25308 | 8436 | 0.1708 | 0.0288 |
| 43 | 39732 | 13244 | 0.1662 | 0.0213 |
| 53 | 74412 | 24804 | 0.1744 | 0.0140 |

- The circle's first level is 2 − 2 cos(2π/N), which falls to 0 like 39.5/N². The first level of the mesh with the
  non-commutative group stays above 0.16 at 12 of 12 values of N, and from N = 29 on it lies within 0.011 of
  3 − 2√2 = 0.1716, the largest value possible in the limit for a mesh with three edges at a vertex.
- The values at N = 3, 4, 5 are 4, 2 and 3 − √5, and at N = 7 the value is 2 − √2, as in `mining/gravity`.
- A lower bound that holds for every N is a known theorem for these meshes. Its proof uses the size 2√p of
  Kloosterman sums, which is the size column of a card. This is a gap that survives refinement for one copy of the
  group. The step from one copy to a field on the 4D mesh is open.

## The constants of one-loop perturbation theory on the 4D mesh (2026-12-19, `lattice_constants.py`)

With k_i² = 2 − 2 cos(k_i) = 2 − u_i and averages over the four angles: Z0 = ⟨1/k²⟩, Z1 = ¼⟨k1² k2²/k²⟩, and F0 is
the constant beside the logarithm in ⟨1/(k² + m²)²⟩ = (−ln m² − γ + F0)/16π² as m → 0.

- Computed to 30 digits: Z0 = 0.154933390231060214084837208107, Z1 = 0.107781313539874001343391550284,
  F0 = 4.36922523387475871800217674767. They agree with the published decimals to every published digit.
- Z0 = 3 L(6.4.a.a, 2)/π², with difference 7 × 10^-46. This is the band-edge value of `mining/nuclear`.
- Z1 and F0: no whole-number relation with L(1), L(2), L(3), L(4) of 6.4.a.a, their reciprocals, powers of π,
  log 2, log 3 and ζ(3), in 9 searches (6 for Z1, 3 for F0) with coefficients up to 10^4.
- By hand, and checked to 12 digits with ⟨ln k²⟩ = 1.99970764452 and ⟨k² ln k²⟩ = 17.1711642061:
  12 Z1 = 1 − 2⟨ln k²⟩ + ¼⟨k² ln k²⟩. So Z1 is made of averages of a logarithm. On the square net at
  t = 2 the average of the logarithm is the slope of the card 24.a at s = 0, so the next search is against the
  slope of 6.4.a.a at s = 0 and at s = −1. Not run yet.
- ⟨k1² k2²/(k²)²⟩ = Z0/3, found on the way (40 digits).

## Averages of a logarithm on the mesh against the slopes of the cards (2026-12-19, `lattice_slopes.py`)

⟨ln k²⟩ is the average of the logarithm of the mesh operator at its top special value, M = 2n. It is the growth
rate of the number of spanning trees of the mesh, per vertex. All numbers are computed to 60 digits, and a relation
is searched with whole coefficients up to 2000.

| Quantity | Value | Result |
|---|---|---|
| control: ⟨ln(8 − u1 − u2)⟩ on the square net | 2.0456962682140148891… | = 4 L'(24.a, 0), to 60 digits |
| ⟨ln k²⟩ on the 3D mesh | 1.673389302970196732283… | = 2 L'(24.3.h.a, 0), to 60 digits |
| ⟨ln k²⟩ on the 4D mesh | 1.999707644517312559687… | = 12 L'(6.4.a.a, 0) + (14/3) ζ(3)/π², difference 3 × 10^-61 |
| ⟨k² ln k²⟩ on the 4D mesh | 17.17116420605245254198… | no relation in 4 searches (3, 6, 8 and 11 numbers) |
| ⟨k² ln k²⟩ on the 3D mesh | 11.29938598971896392947… | no relation in 2 searches |
| Z1 | 0.107781313539874001343… | no relation in 4 further searches |
| F0 | 4.369225233874758718002… | no relation in 4 further searches |

- The 4D relation was found in a set of 8 numbers and again in a set of 11, with only these two coefficients
  different from zero. The sets held 1, log 2, log 3, the slopes of 6.4.a.a at s = 0, −1, −2, the slopes of 24.a
  at s = 0, −1, ζ(3)/π², Z0 and 1/π².
- With it, Z1 = 1/12 − 2 L'(6.4.a.a, 0) − (7/9) ζ(3)/π² + ⟨k² ln k²⟩/48. One unknown average is left in Z1.
- Literature, two searches: the 3D value is known (arXiv 1207.2815 gives closed forms for the spanning tree
  constants of the 2D and 3D lattices). For 4D, a formula of the same shape is known for the product polynomial
  (x + 1/x)(y + 1/y)(z + 1/z)(w + 1/w) − 16, as 8 L'(f, 0) − 28 ζ'(−2) (arXiv 1305.2143). The sum polynomial of the
  mesh was not found.

## Partner numbers: the product relation for Z1 and the closed form of F0 (2026-12-19, `partner_test.py`)

A curve has two loops and two kinds of integral over each: the periods K, K′ and their partners E, E′, tied by
K E′ + K′ E − K K′ = π/2. The test asks whether Z1 and F0 are partner numbers of the card 6.4.a.a. The twin of a
quantity on the mesh is the same integral with one direction taken along the decaying solution (K0 in place of I0).
All numbers are computed to 70 digits, and relations are searched with whole coefficients up to 10^4.

| Stage | Result |
|---|---|
| square net, t = 5 | φ(0,0) = a = (2/5π) K and φ(1,1) = b = (17K − 25E)/20π. The twins are a′ = K′/5 and b′ = (8K′ − 25E′ + 25)/40. The search finds 8(a b′ + a′ b) = 5a − 1, which is the relation of K and E in mesh form. |
| 3D mesh, M = 6 | φ(1,1,0) = (5/12) φ(0,0,0) − 1/(8π² φ(0,0,0)), difference 1 × 10^-70. The partner is the reciprocal of the value, so 3D has no new number. |
| 4D mesh, M = 8, the twin | P1 = ∫ e^(−8t) I0(2t)³ K0(2t) dt = 0.277029894488341885308387555316 = (5/4) L(6.4.a.a, 1), difference 0 at 70 digits. Its rate of change in M obeys 96 P1′ + 4 P1 + 1 = 0 (4 × 10^-71). |
| 4D mesh, M = 8, Z1 | P1 (12 Z1 − 3 + 4/π²) − Z0 (1536 P1″ − 16 P1 − 4) = −1/π², residue 7 × 10^-70, found in a list of 10 numbers. P1″ = 0.00440076421789593425949383183791. |
| F0 | F0 = γ + 4 ln 2 + (2π²/3) Z0 = γ + 4 ln 2 + 2 L(6.4.a.a, 2), residue 5 × 10^-69. With the published 27 digits of Z0 the formula gives 4.369225233874758718, against the published 4.369225233874758. |

- Z1 is a partner number of 6.4.a.a. The card carries four numbers: the values Z0 = 3 L(2)/π² and P1 = (5/4) L(1),
  and the partners 12 Z1 − 3 + 4/π² and 1536 P1″ − 16 P1 − 4. One product relation ties them, so Z1 has no closed
  form alone and is fixed by L(1), L(2), π and one new number.
- F0 is not independent of Z0. In words: ⟨1/(k² + m²)²⟩ = −ln(m²/16)/16π² + Z0/24 as m → 0. The twin has the same
  shape, P1′ = −P1/24 − 1/96. The three constants of the 4D mesh reduce to two.
- The relation for F0 was found in 3 of 3 lists that held γ, ln 2 and π² Z0, and in 0 of 3 lists without π² Z0.
  The 7 earlier searches for F0 (sections above) had no γ in their lists. The definition puts γ beside F0 by
  convention, so those searches could not succeed.
- F0 enters the product relation with coefficient 0. The twin is smooth at M = 8 and has no logarithm, so there is
  no twin of F0.
- The leftover of the previous section is settled: ⟨k² ln k²⟩ = 48 Z1 − 4 + 8⟨ln k²⟩ is a partner number plus a
  slope. The guess that it needs a number built from two cards is not needed.
- Not found: P1‴, and three values of the twin at neighbouring vertices, against P1, P1″, 1 and 1/π² (0 of 4).
  The product of the 3D value and its twin against 1/π, √2/π, √3/π, √6/π and 1 (0 of 1). F0 against Z0, Z1, π²,
  ln 2 and ln 3 without γ (0 of 1). The search over 16 numbers had its bound at 10^3, below the coefficient 1536,
  and could not have found the relation.
- These are numerical identities at 70 digits and are not proofs.
- Literature, three searches. The sources found (the review hep-lat/0211036 and papers that quote it) list F0 as a
  number beside Z0 and Z1, with no formula. Glasser and Guttmann (cond-mat/9408097) give the logarithm near M = 8
  with its coefficient and no constant beside it. Periods and partner numbers of forms of weight 4 with a product
  relation are known for other families of equations (Bönisch, Klemm, Scheidegger, Zagier). The 4D mesh was not
  found in either role. The relation for Z1 is known in kind, and the formula for F0 may be new.

## The rule behind the formula for F0 (2026-12-19, `twin_rule.py`)

The five integrals P_j(M) = ∫ e^(−Mt) I0(2t)^(4−j) K0(2t)^j dt, j = 0 to 4, are Z0 as a function of M and its four
twins. At M = 8 the number 96 P_j′ + 4 P_j is elementary for each of them, 5 of 5. The cases j = 0 and 1 are from
`partner_test.py` at 70 digits, and the cases j = 2, 3, 4 are computed here at 45 digits.

| j | P_j at M = 8 | 96 P_j′ + 4 P_j at M = 8 |
|---|---|---|
| 0 | Z0 = 0.154933… | −(6/π²)(ln(16T) + γ) when the integral for P_0′ is cut at t = T. This is the formula for F0. |
| 1 | 0.277029… = (5/4) L(6.4.a.a, 1) | −1 |
| 2 | 0.764565… | 0, to 6 × 10^-49 |
| 3 | 2.734175… | π²/2 |
| 4 | 12.045579… | 28 ζ(3) |

- In words: at M = 8 the rate of change of each integral is −1/24 of the integral, plus an elementary number. The
  formula for F0 is the case j = 0 of this rule.
- The equation that the five integrals satisfy in M does not give the rule. The density of solutions with all
  |X_i| = 1 solves the same equation, is zero at M = 8 and has a slope there. Adding a multiple of it to an
  integral keeps the value at M = 8 and changes the rate. The rule is a property of these five solutions.
- A reading, which is a guess: the piece of the equation at M = 8 that carries 6.4.a.a has two numbers, the value
  and its partner. One rate of change in M cannot reach the partner, and it returns the value and elementary
  numbers. Two rates of change reach the partner, which is where Z1 and P1″ appear. Results of this kind are
  proved for other families of equations. A proof for this mesh is not written.

## The Mesh of 7 Directions: The Predicted Row, Counted Exactly (2026-12-19, `seven_directions.py`)

- Equation: u_1 + ... + u_7 = M, u_i = X_i + 1/X_i, M = 14 + m² (the second difference on a mesh of 7 directions,
  `ga.py`). Limit checked: the uniform wave solves it at M = 14.
- The row was written from the meshes of 2 to 5 directions before any count. The 5D agent wrote it on 18 December
  and counted 17 cases at p = 11, 13 and 17 in extended precision (`mining/cga-5d/seven_prediction.py`); the README
  had not recorded that count. The present count is exact and covers 143 cases at seven primes.
- Method: the transform of `free_ladder.py`, taken modulo four primes l = 1 mod p below 2^30, where a p-th root of
  1 exists. Each count is rebuilt from its four remainders. 70 fields were counted, the largest with
  19^7 = 893,871,739 elements, in 10 minutes on 8 cores. The counts are kept in `seven_directions.json`.
- Checks of the counter: the pieces rebuild the direct count N_p(M) in 24 of 24 cases (p = 11, 13; every M). The
  lists of the 5D agent equal the exact lists in 15 of 15.

| Predicted | Counted |
|---|---|
| seven numbers of size p³ at every M off the special values | 87 of 87 cases, p = 11 to 31. The same sums fit 5, 6, 8 or 9 numbers in 0 of 87, 0 of 87, 0 of 43 and 0 of 43 cases. |
| the same with no symmetry assumed: 7 sums fix the numbers and the 8th sum tests them | 8 of 8 cases (p = 11, 13); 6 numbers fit in 0 of 8 |
| special values ±2, ±6, ±10, ±14, with six numbers there | 56 of 56 cases have six numbers, and 0 of 56 have seven |
| an orthogonal group: one of the seven numbers is s p³, s = ±1 | 87 of 87 |
| s = ((M² − 196)(M² − 100)(M² − 36)(M² − 4) / p), the character of all special values | 87 of 87 |
| the field without mass, M = 14: six numbers at every prime above 7 | 7 of 7 primes from 11 to 31. At 3, 5 and 7 the six numbers do not fit (3 of 3). The prime 2 is outside this counter. |
| eight rotor numbers behind the seven, with a class fixed by the special values (below) | 82 of 82 cases; the other 5 cases have rotor sum 0 |

- A case is one prime and one M modulo p. For each case the first sums fix the equation of the numbers, and the
  equation must then give every later sum: sums over p, ..., p^8 at p = 11 and 13, to p^7 at 17 and 19, to p^6 at
  23, and to p^5 at 29 and 31.
- Example, m² = 1 (M = 15), p = 11: x^7 + 679 x^6 − 1948375 x^5 − 1896178537 x^4 + 2523813632747 x^3
  + 4594166332452125 x^2 − 2836351507033227029 x − 7400249944258160101211 = 0, with s = 1.
- The rotor numbers. The seven numbers divided by s p³ are 1, e^(±iθ₁), e^(±iθ₂), e^(±iθ₃): the numbers of a
  rotation in 7 directions. The rotor of that rotation has the 8 numbers e^(i(±θ₁ ± θ₂ ± θ₃)/2), and the square of
  their sum is 1 + e_1 + e_2 + e_3 of the seven. The count gives p^6 times this square as d t² with t whole. The
  class d is the product, over the pairs ±v of special values with M² − v² not a square modulo p, of 35, 5, 15, 1
  for v = 14, 10, 6, 2. The sum of the rotor numbers is therefore t √d / p³.
- The class at a special value is the order of the symmetry group of its corner, up to squares. A corner with j
  directions at −1 is fixed by j! (7 − j)! permutations of the directions: 7! = 35 · 12², 6! = 5 · 12²,
  2! 5! = 15 · 4², 3! 4! = 12². The 5D agent found the same rule on the meshes of 3 and 5 directions.
- New rule at the massless point: the product of the n − 1 numbers at M = 2n is s p^((n−1)²/2) with
  s = ((−1)^((n−1)/2) n! / p), which is (−6/p), (30/p) and (−35/p) for n = 3, 5, 7. It holds in 21 of 21 cases
  (7 primes for each n), from the same kept counts.
- The equations of the six numbers at M = 14 are printed by the script for p = 11 to 31. At p = 19, 23 and 31,
  where s = −1, the middle coefficient is 0.

**The row of the mesh of 9 directions, written before any count.** Special values ±2, ±6, ±10, ±14, ±18. Nine
numbers of size p⁴ at every other M, and eight on a special value. One of the nine is s p⁴ with
s = ((M² − 324)(M² − 196)(M² − 100)(M² − 36)(M² − 4) / p). Sixteen rotor numbers, the square of whose sum has the
class d = product of 70, 70, 70, 30, 5 over the pairs v = 18, 14, 10, 6, 2 with M² − v² not a square (9! , 8!,
2! 7!, 3! 6!, 4! 5! up to squares). At M = 18, eight numbers with product (70/p) p^32, and bad primes 2, 3, 5, 7.

## The Mesh of 9 Directions: The Row Written in Advance, Then Counted (2026-12-19, `nine_directions.py`)

- Equation: u_1 + ... + u_9 = M, u_i = X_i + 1/X_i, M = 18 + m². Limit checked: the uniform wave solves it at
  M = 18.
- The row is the last paragraph of the section above. It was committed and pushed (commit 5230515) before any
  count on this mesh.
- Method: the exact counter of `seven_directions.py` with pieces up to n = 9 and five primes l for the largest
  fields. 66 fields were counted, the largest with 19^7 = 893,871,739 elements, in 19 minutes on 8 cores. The
  counts are kept in `nine_directions.json`.
- Checks of the counter: the pieces rebuild the direct count N_p(M) in 24 of 24 cases (p = 11, 13; every M). The
  lists B_7 of this run equal those of `seven_directions.json` at 64 of 64 fields.

| Written in Advance | Counted |
|---|---|
| nine numbers of size p⁴ at every M off the special values | 73 of 73 cases, p = 11 to 31. The same sums fit 7, 8, 10 or 11 numbers in 0 of 73, 0 of 73, 0 of 20 and 0 of 20 cases. |
| special values ±2, ±6, ±10, ±14, ±18, with eight numbers there | 70 of 70 cases have eight numbers, and 0 of 70 have nine |
| one of the nine is s p⁴ | 73 of 73 |
| s = ((M² − 324)(M² − 196)(M² − 100)(M² − 36)(M² − 4) / p) | 73 of 73 |
| sixteen rotor numbers, the square of whose sum has the class d = product of 70, 70, 70, 30, 5 | 68 of 68 cases; the other 5 cases have rotor sum 0 |
| M = 18: eight numbers with product (70/p) p^32 | eight numbers at 7 of 7 primes from 11 to 31, and the sign at 7 of 7 |
| M = 18: bad primes 2, 3, 5, 7 | at 3, 5 and 7 the eight numbers do not fit (3 of 3). The prime 2 is outside this counter. |

- For each case four sums fix the nine numbers, the fifth fixes s, and every later sum is a test: sums to p^8 at
  p = 11 and 13, to p^7 at 17 and 19, and to p^6 at 23, 29 and 31.
- Example, m = 2 (M = 22), p = 13: the equation of the nine numbers begins x^9 + 7897 x^8 − 1199916796 x^7 + ...,
  and the script prints it in full.

**The row of a free field on a mesh of n = 2h + 1 directions.** With the counts on 3, 5, 7 and 9 directions the
row has one form (3 and 5 from `mining/cga-5d`, 7 and 9 from the two sections here):

| Feature | Rule |
|---|---|
| special values | M = 2(n − 2j), j = 0 to n: the corners with j directions at −1 |
| count and size | n numbers of size p^h off the special values, and n − 1 on one of them |
| group | a rotation in n directions: one number is s p^h, and the others pair as z and p^(2h)/z |
| sign | s is the character of the product of M² − v² over the special values v > 0 |
| rotor | 2^h numbers behind the n; the square of their sum has the class d |
| class | d is the product of j! (n − j)! over the pairs ±v with M² − v² not a square: the order of the symmetry group of the corner, up to squares |
| massless point M = 2n | n − 1 numbers with product ((−1)^h n! / p) p^(2h²), and bad primes the primes up to n |

## The Gluon Field With Its Group Switched On: One Face and the States on a Loop (2026-12-19, `su3_face.py`)

A step of the free field is a point X of a circle, and it enters the equation through u = X + 1/X. With a group
switched on, a step is an element U of the group and it enters through its trace. For SU(2), u = tr U. For SU(3),
u = tr U + tr U⁻¹, and with the eigenvalues X, Y and 1/(XY) of U this is the equation of the triangular net:

```
X + Y + 1/(XY) + 1/X + 1/Y + XY = M
```

The special values 6, −3 and −2 are the values at U = 1, at the two other elements of the centre, and at the
elements with eigenvalues 1, −1, −1. The symmetry is the group of the 6 permutations of the eigenvalues.

**Attached by equation.** T(M) is the number of solutions of the triangular net at M with X and Y not 0, and c(u)
is the number of solutions of X + 1/X = u.

| Group | Elements with the given u | Counted |
|---|---|---|
| SL(2, Z/p) | p² − p + p c(u) | 39 of 39 cases, p = 3 to 13 |
| SL(3, Z/p) | p⁷ − 2p⁵ − 3p⁴ + 4p³ + p³ T(M), and p⁶ + p⁵ − 2p⁴ more at M = −2 | 26 of 26 cases, p = 3, 5, 7, 11 |

The card of one face of SU(3) is therefore the card of the triangular net at M, two numbers of size √p, multiplied
by p³. The exponent 3 is the number of pairs of eigenvalues. The formula follows from one count: the elements with
the characteristic equation t³ − a t² + b t − 1 = 0 number p⁶ + (p⁵ + p⁴)(r − 1) + p³ χ, with r the number of roots
in Z/p and χ the character of the discriminant, and the line a + b = M is summed. The sum over M is the order of
the group, which was checked. At p = 7 the counts are T(M) = 6, 6, 0, 0, 8, 15, 1 for M = 0 to 6.

The curves are already in the deck, from the triangular and honeycomb nets of the materials rows: 36.a at M = 0,
14.a at M = −1, 30.a at M = 1, 20.a at M = 2 and M = −4, 90.a at M = 3, 84.b at M = 4, 66.a at M = −5. T(M) =
p − 5 − a_p holds at every good prime below 100 for these 8 values (177 of 177).

**Attached by states.** The states of the gluon field of SU(3) on a loop are the pairs (x, y) with x, y ≥ 1. The
state (x, y) has energy (x² + xy + y²)/3 − 1 and d = xy(x + y)/2 components. N = x² + xy + y² is the norm form of
the lattice of the triangular net, which is the ring of whole numbers of the field Q(√−3).

| Sum over the states | Equals | Checked term by term |
|---|---|---|
| N^(−s) | ζ(s) L(χ₋₃, s) − ζ(2s) | 3000 of 3000 values of N |
| d² N^(−s) | ( ζ(s − 3) L(χ₋₃, s − 3) − L(3.7.b.a, s) ) / 54 | 100 of 100 values of N |

The first sum belongs to a closed surface in the shape of a torus, and the second to one in the shape of a sphere,
such as the six faces of a cube. This assignment follows from the orthogonality of the characters of the group and
was done by hand. For SU(2) the states are the whole numbers x ≥ 1 with energy (x² − 1)/4, and both sums are values
of ζ alone.

**The gap on a loop.** The lowest state is (1, 1) with N = 3, and the next are (1, 2) and (2, 1) with N = 7. The gap
is (7 − 3)/3 = 4/3. A positive form on a lattice takes separated values, and that is the whole reason. The prime 3
is the one prime that ramifies in Q(√−3), and 7 is the first prime that splits.

**Three quotients of the group in the counts (user's guess, 2026-12-19: counting on SU(3) produces the arithmetic
of quotient groups).**

| Quotient | Where it shows |
|---|---|
| Elements up to conjugation: the eigenvalues up to their 6 permutations | The number of elements with a given cubic is p⁶ · 1 + (p⁵ + p⁴)(r − 1) + p³ χ. The three coefficients are the three characters of the permutation group of 3 objects, taken at the way the cubic factors modulo p: 1, 2, 1 for three roots; 1, 0, −1 for one root; 1, −1, 1 for none. |
| The group over its diagonal elements | The weights p⁶, p⁵ + p⁴ and p³ are p³ times the terms of (p + 1)(p² + p + 1) = p³ + 2p² + 2p + 1, the number of points of that quotient. |
| The group over its centre of 3 elements | N = (x − y)² + 3xy, so 3 divides N exactly on the states where the centre acts trivially. Those states sum to 3^(−s) ζ(s) L(χ₋₃, s) − 9^(−s) ζ(2s), and the other states to the same two L-functions with their factors at the prime 3 removed (3000 of 3000 values of N). |

**Next target.** The faces of the 4D mesh share edges. The count there is the one-site mesh of 4 directions, with
the equation: the sum over the 6 faces of tr(gᵢ gⱼ gᵢ⁻¹ gⱼ⁻¹) and of its inverse equals M.

## The Bridge Test: Independent Elements of SU(2) Against the Constants of the Mesh (2026-12-19, `group_average.py`)

**Where the equation comes from.** An element U of SU(2) has eigenvalues e^(ik) and e^(−ik), and tr U = 2 cos k. The
average over the group of a function of the trace is the average over k of that function times 2 sin² k. The free
field has the same k with the weight 1. The weight was checked twice: the average of 1 is 1, and the average of
(tr U)² is 1. The average of exp(t tr U) is I₁(2t)/t, where the free field has I₀(2t), so that

```
H_n = average of 1/(2n − tr U₁ − … − tr U_n) = integral over t > 0 of exp(−2n t) (I₁(2t)/t)^n
```

The average is positive. For one element at M = 3 the integral equals (3 − √5)/2 to 100 digits.

**Prediction.** The weight 2 sin² k = (4 − u²)/2 is a polynomial in u = 2 cos k. The average over the group is
therefore a sum of averages over the mesh with polynomials on top, and it lies in the span of the constants of
the mesh of n directions.

**Result.** The prediction holds in 3 of 3 cases, at 100 digits.

| Elements | Relation | Residue |
|---|---|---|
| 2 | H₂ = 2 − 16/(3π) = 0.302347273686… | 0 |
| 3 | 240 H₃ = 720 − 850 W − 1149/(π² W), with W = 0.252731009858… the constant of the 3D mesh; H₃ = 0.185577217996… | 0 |
| 4 | 1575 H₄ = 183552 Z0 + 301632 Z1 + 82624/π² − 69108; H₄ = 0.134722721660… | 7 · 10⁻⁹⁷ |

In the case of 4 elements each of Z0, Z1 and 1/π² is needed: with any one of them left out, no relation exists
with whole numbers up to 10⁹. With Z0 = 3 L(6.4.a.a, 2)/π², the constant of four independent elements of SU(2) is
written on the card 6.4.a.a and with Z1. At 60 digits the search for the case of 4 elements returned nothing, and
100 digits are required.

The four mesh integrals behind H₄ were reduced as well. A_j is the average over the mesh of u₁² … u_j²/(8 − Σu), and
H₄ = 16 Z0 − 16 A₁ + 6 A₂ − A₃ + A₄/16.

```
     A₁ = 1 + 4 Z0 − 12 Z1
  27 A₂ = −552 + 2352 Z0 + 1344 Z1 + 608/π²
 225 A₃ = −26952 + 103488 Z0 + 86208 Z1 + 19456/π²
1575 A₄ = −629952 + 2565888 Z0 + 2116608 Z1 + 96256/π²
```

**Reading.** Group elements that do not share an edge produce no new constants: their averages are the constants
of the free mesh with rational factors. New numbers can enter the gluon field only where faces share edges. The
constant Z1 appears with a nonzero factor, so a name for Z1 serves the group as well as the free field.

