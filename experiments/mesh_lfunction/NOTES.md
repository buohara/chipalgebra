# Constraints beyond the free field

Working notes for `docs/lfunction/lfunction.tex`. The electron and turning-field results are in the
article (section "Fields with a Direction" and Appendix C); the general rotor formula is not.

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
