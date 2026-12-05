# Constraints beyond the free field

Working notes for `docs/lfunction/lfunction.tex`. Nothing here is in the article yet.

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
| electron (Wilson-Dirac) | m - u - v + e1(X - 1/X) + e2(Y - 1/Y) | (u - m)(v - m) = (m^2 - 8)/2 | degree 2 | log 2 + 3 L'(E, 0) at m = 2, measured, 25 digits |
| turning field (quarter turns) | m - u - v - i(X - 1/X) - j(Y - 1/Y) | (m - u - v)^2 + (u^2 - 4) + (v^2 - 4) = 0 | pieces: three of degree 2, one of degree 4 | open |

## Electron: `electron_lvalue.py` (measured)

- e1, e2 are the two unit vectors of the plane: e1^2 = e2^2 = 1, e1 e2 = -e2 e1.
- log det on a 5 x 5 mesh equals the sum of log(norm) over the 25 waves, 12 digits.
- At m = 2 the constraint is (X - 1)^2 (Y - 1)^2 + 2XY = 0. Solutions mod p with X, Y nonzero:
  N_p = p - 3 - a_p for every prime 5 to 47, the same rule as the free field, with a_p the
  per-prime number of y^2 = x(x + 1)(x - 8), conductor 24.
- Free energy per site = log 2 + 3 L'(E, 0), with L'(E, 0) = 24 L(E, 2) / (4 pi^2).
  Wave integral 1.534272201160511166849823, ratio to L'(E, 0) is 3.0 to 25 digits.
- m = 2 is bare mass -1, the middle of the phase between the massless points m = 0 and m = 4.
- Derived, not run: P is positive on every wave unless m is 0 or +-4. A clean L-value is
  expected only for m = 0, +-1, +-2 (elsewhere the constraint fails the roots-of-unity test on
  its boundary). At m = 2 a change of variables turns the constraint into the free-scalar one
  with M^2 = -2.
- Derived, not run: the Dirac field without the Wilson term has norm equal to the free-scalar
  constraint in X^2, Y^2 with M = m^2 + 4. Every solution appears four times (the doublers).

## Turning field: `rotor_constraint.py` (measured)

- Hop elements 1 + i and 1 + j: every step in x is a quarter turn about one axis, every step in
  y a quarter turn about another. The two turns do not commute.
- log det on 4 x 4 and 5 x 5 meshes equals the sum of log(norm), 12 digits. Band top 2 sqrt 6,
  so P > 0 on all waves for whole m >= 5.
- Count mod p splits exactly into four pieces: N_p = conic + S1 + S2 + S12 (tables for m = 5, 6).
- The part of S12 odd under u <-> v belongs to the genus-2 curve
  y^2 = (-3s^2 + 4ms - 2m^2 + 16)(2s^2 - 2(m+2)s + m^2)(2s^2 - 2(m-2)s + m^2), s = u + v.
  Its factor at each prime has degree 4 and needs two counts (mod p, and in the field with p^2
  elements). It splits into two quadratics at 23 of 53 primes up to 257, with the share falling
  as p grows, so it is a new L-function and not two free-field ones.
- Derived, not run: this is the piece the free energy can see (the symbol {X, Y} is unchanged
  by the quarter turn (X, Y) -> (Y, 1/X) and odd under X <-> Y).

Derived by hand, checked only for the quarter-turn case: for any two rotors R1 (x steps) and
R2 (y steps) the norm depends only on four numbers, twice the scalar parts of R1, R2, R1 R2 and
R1 / R2, written t1, t2, t+, t-:

    P = X^2 + X^-2 + Y^2 + Y^-2 + t-(XY + 1/XY) + t+(X/Y + Y/X) - M(t1 u + t2 v) + M^2 + t1^2 + t2^2 - 4

All four equal to 2 gives the free constraint squared. Whole-number, well-behaved cases that
truly do not commute: quarter turns (after scaling), and the 24 unit quaternions with halves
(t1 = t2 = t+ = 1, t- = 0, whole M).

## Open

1. Is the free energy of the turning field a value of the degree-4 L-function? For a genus-2
   piece the expectation is a 2 x 2 determinant of wave integrals rather than one integral.
   Testing it needs a number-theory package (PARI: conductor and L-values of a genus-2 curve).
   Not installed; the install was blocked by the permission settings on 2026-12-05.
2. Electron in a turning field (the electroweak-shaped case): norm in the product algebra.
3. Codes. Idea to develop: the solutions of a constraint mod p are the symbol positions of an
   error-correcting code, so N_p is the block length and -a_p is the gain over the line
   (Reed-Solomon). Free scalar mod 11: 12 solutions plus 4 at infinity = 16, against 12.
   Solutions come in groups under X -> 1/X, Y -> 1/Y, which gives a symbol lost from a group a
   local repair from the rest of its group. None of this is built or measured yet.
