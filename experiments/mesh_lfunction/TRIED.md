# What we tried with prime counting, and what happened

For process of elimination. Each row: the idea, how it was computed, the result. Details and numbers are
in NOTES.md; scripts are in this folder. Status as of 6 December 2026.

How the computations work:

- **Counts.** `meshga.py` puts a multivector on the cells of a mesh, imposes flux conservation on the mesh and
  its dual, and counts the patterns (step factors x_i modulo p) that carry a solution. The fast count uses
  the one equation the constraint reduces to; it is checked against the full field count.
- **L-functions.** The counts at each prime give the coefficients; PARI builds the L-function and checks its
  functional equation.
- **Values.** An L-value is compared with the same quantity computed directly on the mesh, with no primes
  (Bessel integrals for the infinite mesh, or a sum over a large finite mesh). A match means 25 or more digits.
- **References.** `references.py` and `compare.py` (41 checks): Z0, Onsager, exact 2D gauge plaquettes,
  LoopTools B0.

## Worked

| Idea | How | Result |
|---|---|---|
| Line, free field | counts mod p, Dirichlet L-function, value at s = 1 | free energy 0.9624; partial products converge |
| Plane, free field, any mass | counts give an elliptic curve; L(2) | free energy, e.g. (45/2 pi^2) L(2) at c = 5 |
| Plane, single-propagator loop, any mass | L(1) of the curve twisted by -4 | matches at c = 5..10, times 1/2, 1/4 or 1/8 (fitted, not predicted) |
| Plane, loop with two propagators, zero outside momentum | difference of two single loops | matches the direct sum to 15 digits |
| 2D Ising | reduces to the plane | matches Onsager, including at the transition |
| 4D, massless | counts give a weight-4 form f | free energy and Z0 = (3/pi^2) L(f,2) to 30+ digits; Z0 closed form looks new |
| Plane at the quarter-turn mass c = 4 sqrt 2 | counts = lambda + lambda-bar for prime multivectors lambda | free energy 16 L(E64,2)/pi^2; probably known (Rodriguez-Villegas) |
| Massless plane as a sum over tilted grids | sum over a + b e12 | gives its L-function (classical) |

## Structure but no physical value

| Idea | How | Result |
|---|---|---|
| W, Z, Higgs (4D, mass) | counts, degree-4 L-functions | functional equations hold; conductors 480480, 672945, 5040 |
| Their values against loops | PSLQ of free energy and single loop against L-values | no match, for any combination tried |
| Each prime as a turn | eigenvalues of each prime's factor | true 4D turns; do not split into two plane turns or into left and right turns |

## Failed

| Idea | How | Why it failed |
|---|---|---|
| Refinement gives physics for interacting models (3D Ising, three-value model) | digit rule under refinement; quotient tests on series | gives only the last digits of huge counts; works only if the solution is already known |
| Cell types match values of s (s = 1 edges, s = 2 faces) | plane, multivector field cell by cell | no; s = top goes with the free energy, the centre with the single loop |
| Tilted grids give the counts | products over tilted grids | only for the massless plane; tilted grids do not depend on the mass |
| Counting modulo a multivector by multiplying the field | quotient of the field by q | not a valid operation (does not commute with the constraint) |
| Tilted refinement acting on patterns | (x, y) -> (x^a y^-b, x^b y^a) | scrambles solutions; raising to p respects addition mod p, a tilt does not |
| Mass as a hidden looping direction | conductors for m^2 = 1..12 | loop masses 1..4 are not simpler |
| Mass as a tie to the dual (triangular mesh) | determinants of both versions | only moves the constant; same kind of equation (on the square mesh it does give a new equation, not followed up) |
| Mass as the coupling between mesh and dual, partner version | meshga DualPair, DualPairN | exactly the plain massive field in 2D to 5D, with or without time (worked, see NOTES) |
| Mass as the coupling, neighbour version (half a diagonal) | meshga DualPair | plain averaging gives the quarter-turn curve (counts from prime multivectors); free energy matches no L-value combination |
| Mass written with the volume element (plane, m = 1) | meshga counts; free energy against L-values | counts are clean (conductor-42 curve plus the line's character), free energy matches no L-value combination |
| Neighbour coupling in 4D (averaged over 16 dual neighbours) | meshga NeighbourPairN; counts split into pieces | no quarter-turn pattern; other strengths not scanned |
| A 4D mass with simple counts | scan whole M = 9..80 and M^2 = 1..1599 | none; the 4D scalar equation does not carry the mesh's turns |

## Placement and the electron (6 December 2026)

| Idea | How | Result |
|---|---|---|
| Gauge turns in the interior sum only, or the boundary sum only | `placement2d.py`, `placement4d.py`: same flux, different turns | failed: counts change with the choice of turns |
| Gauge turns on edges, used in both sums | same | worked in 2D and 4D: counts depend only on the flux; unchanged under mesh <-> dual |
| Plane, half flux, mass on vertices | counts, curve u + v = (4 + m^2)^2 - 8, L(2) | worked: law for p up to 59; free energy = rational x N L(2)/pi^2 at m = 0, 1, 2 (probably in Boyd's tables) |
| Plane, half flux, mass on faces (volume element) | exact determinants, counts | clean law at m = 1 (u + v = 25/4, conductor 1230); free energy matches no simple multiple |
| 4D, half flux in one or two planes, all cells, mass on vertices | reduced equation against field counts; pieces of the counts | equation found, (m^2 + 8 - u2 - u3)^2 = 8 + U0 + U1 (flux plane tied to free plane by one number); no law found for the counts |
| Hestenes electron, even psi, right factors applied at the same site | `electron4d.py` | failed: does not give the mass relation |
| Right multiplication as a half-step slide | `slides.py`, symbolic | worked: slides commute with nabla, anticommute, square to one step |
| Hestenes electron, even psi, with slides (no charge) | `slides.py`; note `docs/lfunction/hestenes_mesh.tex` | mass relation with a leftover factor x1 x2 / x0 on m^2 (the two sides fetch psi from different places) |

| Mass term as one trivector, nabla psi = m psi T, values at cell centres | `trivector_mass.py` | worked: nabla psi = k psi, right multiplication exact, constraint = plain mass relation |
| Counts for k psi = m psi T, split by square/non-square signs | `trivector_count.py`, `trivector_law.py` | partial: pieces with 2, 3, 4 signed directions follow rules (p, elliptic curves); the plain massive count and the one-sign piece have no rule |

Ideas raised and not run: the gauge field in k psi = m psi T (a spin-plane rotation on the right); both numbers
per prime with the field off and on; massive 4D L-values against cross-products of two mesh quantities;
counting modulo a rotor; Hestenes' electroweak form (right multiplications as the gauge group, no mass to start).

## QED against an Euler product (12 and 13 December 2026)

The question: expand Z/Z0 in powers of the charge e, expand a product over primes of 1/(1 - p^-s), choose s, and
balance the two. Z is the sum over all the ways electrons and photons can move and meet; Z0 is the same with the
charge switched off.

**Outcome (13 December): set aside.** s is arithmetic: one number, the same at every prime, which picks where the
function is read. The geometry (mass, A, directions) goes into the constraint and so into the counts. The note
`qed_primes.tex` and the scripts `qed_primes.py`, `qed_balance.py`, `qed_vector_s.py` were removed; the committed
versions are in the git history (last at b050746). The checks for rows E to K were scratch runs, never committed.

Left sides used:

- Heavy electron on the 4D mesh (our sums): (1/V) log Z/Z0 = -24 k^4 e^2 + 3 k^4 e^4 - (1/4) k^4 e^6, then k^6 terms
  (-1152, +236.1, -32.3), with k = 1/(2(m + 4)).
- Hot gas of electrons and photons (literature, per V T^3): 11 pi^2/180 - (5/288) e^2 + e^3/(36 sqrt3 pi), then e^4 and
  e^5 terms (Arnold and Zhai 1994; Parwani 1994).

| # | Where s and the primes were put | How | Result |
|---|---|---|---|
| 1 | Primes are closed paths on the mesh; each path has its own s (number part from length and corners, angle from the charge) | `qed_primes.py`, `qed_e2.py`, `qed_balance.py` | exact for the electron's determinant, e^2 term matches the direct expansion. Set aside: the paths are an imported picture, not the ordinary primes |
| 2 | Ordinary primes; the whole charge series put into the prime 2; charge in the number part, s = s0 + c e^2 | algebra, in the note | balances the leading (k^4) term at every order, c ln 2 = 1/4. A fit: nothing left to test |
| 3 | Same, charge in a fixed plane part, s = s0 + (plane) e | algebra | fits e^2 and e^4, gives 0.15 k^4 at e^6 against 0.25 k^4. Failed |
| 4 | Same, plane part with an averaged angle | algebra | equal to row 2 |
| 5 | The prime 3 for the k^6 terms, same s as the prime 2 | algebra | power of k comes out 6.34, not 6. Failed for one s shared by 2 and 3 |
| 6 | One prime for each connected term: e^2 D1 with 2^-s, e^4 D2 with 3^-s, e^6 D3 with 5^-s; products fill in 4, 6, 8, ... | stated, not run with values | open |
| 7 | Reading the hot-gas numbers as sums over whole numbers | identities, 25 digits | e^0 is a sum of 1/n^4; e^2 is a product of two sums of 1/n^2; the electron changes only the factor at 2; e^4 holds derivatives in s at two values of s |
| A | p^-s = (k - eA)/m, with k and A as STA vectors, in one factor | `qed_vector_s.py` A | true term by term: 1/(1 - p^-s) is the electron line with 0, 1, 2 photons attached; p^-2s is a number part plus e times a plane part made of the differences of A; odd powers have no number part. But one factor is already the whole electron side, so the primes have no part and there is nothing to fit |
| B | One constant multivector s = sigma + v for all primes | `qed_vector_s.py` B | n^-s splits in two: n^-(sigma + \|v\|) on (1 + v^)/2 and n^-(sigma - \|v\|) on (1 - v^)/2 when v^2 > 0; a complex power when v^2 < 0. One electron line has the same two-piece form. Ruled out as the whole answer: every term commutes and points along v, and the terms of Z/Z0 need vectors in different directions |
| C | s = 1 + D/mu, where D = m - (k - eA) is the electron's operator (the electron line is 1/D) and mu is a large scale | `qed_vector_s.py` C | the sum of n^-s is mu/D + 0.5772 + terms that shrink as mu grows: the electron line with all its photons is the pole of the sum at s = 1. The product over ordinary primes converges to it. p^-s = (1/p) exp(-ln p D/mu), one step of size ln p, with every grade present. Open: closing the line and averaging over the photon |
| D | The vector in the label instead of in s: in a periodic box the momentum is a whole-number vector n; electron line n^-1 (a vector), photon line n^-2 (a number) | `qed_vector_s.py` D | each term of the e^2 sum reduces to squares alone, because k.p = (k^2 + p^2 - (p - k)^2)/2; so the e^2 term is a product of two single sums, and gives -5/288. The e^3 term is the n = 0 term of the photon's sum, 0.0051049. Open: the e^4 term |

Pairs of primes (13 December). Set-up: v_p = p^-s is a vector with v_p^2 = p^(-2 sigma); the factor at p is
E_p = (1 + v_p)/(1 - v_p^2); L = 1 + (terms with one prime) + (terms with two primes) + ... Reference: in continuous
space the one-photon term is exactly -6 A^2 in four dimensions, A the same integral for one electron. Test: scalar part
of the two-prime sum against -6 times the square of the scalar part of the one-prime sum.

| # | Choice of sigma and directions | Result |
|---|---|---|
| E | sigma = 1/2, bivector part of s the x-y plane at every prime (so every v_p along g0) | s = 1/2 - (pi / 2 ln p) g1g2 (1 - g0); L splits into zeta(sigma) on (1 + g0)/2 and zeta(2 sigma)/zeta(sigma) on (1 - g0)/2. Ratio depends on the largest prime kept (1.3, 11, 211 for primes to 10, 10^3, 10^5). Not -6 |
| F | Grade: L must be a scalar; v_p and -v_p together at each prime | factor 1/(1 - v_p^2), L = zeta(2 sigma). Ratio is positive for every sigma (0.40 at 0.6, 0.08 at 3). Ruled out |
| G | Grade: one vector per prime, vector parts summing to zero over the primes | ratio = -6 at sigma = 1.966. A fit, nothing left to test. The vector at p = 2 (0.274) is longer than all the others together (0.215), so they cannot sum to zero unless squares of both signs are allowed. The bivector part and the vector part at second order were not imposed |

Primes 2 and 3 with one shared s (13 December). The line with any number of A's is exactly two-sided:
R = sqrt(G), Y = -e R (A/m) R, G A G = R Y R, G A G A G = R Y^2 R, whole line = R (1 - Y)^-1 R (checked to 1e-15).

| # | Choice | Result |
|---|---|---|
| H | 2^-s = Y, the same s at every prime | 4^-s = Y^2 and 8^-s = Y^3 are the terms with A twice and three times. 3^-s = Y^1.585 carries the charge to the power 1.585, 6^-s to 2.585, 9^-s to 3.170: not terms of the expansion. Ruled out: whatever sits in a shared s appears at n to the power log n, so charge and A cannot be in s. They go in the coefficient a_p |

A geometric s, last tries (13 December):

| # | What was put in s | Result |
|---|---|---|
| I | The generator of a step, from the electron's equation: p^-s = exp(-s ln p), s where the generator sits, ln p the size of the step | a.nabla psi = (m a psi t + e a A psi) P^-1 - (a ^ nabla) psi for any step direction a (t the time direction, P the spin plane); checked on a wave in a constant field. On a wave s = (a.k) P, with no number part. The direction a is a choice the equation does not need, and there was no value to test against |
| J | The angle of the count: s_p = 1/2 - (theta_p / ln p) P, cos theta_p = a_p / (2 p^(3/2)), 4D field without mass | equal to the plain factor at every prime below 2 x 10^6, and (3/pi^2) L(2) = 0.15493339023106 = the closed-path sum. But it is only the coefficient a_p moved into the exponent: s_p differs at every prime, so it is not one s. The bare product of the factors wanders between 0.33 and 0.36 for primes up to 2 x 10^6, against L(2) = 0.5097 |
| K | One multivector s shared by all primes | sum of n^-s done directly: 3 + 0.7 P (P^2 = -1) gives zeta(3 + 0.7 i); 3 + t (t^2 = +1) gives zeta(4) on one half and zeta(2) on the other; 3 + N (N^2 = 0) gives zeta(3) + zeta'(3) N. Always the ordinary function at ordinary numbers, because everything built from one s commutes |

What the whole line came to:

- **A shared s cannot hold e or A** (row H), and a multivector s adds nothing a complex one lacks (rows B, K).
- **A different s at each prime is a rewriting** of the coefficient (row J). The turn at each prime is real and is
  fixed by the count; it belongs in the coefficient.
- **Arithmetic and geometry were being mixed.** The i of a complex s, and of the angle at a prime, is not known to
  be a plane of spacetime. Writing it as the spin plane was a conflation.
- **Gauge symmetry.** A on an edge is not real; only its turn round a closed path is. So A itself cannot sit in s.
  The gauge turns have a count of their own modulo p: p - 1 or p + 1 according to whether x^2 + 1 = 0 has a
  solution (4, 4, 8, 12, 12 for p = 3, 5, 7, 11, 13).

Notes on the rows:

- **B, what it leaves.** s has to hold the operators k and A themselves (row C), or differ from prime to prime, or the
  vectors have to sit in the labels (row D).
- **C, limits seen so far.** Each step exp(-ln p D/mu) is as hard to compute as the line itself. In the free results
  above the free energy is an L-value; here it would be the log of a product, a different form. On paper, once the
  momentum sums are done the weights hold ln n1 ln n2 + ..., which does not split over primes (not computed).
  Literature: zeta as a partition function with energies ln p is known (arithmetic gas); the operator placed in s
  was not found in one search.
- **D, what else was checked.** A photon line multiplies what sits between its ends by 4, -2, 0, 2, -4 for grades
  0 to 4. A whole number N has vector square roots, the whole-number vectors with n^2 = N; in 4D there are 8(p + 1)
  for an odd prime (classical). Their counts are the coefficients of zeta(s) zeta(s - 1), so each prime carries two
  values of s, one apart: the form of row B with a vector part of length 1/2. Whether the direction of that vector
  means anything is not tested.

Not tried yet: row 6 with real values; a direction for each prime (a vector square root of p in place of p); the
e^4 term in row D (a sum over three whole-number vectors); in row C, the number part of the step of size ln p
against a count modulo p; a product whose prime sizes are p, p^2, p^3 (counting modulo one fixed prime).

## What "mod p" has meant, and how each meaning fared

| Meaning | Status |
|---|---|
| Keep the step factors x_i modulo an ordinary prime p (the quotient mesh with p sites per direction); refinement is x -> x^p | works in every dimension: counts are well defined and make clean L-functions |
| Modulo a prime multivector a + b e12 as a tilted sub-mesh | counts come out this way only at special masses (massless plane, quarter-turn mass) |
| A tilted refinement as a map on solutions | failed: only x -> x^p respects addition |
| Modulo a multivector by multiplying the field on the right | invalid as first built (does not commute with the constraint); not retried with slides |
| Each prime as a turn (the angles of its factor in the L-function) | measured: one angle per prime in the plane, two in 4D with mass; the 4D turns do not split into plane turns |

## Not tried yet

- Prime counting for interacting gauge fields (only Monte Carlo, as a check).
- Loops with outside momentum; electroweak diagrams beyond the zero-momentum loop.
- Two-loop integrals for QED by counting modulo primes (the direction from 13 December on).
- The user's guess (13 December): QED and the electroweak theory match some algebraic variety, and choices of s
  tell about gauge choices that relate families of solutions. One fact that fits: a piece of a count multiplied
  by p is the same function read at s - 1 (the "3 p times the curve" piece of the 4D count).

## Pattern so far

The method gives physical values when the counts make an L-function with two numbers per prime (line, plane,
4D massless). With four numbers per prime (4D with mass) it gives clean L-functions but no values yet; with charge in 4D, a clean equation but no law yet. It has
not yet produced anything for an interacting model.
