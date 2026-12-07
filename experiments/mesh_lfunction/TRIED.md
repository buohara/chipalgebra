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
- Codes: how many errors the stacked codes survive.

## Pattern so far

The method gives physical values when the counts make an L-function with two numbers per prime (line, plane,
4D massless). With four numbers per prime (4D with mass) it gives clean L-functions but no values yet; with charge in 4D, a clean equation but no law yet. It has
not yet produced anything for an interacting model.
