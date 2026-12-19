# QED on the 4D mesh: the electron in a fixed potential

Area: QED. Mesh: 4D, directions 0 (time), 1, 2, 3 with squares +1, −1, −1, −1. Parameter: the mass m, through
c = m² + 4. Themes: GA (stages 1 and 2), primal/dual, Fourier (step factors), Galois and Langlands (stages 4, 5).

| Script | What it reproduces | Run time |
|---|---|---|
| `equation.py` | section 1: the equations and their checks | 1.5 minutes |
| `flux_count.py --big` | section 2: numbers per prime with flux; writes `sums.json` | 4 minutes, 2.2 GB in all |
| `free_row.py` | section 2: the free row and its whole L-function; writes `free.json` | 45 seconds |
| `row.py` | the remaining measurements; writes `row.json` | 5 seconds |
| `ff.py` | field tables for large fields and the fit used for rule 3 | self-test, 2 seconds |

## 1. The model

**Cells.** A cell is a site with a set of directions: a basis k-vector at a site. The field psi is an even
multivector: it sits on vertices, faces and 4-volumes (8 kinds of cell per site). The equation sits on the odd
cells: edges and 3-volumes. A wave multiplies psi by the step factor x_i for one step along direction i, and
u_i = x_i + 1/x_i.

**Free equation.** The source is the centre-label form of Hestenes' equation in the notes (NOTES.md, "Mass term as
one trivector"; `trivector_mass.py`):

    k psi = m psi T

Here k is the vector whose component along direction i is y_i − 1/y_i, with y_i the factor for half a step
(x_i = y_i²), and T is the product of the time direction with the spin plane 1-2, so T² = −1. Multiplying by k once
more gives k² psi = −m² psi. The square of the vector k is a number, the sum of ±(u_i − 2), and the equation is

    F = u0 − u1 − u2 − u3 + m² + 4 = 0.

| Check | Result |
|---|---|
| sign and limit: small waves x_i = exp(i ε k_i), mass ε m | F = −ε² (k0² − k1² − k2² − k3² − m²) + O(ε⁴): energy² = momentum² + mass² |
| wave at rest, m = 1 | u0 = 1, so x0² − x0 + 1 = 0 and x0⁶ = 1: the field repeats after 6 steps. Modulo 7: x0 = 3, and 3 + 5 = 8 = 1 |
| first-order field count against F, m = 1 and 2, p = 5, 7, 11 | wave patterns in y that carry a field = solutions of F in y: 96, 448, 1248 (m = 1) and 16, 480, 320 (m = 2); 6 of 6 |
| second-order field count against F in x, same cases | 70, 176, 1056 and 57, 177, 729; 6 of 6 |

A count by hand: modulo 5 and m = 1, u = 2, 0, 0, 3 at x = 1, 2, 3, 4, and the 4-tuples with u0 = u1 + u2 + u3
number 70.

The first-order equation needs half steps. The row below is for F in the whole-step factors x. The count in y is a
sum of 16 pieces under the sign changes y_i → −y_i, and F in x is the piece that all of them leave fixed. The other
15 pieces were not separated.

**Turns.** A fixed potential is one turn, +1 or −1, on every edge. A step along an edge is multiplied by the edge's
turn, in the interior sum and in the boundary sum alike (`placement4d.py`). The product of the turns round a face is
the flux: −1 is half a unit. The turned derivative D maps even cells to odd cells and back. The equation counted is

    D D psi = −m² psi,   psi even.

D D is the second difference with turns plus a flux term that carries a cell across a face of the flux plane. This is
the mesh form of the spin term. The first-order equation with turns was not built: with centre labels the
multiplication by T needs half steps, and a half step needs half a turn.

**Equations in a potential.** The potential repeats after two sites in the flux plane, so U_i = X_i + 1/X_i with X_i
the factor for two steps. The condition for a nonzero even psi is a power of one whole-number equation.

| Potential | Equation | Power |
|---|---|---|
| none | u0 − u1 − u2 − u3 + c = 0 | 8 |
| half a unit in plane 1-2 (magnetic) | (u0 − u3 + c)² = 8 + U1 + U2 | 16 |
| half a unit in plane 0-3 (electric) | (u1 + u2 − c)² = U0 + U3 | 16 |
| half a unit in both planes | (a − b)² − 2c²(a + b) + c⁴ = 0, a = 8 + U1 + U2, b = U0 + U3 | 32 |

Where the terms come from, magnetic case: u0 − u3 + c is the free equation's part from the two directions without
flux; the left side is squared because the enlarged cell joins the two values ±√(8 + U1 + U2) of the flux plane;
U1 + U2 is the second difference over two steps; the 8 is 4 from the scalar's known half-flux band plus 4 from the
flux term. For the vertex alone the 8 would be 4. The electric plane has squares +1 and −1, and the 8 cancels.

| Check | Result |
|---|---|
| the flux plane alone, symbolic, 2 × 2 cell | (λ − 4)² = 8 + U_a + U_b for squares (−, −); λ² = U_a + U_b for squares (+, −) |
| gauge test, four sets of turns with the same flux, m = 1, p = 5, 7 | turns in both sums: same count (40 and 213 patterns); turns in the interior sum only or the boundary sum only: counts differ |
| equation against the field count with flux, m = 1, 2, p = 5, 7 | equal in 11 of 11 cases; m = 1: magnetic 40, 213; electric 46, 183; both 57, 206 |
| exact check at whole-number points, m = 3 | the condition equals the equation to the power 8, 16, 16, 32; two sets of turns for the magnetic case |
| every turn +1 on the enlarged cell | the free equation, 4 of 4 cases |

The equations depend on the turns only through the fluxes.

## 2. The row

| Potential | Numbers per prime | Size | Good cases | Bad primes at m = 1 | Group | Zero at the centre s = 2 |
|---|---|---|---|---|---|---|
| none | 4 | p^(3/2) | 21 of 21 primes 7 to 97, and p = 2 | 3, 5, 13; conductor 585 = 3² · 5 · 13 | USp(4) | none: L(2) = 0.66425329041386 |
| magnetic | 12 | p^(3/2) | 6 of 6 | 2, 3, 7, 11, 13, 17, 23, 73 | one piece, generic spread | not determined |
| electric | 10 | p^(3/2) | 3 of 3 | 2, 3, 5, 7, 11, 17, 29 | one piece, generic spread | not determined |
| both | 16 expected | p^(3/2) | 0 of 0; 5 of 5 bad cases fit | 2, 3, 5, 7, 13, 17, 37, 41, 53, 569 | not measured | not measured |

A case is a pair (p, c modulo p). A set of numbers is accepted under rule 3 of COUNTING.md: whole coefficients, size
p^(3/2), and every count that was not used reproduced. The fit uses the first d/2 power sums and the mirror rule.

**The strip along the mass (real m).**

| Potential | Transitions | Between them |
|---|---|---|
| none | m = 0: two numbers, weight-4 form 12.4.a.a (15 of 15 primes). m = 2: two numbers, form 6.4.a.a (15 of 15) | four numbers; real waves for m < 2 only |
| magnetic | m² = 2, 2√2, 2√3. At m² = 2: ten numbers and one number p (p = 5, 13; a second coincidence at 7 and 11 leaves eight). m = 0 is not a transition | twelve numbers; real waves for m² < 2√3 only |
| electric | m = 0 and m² = 2 | ten numbers; real waves for m² < 2 only |

The transitions are read from the equation. In the magnetic case r = u0 − u3 + c must equal ±√(8 + U1 + U2). The
flux plane's band runs from 2 to 2√3 with a saddle at 2√2. The band of u0 − u3 runs from −4 to 4 with a saddle at 0.
A transition is a value of c where an edge or saddle of one meets an edge or saddle of the other:
c = ±2, ±6, ±2√2, ±4 ± 2√2, ±2√3, ±4 ± 2√3. The electric plane gives λ² = U0 + U3, so its values are 0, ±2 and
also ±2i, where the frequency turns complex: c = 0, ±2, ±4, ±6, ±2i, ±4 ± 2i. The complex ones are transitions
modulo every prime where −1 is a square.

**The free row, m = 1.** Each good prime gives x⁴ − a x³ + b x² − p³ a x + p⁶.

| p | 2 | 7 | 11 | 17 | 19 | 23 | 29 |
|---|---|---|---|---|---|---|---|
| a | −1 | −8 | −40 | −44 | 8 | −72 | 76 |
| b | −2 | −210 | 1078 | 7174 | 10982 | −2162 | 26158 |

A check by hand at p = 7: the count is p³ − 4p² + 4p − 7 − a − 3p·a_p(E), with E the plane curve 15.a at energy 5
and a_7(E) = 0. This gives 343 − 196 + 28 − 7 + 8 = 176, the field count of section 1.

| Bad prime | Factor | Further counts reproduced |
|---|---|---|
| 3 | 1 − 9T² | 5 of 5 |
| 5 | (1 − 5T)(1 + 2T + 125T²) | 21 of 21 counts at M = 0, where the pair is the form 8.4.a.a |
| 13 | (1 − 13T)(1 − 38T + 2197T²) | 1 of 1 |

The whole L-function has conductor 585 and sign +1. Its functional equation holds to 136 bits with 6000
coefficients, and 13 other choices of conductor, sign or factor at 5 hold to 6 bits at most. The conductor follows
the rule of the plane: the transitions in M = m² + 4 are 0, ±4, ±8, and their distances from 5 are 5, 1, 9, 3, 13.
The primes are 3, 5, 13. The exponent of 3 is 2 because 5 meets two transitions modulo 3. L(1) = 0 at every mass,
forced by the gamma factor. L(2) = 0.6642532904138600419457 and L(3) = 0.8893241422162957457427. The LMFDB has no
L-function of degree 4, weight 3 and conductor 585. The electroweak agent finds the same conductor and the same L(2) to 30
digits for its free field at M = 5 (board #12): the two equations differ by the sign of x0.

Spread over 779 primes below 6000: mean x = 0.018, mean x² = 0.995, mean x⁴ = 3.12, with x the sum of the four
numbers over p^(3/2). USp(4) gives 0, 1, 3, and SU(2) × SU(2) gives 0, 2, 10. The second coefficient over 74 primes:
mean 0.82, mean square 1.88, against 1 and 2.

**The magnetic row.** The twelve numbers at four cases:

| p | m | Equation of the twelve numbers |
|---|---|---|
| 5 | 1 | (x² − 10x + 125)(x⁴ + 4x³ − 130x² + 500x + 15625)(x⁶ + 2x⁵ − 45x⁴ + 300x³ − 5625x² + 31250x + 5⁹) |
| 11 | 0 | x¹² + 48x¹¹ + 1378x¹⁰ + 99088x⁹ + 4340391x⁸ + 129948192x⁷ + … + 11¹⁸, irreducible |
| 13 | 3 | x¹² − 40x¹¹ + 690x¹⁰ − 104936x⁹ + … + 13¹⁸, six and six |
| 13 | 5 | x¹² − 16x¹¹ + 2962x¹⁰ − 70096x⁹ + … + 13¹⁸, irreducible |

At p = 5 the mass m = 1 gives c = 0 modulo 5, and at p = 13 the mass m = 3 does. There the equation has the extra
symmetry w → −w, and the twelve split into six and six (8 of 8 pieces at p = 5, 7, 11, 13). Degrees 4, 6, 8, 10
and 14 are accepted at 0 of 6 good cases. The full sets are in `sums.json`.

The whole count at one prime, with a(t) the number of the plane curve X + 1/X + Y + 1/Y = t, n0 the number of w with
w² = 8, S the sum of a(w² − 8) over w, and P the sum of the twelve numbers:

    N = q³ − 5q² + 6q − 4 + n0 q(q − 3) − (q − 3) S − q a(c² − 8) − q Σ_{w² = 8} a(c − w) + q² [c² = 8] − P

This agrees with plain enumeration in 36 of 36 cases (p = 5, 7, 11, 13, every c). A check by hand at p = 5, m = 1:
n0 = 0, S = −4, a(2) = −2, P = 4, and N = 125 − 125 + 30 − 4 + 8 + 10 − 4 = 40, the field count of section 1.

| Lower piece | Numbers | Identified |
|---|---|---|
| S, the flux plane alone: the surface w² = 8 + U1 + U2 | three of size p: (6/p)·p and a pair α, β with αβ = p²; α + β = −2, 6, 18, 10, 2, −30, 18, −50, −10 at p = 5 to 31 (9 of 9 primes, fourth count reproduced) | yes: the three are (6/p)·p·(α_f/β_f, 1, β_f/α_f) with α_f, β_f the numbers of the weight-2 form 768.2.c.a, which has coefficients in Q(√−2) and character (3/p). (6/p)(α + β) + 2p = \|a_p(f)\|² at 23 of 23 primes 5 to 97. Its twists 768.2.c.b, e, f give the same three |
| a(c² − 8), the flux plane's curve at mass m | two of size √p | m = 1: curve 4641.b, the curve of the plane in half flux in the notes |
| electric flux plane alone | two of size p | the weight-3 form η(4z)⁶ = 16.3.c.a (23 of 23 primes 5 to 97) |

**Bad primes.** A value of the shared variable w is special when one of the two plane curves degenerates there. A
case (p, c) is predicted bad when two special values meet modulo p. The whole number that vanishes then is, for the
magnetic row, (c² − 4)(c² − 36)(c² − 8)((c − 4)² − 8)((c + 4)² − 8)(c² − 12)((c − 4)² − 12)((c + 4)² − 12), with 2
and 3 added. For m = 1 it gives 7, 11, 13, 17, 23, 73.

| Row | Good cases accepted | Predicted-bad cases not accepted | Numbers left at a bad case found |
|---|---|---|---|
| magnetic | 6 of 6 | 14 of 14 | 14 of 14 |
| electric | 3 of 3 | 17 of 17 | 17 of 17 |
| free, as a check of the method | 4 of 4 | 9 of 9 | 6 of 9 |
| both planes | 0 of 0 | 5 of 5 | 5 of 5 |

At every bad case where the numbers were found (42 of 42), each lost special value removes two numbers of size
p^(3/2) and adds one number p or −p. Four magnetic cases were used to find this rule, and 38 tested it. The factors
of the magnetic row at m = 1 at the bad primes 7, 11, 13 are measured this way: 6 + 3, 8 + 2 and 10 + 1 numbers.
The three free cases without a result are c = 0, where the form 8.4.a.a appears (`free_row.py`).

**Spread, flux rows.** x is the sum of the numbers over p^(3/2), over the good primes below 6000.

| Row, m | Primes | Mean x | Mean x² | Mean x⁴ | Drift D |
|---|---|---|---|---|---|
| magnetic, 0 | 778 | −0.049 | 0.978 | 2.98 | 1.9 |
| magnetic, 1 | 775 | −0.030 | 0.999 | 2.93 | 1.1 |
| magnetic, 2 | 776 | −0.116 | 1.012 | 3.41 | 2.7 |
| magnetic, 3 | 772 | −0.065 | 0.988 | 2.76 | 2.0 |
| electric, 1 | 776 | −0.037 | 0.988 | 2.95 | 1.3 |
| electric, 2 | 777 | −0.058 | 0.935 | 3.02 | 1.8 |
| electric, 3 | 773 | 0.013 | 0.985 | 2.96 | 0.3 |
| free, M = 5 and 32 (no zero) | 779 | | | | 0.3, 0.25 |
| free, M = 18, 21, 128 (sign −1 in the notes) | 777 | | | | 1.2, 1.6, 1.3 |

Mean x² near 1 in 11 of 11 flux cases (m up to 5) says that the numbers form one piece. The means 0, 1, 3 are those
of a full symplectic group, and they do not tell USp(12) from USp(4). D is the drift of x, the sum of Mestre and
Nagao; it is an estimate of the order of the zero at the centre, and at this range it is not converged for a
degree of 12. The rank of the flux rows is recorded as not determined.

## 3. The parts of the conjecture

| Part | Verdict | Cases |
|---|---|---|
| degree | Supports. The free electron gives 4, the dimension of the mesh. Turns raise the degree: 12 and 10. The degree is 2S − 8, with S the number of special values of the shared variable, counting infinity: S = 7, 10, 9 gives 6 (4 and p times the 2 of the plane curve), 12, 10. | 21 of 21 primes; 6 of 6; 3 of 3 |
| transitions | Supports. The numbers are lost exactly where c meets an edge or saddle coincidence, and nowhere else. The complex edges of the electric plane count as transitions as well. | 40 of 40 bad cases, 13 of 13 good cases |
| conductor | Supports. Free: 585 has the primes 3, 5, 13 of the distances to the transitions, and the functional equation holds. Flux: the bad set is the predicted set. The conductor itself is not measured with flux. | free 3 of 3 primes; flux 31 of 31 bad, 9 of 9 good |
| fingerprint | Supports. The electron at mass m (plain enumeration) and the Euclidean field at M = m² + 4 (sum over the shared variable) have equal counts; m = 0 and m = 2 carry the forms 12.4.a.a and 6.4.a.a; the flux plane's curve at m = 1 is 4641.b, the same as the plane in half flux; the flux plane's surface carries the form 768.2.c.a and the electric one 16.3.c.a; the plane piece of the free row is 15.a, which six systems of the knowledge base carry. Exact quantities were not compared. | 12 of 12 counts; 15 of 15 primes twice |
| values | Does not bear from this folder. L(2) of the free row at m = 1 is recorded and was compared with no direct sum; m = 1 lies inside the band. Outside the band (m > 2) the electroweak agent reports L(2) = −k π² W02/M³ with k whole at 24 of 24 masses, W02 being a product of periods defined in its folder (board #13). | 0 tried here |
| rank | Contradicts the part as worded. L(1) = 0 at every mass, forced by the gamma factor, so it says nothing. At the centre, L(2) ≠ 0 for m = 1, while the exact wave x = (1, 1, 2, 2) has fraction step factors: 2 − 2 − 5/2 − 5/2 + 5 = 0. The electroweak agent finds fraction waves at every M (board #13). | 1 of 1 fails |
| group | Does not support. The free row has USp(4). With U(1) turns the spread is that of one generic piece, and no factor for the gauge group is seen. The turns show in the degree and in the bad primes. | 11 of 11 flux cases generic |
| prediction | Supports, inside the method only. The degrees 12 and 10 and the bad sets were written down from the special values before the fits (`EXPECTED` and `bad_number` in `flux_count.py`). "m = 0 is not a transition in the magnetic row" was read from the list and then found: twelve numbers at p = 11, m = 0. No property of a measured system was predicted. | 9 of 9 good, 31 of 31 bad, 1 of 1 |

One property read from the row: on all even cells the lowest value of the flux plane is 4 − 2√3 = 0.54, against
4 − 2√2 = 1.17 for the vertex alone. The flux term lowers the zero-point value and does not cancel it at half a
unit of flux. The massless point of the free row moves to m² = −0.54.

A guess, marked once: if each lost special value lowers the degree by one and nothing else happens, the conductor
of the magnetic row at m = 1 is 7³ · 11² · 13 · 17 · 23 · 73 times powers of 2 and 3.

## 4. What failed

- Degrees 4, 6, 8, 10, 14 for the magnetic numbers: 0 of 6 good cases accepted. Earlier attempts on this model
  stopped here: for the Euclidean case c = 9 the primes 5, 7, 11, 13 are all bad, and the degree is 12.
- `count.euler_factor` as the judge: its `checks` flag is empty when the number of sums lies between d/2 and d, and
  a wrong second sum passes at degree 4. The size test passes almost always for a mirrored fit.
- `count.convolve` with four pieces above q = 46340 ("counts too large"); `count.Field` at p = 2 and above about
  10⁷ elements.
- The fast route for both planes at c = 0: 2 of 12 cases differ from plain enumeration; the substitution needs c ≠ 0.
- Both planes, degree 16: no good case in reach. 5 and 7 are bad for every c, and p = 11 needs 11⁹ elements.
- The first-order equation with turns: not built (half steps need half turns).
- The flux plane's own piece of three numbers as a degree-3 L-function in the LMFDB: no entry. It was identified
  through the weight-2 form 768.2.c.a instead (section 2).
- Turns in the interior sum only, or in the boundary sum only: the count depends on the choice of turns.
- The search for the numbers left at a bad case found nothing in the 3 free cases with c = 0.

## 5. Open

1. The whole L-function of the magnetic row at m = 1. The factors at 5, 7, 11, 13 are known. Good primes need six
   power sums: 17⁶ and 19⁶ elements fit in memory, 23⁶ does not. The factors at 2, 3, 17, 23, 73 are missing.
2. Values inside the band. L(2) of the free row at m = 1 should be compared with the products p1·q2 − p2·q1 of pairs
   of the four periods at M = 5. Two periods are the density of waves and the Green function; the other two need
   the solutions continued into the band. The electroweak agent has the case outside the band.
3. Rank in 4D. A guess from the Beilinson–Bloch conjecture: a zero at the centre goes with exact curves of waves,
   not with single fraction waves. The drift D suggests zeros for the magnetic row at m = 0, 2, 3.
4. The 15 other pieces of the half-step count of the free first-order equation.
5. A first-order equation with turns. A quarter turn on a half edge would be the unit of the spin plane.
6. One third of a unit of flux: the strong agent's clock-and-shift background is that U(1) field, and its equation
   has the same shape (one shared variable).
7. Literature, two searches. Fibre products of rational elliptic surfaces as Calabi–Yau threefolds: known
   (Schoen; Hulek–Verrill; Schütt). The Calabi–Yau equation of the 4D lattice Green function: known (Guttmann).
   The local factors of that family, the conductor-585 L-function, and half-flux mesh models here: not found.

## 6. Tricks

| Trick | Checked example | Measured saving |
|---|---|---|
| Sum over a shared variable. When the equation reads f(plane A) = g(w), h(plane B) = w, the count is the sum over w of the two plane counts. The plane count N2(t) is q − 3 − a(t), and a(t) = a′(t²) with a′ one transform of the table of x + 1/x against the quadratic character. | 46 of 46 cases equal to plain enumeration at p = 5, 7 (`flux_count.py`, step 1) | q operations in place of q³: the field of 13⁷ = 62.7 million elements takes 110 s |
| Degree before fitting: 2S − 8 from the special values. | 12, 10, 6 predicted and accepted at 13 of 13 good cases | no trial of other degrees needed; it also says how many power sums are required |
| Bad cases before counting: two special values meet modulo p. | 40 of 40 | the good pairs (p, c) are chosen in advance |
| Fit on d/2 sums with the mirror rule, test on all the rest (`ff.newton_fit`). | recovers a made-up case; at degree 12, p = 5: 3 of 3 further counts | degree 12 needs 6 sums in place of 12 |
| Numbers left at a bad case: subtract n numbers ±p, then fit 2 fewer per lost special value. | 42 of 42 | gives the factor at a bad prime |
| Lean tables (`ff.Lean`): 32-bit logs, 8-bit character, chunked transforms. | equal to `count.Field` at 5 fields | 13⁷ elements in 2.2 GB |
| Failed: `count.euler_factor`'s own checks as the judge of a degree (section 4). | a wrong second sum passes at degree 4, p = 7 | none |
