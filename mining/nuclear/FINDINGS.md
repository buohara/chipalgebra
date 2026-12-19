# Nuclear rung: the two-nucleon pair and the shells

Started Fri Dec 18 21:26:44 EST 2026, closed 22:40. Box: two hours. Every number below is printed by a script of this folder;
the table at the end lists the scripts.

The main results in one table.

| Result | Measured |
|---|---|
| The 4D binding threshold is a central value of a card of the deck. | 1/V = G(8) = 3 L(6.4.a.a, 2)/π², to the 45 digits computed |
| The same holds in 3D, predicted from 4D before the check. | G(6) = 3 L(24.3.h.a, 2)/π², to the 45 digits computed |
| The Green function at a special value is a value of the piece met there. | 6 of 7 on the 3D and 4D mesh |
| The free pair on the 4D mesh is the free field in 8 dimensions. Its pieces are labelled by the two-row diagrams of S₈. | counts 12 of 12; exchange-twisted counts 310 of 310 |
| Two pieces have no counterpart among the cards: 8 numbers of size p^(7/2) and 6 numbers of size p^(5/2). | 16 of 16 and 22 of 22 good pairs (p, E) |
| The threshold card of the free pair has a whole L-function with sign − and a zero of order 1 at the centre, on the 3D and on the 4D mesh. | conductor 1440 (functional equation to 122 bits) and conductor 10080 (86 bits); 10 of 10 controls fail for each |
| The values of these two L-functions are cross-products of two and of three solutions at the band edge. | L(2) = −480 W_24/π² (25 digits); L(5) = (1024/405) π⁶ W_135 (22 digits) |
| A solution with j evanescent directions goes with the values at s of the parity of j. | 13 of 14 solutions with j < n at the special values of the 3D and 4D mesh (12 were predictions, 11 of them hold); the 6D pair and 4 of 4 triples in 8D |
| The unmatched density of states at the 4D saddle is tied to the one exception of that rule. | π² ρ = 4 P_1 − 2 L(12.4.a.a, 1), 22 digits |
| The shells, attached by states, contain only plain powers of p. | 7 of 7 closed-shell numbers from two series |

## 1. The model

### The pair

**Cells and field.** The pair amplitude ψ(x, y) sits on pairs of vertices x, y of the 4D mesh. All four directions
enter alike; time is one of them.

**Equation.** Each particle hops to its 8 neighbours with amplitude 1, and the energy is lowered by U when the two
meet. This is the textbook two-body problem with a contact attraction, written on the mesh.

    sum over neighbours x' of ψ(x', y) + sum over neighbours y' of ψ(x, y') + U [x = y] ψ(x, y) = E ψ(x, y)

*Free pair, U = 0.* On a wave with step factors X_i for the first particle and W_i for the second, with
u = X + 1/X and w = W + 1/W,

    u1 + u2 + u3 + u4 + w1 + w2 + w3 + w4 = E.

This is the free field on a mesh of 8 dimensions. Sign and limit: for X = exp(ik) the left side is 16 − k² − …, so
real waves have |E| ≤ 16 and E = 16 is the band edge, both particles at rest. With one particle removed the
equation is the 4D free field of `mining/electroweak-vacuum`.

*With the attraction.* Write ψ(x, y) = P^y φ(x − y), where P_i is the step factor of the pair as a whole. The
relative part obeys

    sum_i (1 + 1/P_i) φ(r + e_i) + (1 + P_i) φ(r − e_i) + U [r = 0] φ(r) = E φ(r).

With P_i = Q_i² the hopping of the relative motion in direction i is c_i = Q_i + 1/Q_i. For P = 1 it is 2 in every
direction. Dividing by 2 gives hopping 1, V = U/2 and M = E/2, and a solution that decays exists where

    1/V = G_4(M),    G_n(M) = (1/(2π)^n) ∫ d^n k / (M − Σ 2 cos k_i) = ∫_0^∞ exp(−M s) I0(2s)^n ds,    M > 2n.

Sign: G is positive above the band and falls as M rises, so a stronger attraction binds further above the edge.
Limit n = 1: G_1(M) = 1/√(M² − 4), so M² = 4 + V². For V = 3 this is M = √13 = 3.6056, and `green.py` prints
V·G_1 = 1.0 at V = 1, 2, 3. In 1D the bound pair therefore has the whole-number equation
E² = U² + 8 + 4(P + 1/P): it moves as a free particle with a changed mass. In 2D, 3D and 4D the condition contains
G, which is a period and not an algebraic function, so the bound pair has no whole-number equation there.

**Symmetry group.** The pair has the exchange of the two particles (2 elements) and the 384 permutations and
mirrors X → 1/X of the four directions, acting on both particles together. The free equation has more: every
permutation of its 8 step factors, the group S₈. Nucleons add the spin group SU(2) and the isospin group SU(2).

**Three attachments are used.** The free pair is attached by equation (counts modulo p). The threshold is
attached by value (G against values of L-functions). The shells are attached by states.

### Spin and isospin from the multivector field (GA)

A nucleon at a vertex is a general multivector Ψ of the algebra of 3D space: 8 real numbers, or 4 complex ones
with the pseudoscalar as the imaginary unit. Rotors act on both sides, Ψ → R Ψ S̃. The left rotor R turns the spin.
The right rotor S commutes with every operator that multiplies from the left, and it is the isospin. The four
complex parts are the proton and the neutron with spin up and down. For two nucleons at one vertex, with Ψ̄ the
Clifford conjugate:

| Product | Part of grade 1 and 2 | Spin | Isospin | Channel |
|---|---|---|---|---|
| Ψ1 Ψ̄2 | three complex numbers | 1 | 0 | the deuteron |
| Ψ̄1 Ψ2 | three complex numbers | 0 | 1 | two neutrons, two protons, and the unbound neutron–proton state |

`channels.py` checks this on 200 random pairs: each part is unchanged by one rotor and turns as a vector under
the other (200 of 200 for each of four statements), both change sign under the exchange (200 of 200), and
together they span the 6 states that two fermions can have at one vertex. The mesh pair built from the multivector
field therefore separates the two channels: the conjugate stands on the right for the deuteron and on the left for
the neutron pair. A contact attraction has one strength for each, V_D and V_N. The algebra does not fix them.

### The shells

Data: the oscillator levels of a quantum mechanics course. Shell N holds the orbital momenta l = N, N − 2, …, and
each l with spin ½ gives the levels j = l ± ½ with 2j + 1 states. Hand case: N = 2 holds l = 2 (6 + 4 states) and
l = 0 (2 states), 12 in all. With strong coupling of spin and orbit the level of largest j of each shell drops into
the shell below (Mayer and Jensen). `shells.py` builds both groupings from the list of levels.

## 2. The row

### The threshold, by value

`green.py` confirms the numbers of the main session: G_3(6) = 0.2527310098586630 (equal to Watson's closed form
to 40 digits) and G_4(8) = 0.1549333902310602, thresholds V = 3.956776022694 and 6.454386614200. In 1D and 2D the
integral diverges and any attraction binds.

At the band edge M = 8 the four numbers of the free 4D field drop to the pair of the form 6.4.a.a
(`mining/electroweak-vacuum`). The Green function there is its central value (`lvalue.py`, `values.py`):

    G_4(8) = 3 L(6.4.a.a, 2) / π²,   so the pair binds for   V > π² / (3 L(6.4.a.a, 2)) = 6.4543866142   (U > 12.9087732284).

By hand: 3 × 0.5097104234 / 9.8696044011 = 0.1549333902. The same test at every special value of the 3D and 4D
mesh (`values.py`, `saddles.py`, `threed.py`, `special3d.py`):

| Mesh | Special value | Piece met there, by counting | Quantity | Equals | Digits |
|---|---|---|---|---|---|
| 3D | band edge M = 6 | 24.3.h.a (44 of 44 primes below 200) | G | 3 L(24.3.h.a, 2)/π² | 45 |
| 3D | saddle M = 2 | 8.3.d.a (44 of 44) | principal value of G | 6 L(8.3.d.a, 2)/π² | 24 |
| 3D | saddle M = 2 | 8.3.d.a | density of states | 6 L(8.3.d.a, 1)/π² | 24 |
| 4D | band edge M = 8 | 6.4.a.a | G | 3 L(6.4.a.a, 2)/π² | 45 |
| 4D | saddle M = 4 | 12.4.a.a | principal value of G | 3 L(12.4.a.a, 2)/π² | 40 |
| 4D | band centre M = 0 | 8.4.a.a | density of states | 4 L(8.4.a.a, 1)/π² | 40 |
| 4D | saddle M = 4 | 12.4.a.a | density of states, 0.05687507621430339415 | not matched | |

At M = 0 the principal value is 0 by the symmetry M → −M. The real part goes with s = 2 and the density of states
with s = 1, in 3D and in 4D. For weight 4 the point s = 2 is the centre of the strip.

The thresholds along the dimension of the mesh:

| Mesh | Piece at the band edge | G at the band edge | Threshold V |
|---|---|---|---|
| 1D | none | diverges | 0 |
| 2D | none: the plane curve degenerates | diverges | 0 |
| 3D | 24.3.h.a, 2 numbers of size p | 3 L(24.3.h.a, 2)/π² | 3.9567760227 |
| 4D | 6.4.a.a, 2 numbers of size p^(3/2) | 3 L(6.4.a.a, 2)/π² | 6.4543866142 |
| 5D | 4 numbers of size p², conductor 120 (cga-5d-2) | 0.1156308125; no simple multiple of L(2) or L(3) (cga-5d-2, 0 of 390) | 8.6482139018 |
| 6D | 4 numbers of size p^(5/2) and (−1/p) p², new (4 of 4 primes) | 0.0930802811; not tested | 10.7434140525 |
| 8D | 6 numbers of size p^(7/2) and p³, new (3 of 3 primes) | 0.0674154383; not tested | 14.8333976006 |

A pair whose step factor is −1 in one direction has no relative hopping in that direction, so its threshold is
the 3D one, U > 7.9135520454. With −1 in two or more directions any attraction binds.

Three further band edges were tested by value only; their pieces were not counted here (`cubic.py`, `product4d.py`).

| Net | G at the band edge | Equals | Digits |
|---|---|---|---|
| 3D body-centred, u1 u2 u3 = 8 | 0.1741504912 | 2 L(16.3.c.a, 2)/π² | 34 |
| 3D face-centred, u1u2 + u2u3 + u3u1 = 12 | 0.1120550986 | (3/2) L(12.3.c.a, 2)/π² | 34 |
| 4D product net, u1 u2 u3 u4 = 16 | 0.0699147742 | L(8.4.a.a, 2)/π² | 35 |

The strip of the pair along the attraction, for total step factor 1:

```
V:      0 ─────────────────────── 6.4543866 = π²/(3 L(6.4.a.a, 2)) ───────────────────────►
        no bound pair                          one bound pair at M with V G_4(M) = 1
3D, estimate for spacing 1.97 fm:   neutron pair at 0.974 V_c            deuteron at 1.176 V_c
```

The last line is an estimate. It uses the measured binding energy 2.2246 MeV and the scattering length −23.7 fm on
the 3D mesh, where V_c = 3.9567760227, and it depends on the spacing.

### The free pair, by equation

Let c(u) be the number of X with X + 1/X = u, s(u) = c(u) − 1, and S_n(M) the n-fold sum of s over
u_1 + … + u_n = M. The number of solutions of the n-dimensional free field over a field of q elements is

    N_n(M) = S_n(M) + Σ_{k<n} C(n,k) (−1)^k q^(n−k−1).

Hand case, q = 3: every u is 1 or 2, so N_8(2) = C(8,0) + C(8,3) + C(8,6) = 85, and the formula gives
(2⁸ − 1)/3 + 0 = 85. Against plain enumeration the 8-fold count passes at 12 of 12 pairs (p = 5, 7; every E).

The transform of s is a Kloosterman sum, −(α + β) with αβ = q. Its n-th power splits by the two-row diagrams
(n − j, j) of the group S_n that permutes the n step factors (Schur and Weyl):

    S_n(M) = 1/q + Σ_j f(n, j) q^j T_(n−2j)(M),     f(n, j) = C(n, j) − C(n, j−1),

and t_k = −T_k − 1/q is the sum of the k numbers of the k-dimensional free field at M. The multiplicities are
known before any count. For n = 4 they are 1, 3, 2, and the 3 is the "three copies of the curve" in the photon.
For the pair, n = 8:

| Piece at pair energy E | Label under S₈ | Times | With p to the power | In the exchange-even part | In the exchange-odd part | Counterpart among the cards |
|---|---|---|---|---|---|---|
| 8 numbers of size p^(7/2) | (8) | 1 | 0 | 1 | 0 | none |
| 6 numbers of size p^(5/2) | (7,1) | 7 | 1 | 3 | 4 | none |
| 4 numbers of size p^(3/2) | (6,2) | 20 | 2 | 12 | 8 | free 4D field at M = E (electroweak) |
| 2 numbers of size √p | (5,3) | 28 | 3 | 12 | 16 | plane curve at t = E (24.a at E = 2) |
| plain powers of p | (4,4) | 14 | 4 | 10 | 4 | not a card |

The last two columns come from the characters 1, −1, 4, −4, 6 of the exchange in the five diagrams. The count
twisted by the exchange (X in the field of p² elements with Σ (u_i + u_i^p) = E) equals the prediction
−t8 + p t6 − 4p² t4 + 4p³ t2 + 1 − 4p + 4p² − 6p³ at 310 of 310 pairs (p ≤ 47, every E ≠ 0). First case: p = 5,
E = 1, both 1134. The pair on the mesh of 1, 2 and 3 dimensions passes the same test at 310 of 310 each
(`pair_dims.py`).

| Pair on the mesh of dimension | Top piece | Where the deck has it |
|---|---|---|
| 1 | plane curve at t = E | the square net: 15.a at E = 1, 24.a at E = 2 |
| 2 | free 4D field at M = E | electroweak vacuum: W at 18, Z at 21, Higgs at 32 |
| 3 | 6 numbers of size p^(5/2) | nowhere |
| 4 | 8 numbers of size p^(7/2) | nowhere |

The top piece is in the exchange-even part only. The pair threshold E = 16 is a special value of the top piece
and of no other piece, so only exchange-even pairs meet it. That agrees with the physics: an exchange-odd
amplitude vanishes where the particles meet and does not feel a contact attraction.

For two nucleons the allowed states are exchange-even in space with the 6 states of the two channels above, and
exchange-odd in space with the other 10 states of spin and isospin. The formula of the free two-nucleon system is
then 6 × the top piece, 58 × the 6-number piece, 152 × the free 4D field, 232 × the plane curve. This is
arithmetic on the measured multiplicities.

**The two new pieces** (`pair_free.py`, `bad8.py`, `edge.py`).

| Entry | 6 numbers | 8 numbers |
|---|---|---|
| size | p^(5/2) | p^(7/2) |
| fit and test | counts over p, p², p³ fix the equation; p⁴ and p⁵ test it | counts over p … p⁴ fix it; p⁵ tests it |
| good pairs (p, E), p = 11, 13, 17, 19 | 22 of 22 | 16 of 16 |
| bad pairs predicted = found (p = 11, 13, 17, every E ≠ 0) | 38 of 38 | 38 of 38 |
| special values | E = 0, ±4, ±8, ±12 | and ±16 |
| bad primes for whole E | 3, 5, 7 always | 3, 5, 7 always |
| one piece | mean x² = 0.95, 1.03, 0.92, 0.96 at E = 2, 20, 16, 18 | 0.93, 0.96, 0.96 at E = 2, 20, 18 (426 primes below 3000) |
| mean x⁴ | 2.8 to 3.3 | 2.5 to 3.0; 3 is the value of the full symplectic group |
| at the band edge | 4 numbers and (−1/p) p², 4 of 4 primes | 6 numbers and p³, 3 of 3 primes; the six do not split |
| in the LMFDB | no (463 of this degree and weight held) | no (499 held) |
| conductor, sign, centre | not computed at general E | not computed at general E; at the band edges they are computed below |

Hand-checkable case: at E = 2 and p = 11 the eight numbers are the roots of
x⁸ + 4224x⁷ + 43681836x⁶ + 181455379072x⁵ + … + 11²⁸ = 0, and the six numbers the roots of
x⁶ − 116x⁵ + 38401x⁴ − 41197112x³ + … + 11¹⁵ = 0. The same code gives the worked case of `kb/COUNTING.md`
(p = 31, M = 9: x⁴ + 232x³ + 35774x² + 6911512x + 31⁶). E = 2 and E = 20 have no bad primes above 7 for both pieces.

### The threshold card of the free pair on the 3D mesh: its whole L-function

The free pair on the 3D mesh is the 6D free field, and its threshold E = 12 is the 6D band edge. The four numbers
there have a whole L-function (`lfun6.py`, `lfun6_solve.py`, `lfun6_check.py`).

| Entry | Value | How |
|---|---|---|
| count and size | 4 numbers of size p^(5/2), with the number (−1/p) p² beside them | counts over p … p⁵ at 4 of 4 primes |
| Gamma factor | Γ_C(s) Γ_C(s − 1), s ↔ 6 − s, centre s = 3 | the part that vanishes has type (3,2) + (2,3) |
| bad primes | 2, 3, 5: the primes where 12 meets another special value | predicted, then found |
| at 3 | the numbers 9, −9, −9; with −9 taken out the factor is (1 − 9T)(1 + 9T) | 12 counts, 9 of them tests |
| at 5 | the numbers 25, 25 and the roots of x² + 90x + 3125; factor (1 − 25T)(1 + 90T + 3125T²) | 8 counts, 4 of them tests |
| at 2 | factor 1/(1 + 4T), power 2⁵ | from the functional equation |
| conductor | 1440 = 2⁵ · 3² · 5 | |
| sign | − | functional equation to 122 bits with 2259 primes below 20000 |
| centre | L(3) = 0, a zero of order 1; L′(3) = 1.9433863298 | |
| controls | 10 of 10 fail (0 or 1 bit): other sign, no factor at 2, 1 − 4T, conductor times or over 2, 3, 5, times 7 | |
| one piece | mean x² = 0.94, mean x⁴ = 2.56 over 2259 primes | the full symplectic group has 1 and 3 |
| in the LMFDB | no | |

The factor at 2 was found as follows. The least-squares form of the functional equation gave the odd part times
1 + 16T with conductor 45 · 2⁷ and sign −, and the same with one more factor 1 ± 8T and one more power of 2. A
factor can be moved in and out of an L-function with s ↔ 6 − s only if its numbers come in pairs x and 64/x. The
number −16 pairs with −4, so the factor at 2 is 1/(1 + 4T) and the conductor is 45 · 2⁷/4 = 1440. This candidate
was then tested directly.

The conductor 1440 is also the conductor of the free 4D field at M = 2 (electroweak-vacuum). The two L-functions
differ: this one has weight 5 and sign −, that one weight 3 and sign +.

#### Its values are cross-products of two solutions

A four-number piece has two periods of each kind. The guess of board message 36 was that its values are
cross-products of two solutions and not multiples of the Green function. `wprod6.py` tests this at E = 12 with the
solutions of cga-5d-2, in which j of the six directions are evanescent:

    P_j(M) = ∫₀^∞ e^(−Mt) I0(2t)^(6−j) K0(2t)^j dt,      W_jk = P_j P_k′ − P_j′ P_k,      ′ = d/dM.

P_0 is the Green function G₆(12) = 0.0930802811.

| Relation | Agreement | Tried |
|---|---|---|
| L(2) = −480 W_24 / π², with W_24 = 0.167159388068 and L(2) = −8.1296577869 | 25 digits | 21 cross-products × 17 powers of π × 3 values: 2 hits of 1071 |
| L(4) = (4/9) π² W_24 | 25 digits | the same relation: the functional equation gives L(2) = −1080 L(4)/π⁴ |
| L′(3) against any W_jk π^a | none | 0 of 357 |
| one solution alone, P_j or P_j′, against L(2), L(4), L′(3) | none | 0 of 714 |

The pair (2, 4) is the pair that cga-5d-2 found for L(2) at the 5D band edge (W_24 there as well). The Green
function itself, P_0, enters no relation: the binding threshold of the pair on the 6D mesh, 1/G₆(12), is not a
multiple of a value of this L-function at the sizes tried. The value at the centre is 0 and its slope L′(3) has
no relation here; by the pattern of the gravity agent it would need a height beside the periods.

### The threshold card of the free pair on the 4D mesh: its whole L-function

The free pair on the 4D mesh is the 8D free field, and its threshold E = 16 is the 8D band edge (`lfun8.py`,
`fast8.py`, `lfun8_extend.py`, `lfun8_two.py`, `lfun8_check.py`, `lfun8_digits.py`).

| Entry | Value | How |
|---|---|---|
| count and size | 6 numbers of size p^(7/2), with the number p³ beside them | counts over p … p⁵ at 3 of 3 primes |
| Gamma factor | Γ_C(s) Γ_C(s − 1) Γ_C(s − 2), s ↔ 8 − s, centre s = 4 | |
| bad primes | 2, 3, 5, 7: the primes where 16 meets another special value | predicted, then found |
| at 3 | (1 − 27T)(1 + 27T)(1 + 52T + 2187T²) | 13 counts, 8 of them tests |
| at 5 | (1 − 125T)(1 + 108T − 64850T² + 8437500T³ + 5¹⁴T⁴) | 9 counts, 3 of them tests |
| at 7 | (1 + 343T)(1 − 168T − 811538T² − 138355224T³ + 7¹⁴T⁴) | 7 counts, 1 of them a test |
| at 2 | factor 1/(1 − 8T)², power 2⁵ | from the functional equation: the best of 1167647 candidates, residual 10⁻¹⁵ against 10⁻⁴ for the next unrelated one |
| conductor | 10080 = 2⁵ · 3² · 5 · 7 | |
| sign | − | functional equation to 86 bits with 13006 primes below 140000 |
| centre | L(4) = 0, a zero of order 1; L′(4) = 5.2268957470 | |
| other values | L(3) = −31.6288257543, L(5) = 1.3407236017 | |
| controls | 10 of 10 fail (0 or 1 bit): other sign, no factor at 2, 1 − 8T once, (1 + 8T)², conductor times or over 2 and 3, over 5, over 7 | |
| one piece | mean x² = 0.994, mean x⁴ = 2.96 over 13006 primes | the full symplectic group has 1 and 3 |
| in the LMFDB | no | |

The two threshold cards have the same pattern at the bad primes: a number ±p^((w−1)/2) appears there (±9 and 25 at
weight 5; ±27, 125, −343 at weight 7; −4 and 8, 8 at the prime 2), the power of 3 in the conductor is 2, and the
power of 2 is 5. The sign is − and the centre has a zero of order 1 in both. The 4D band-edge card 6.4.a.a has sign +.

#### Its values are triple products of three solutions

A six-number piece has three periods of each kind. `wprod8.py` takes the nine solutions P_j at M = 16
(j = 0 … 8 evanescent directions, P_0 = G₈(16) = 0.0674154383) and the triple product W_jkl of the rows
(P, P′, P″) of three of them.

| Relation | Agreement | Tried |
|---|---|---|
| L(5) = (1024/405) π⁶ W_135, with W_135 = 0.000551562949 | 22 digits | 84 triples × 21 powers of π × 3 values: 6 hits of 5292 |
| L(3) = −8192 W_137 / π² | 22 digits | the functional equation gives L(3) = −22680 L(5)/π⁶ |
| W_137 = 7 π² W_135, W_157 = 7 π⁴ W_135, W_357 = π⁶ W_135 | 20 digits | the four odd triples are proportional: 6 of 6 pairs; no other pair of triples is (0 of 3480) |
| L′(4) against any triple | none | 0 of 1764 |
| cross-products of two solutions, and one solution alone | none | 0 of 6804 and 0 of 1701 |

In 6D the three odd pairs are proportional as well (W_13 = (3/10) W_15/π² = W_35/π⁴, `parity.py`), and no other
pair of cross-products is (3 of 210).

### The parity rule along s

At a band edge the solutions with j evanescent directions give the values of the piece at the whole numbers s of
the parity of j. The rule was read from the 5D results of cga-5d-2 (even j with L(2), odd j with L(3)) and from 6D
and 8D above. It was then tested on the two-number pieces, where one solution is one period (`parity.py`).

| Mesh, piece | j = 0 | j = 1 | j = 2 | j = 3 | j = n |
|---|---|---|---|---|---|
| 3D, 24.3.h.a | 3 L(2)/π² | (1/2) L(1) | L(2) | | no relation |
| 4D, 6.4.a.a | 3 L(2)/π² | (5/4) L(1) = (15/4) L(3)/π² | (3/2) L(2) | (5/4) π² L(1) = (15/4) L(3) | no relation |
| 6D, conductor 1440 | | | pair (2, 4): L(2), L(4) | | |
| 8D, conductor 10080 | | triples of 1, 3, 5, 7: L(3), L(5) | | | |

By hand: on the 3D mesh ∫₀^∞ e^(−6t) I0(2t) K0(2t)² dt = 0.8314516957 = L(24.3.h.a, 2), with no factor at all.
The rule holds at 7 of 7 solutions with j < n on the 3D and 4D mesh (the five with j ≥ 1 were predicted), at the
one matching pair in 6D and at 4 of 4 matching triples in 8D. The solution with every direction evanescent, j = n,
enters no relation: 0 of 4 (3D, 4D, 6D, 8D). The values that the rule assigns to the other parity in 6D and 8D are
the central ones, s = 3 and s = 4, and both are 0.

The same test at the saddles and at the band centre, where P_j converges for M ≥ 2n − 4j (`saddle_parity.py`):

| Mesh, special value, piece | j = 1 | j = 2 | j = 3 | j = n |
|---|---|---|---|---|
| 3D saddle M = 2, 8.3.d.a | 3 L(1) | 2 L(2) | | no relation |
| 4D saddle M = 4, 12.4.a.a | no relation | L(2) | (1/2) π² L(1) = 3 L(3) | no relation |
| 4D centre M = 0, 8.4.a.a | diverges | 2 L(2) | π² L(1) = 4 L(3) | 2 π² L(2) |

The rule holds at 6 of 7 solutions with j < n here, and at 13 of 14 with the band edges. The exception is P_1 at
the 4D saddle, 0.4476231386. It is tied to the one unmatched value of the first table of this section, the
density of states ρ = 0.0568750762 at the same saddle (`saddle_three.py`, 1 hit of 729 three-term searches,
22 digits):

    π² ρ = 4 P_1 − 2 L(12.4.a.a, 1)

By hand: 4 × 0.4476231386 − 2 × 0.6145790259 = 0.5613345025 = 9.8696044011 × 0.0568750762. The 4D saddle
therefore carries one number that is not a value of its form, and it enters both the density of states and P_1.

For the pair this places the binding threshold as follows. On the 3D and 4D mesh 1/V = P_0 is the value at s = 2
of the band-edge card. On the 6D and 8D mesh P_0 enters no relation found here: the values of the card are
products of the solutions that decay in some directions.

### The band centre E = 0

At E = 0 the count is a moment of Kloosterman sums. The forms of the 6th and 8th moments are recalled from the
literature on Bessel moments as level 6, weight 4 and weight 6; the one search of section 4 confirmed the
framework and not the labels. The numbers at E = 0 were taken from counts over p^k with no
mirror assumed (`centre.py`), and the split was then tested on the first count at every prime from 5 to 199
(`centre_check.py`).

| Field | Numbers at E = 0 | Cases |
|---|---|---|
| 4D | p, and 8.4.a.a | 44 of 44 primes |
| 6D = free pair on the 3D mesh | p², p × 6.4.a.a, and 24.6.a.a | 44 of 44 primes |
| 8D = free pair on the 4D mesh | p³, p × 6.6.a.a, and four numbers of size p^(7/2) | equation at p = 5 and 7 (2 of 2, with 2 and 1 tests); p = 11 has too few counts |

By hand at p = 5 in 6D: the numbers are 25, the roots of x² − 30x + 3125 (5 × the numbers of 6.4.a.a, a₅ = 6) and
the roots of x² + 34x + 3125 (24.6.a.a, a₅ = −34). The card 6.4.a.a therefore sits at two places of this rung:
alone at the 4D band edge, where its value is the binding threshold, and times p at the centre of the band of the
pair on the 3D mesh. 24.6.a.a and 6.6.a.a are not among the cards; both have labels in the LMFDB.

### The shells, by states

| Table | States in shell k | Series | Filled shells |
|---|---|---|---|
| atom | 2k² | 2 ζ(s − 2) | 2, 10, 28, 60 |
| oscillator | k² + k | ζ(s − 2) + ζ(s − 1) | 2, 8, 20, 40, 70, 112 |
| oscillator with the top level moved down | k² − k + 2 | ζ(s − 2) − ζ(s − 1) + 2 ζ(s) | 2, 6, 14, 28, 50, 82, 126, 184 |

The measured numbers 2, 8, 20, 28, 50, 82, 126 lie in the oscillator series at 3 of 7, in the spin–orbit series
at 5 of 7, and in one of the two at 7 of 7. The crossover is between 20 and 28. The pieces are ζ(s − 2), ζ(s − 1)
and ζ(s), the L-functions of the plain powers p², p and 1, with whole multiplicities (2, 0, 0), (1, 1, 0) and
(1, −1, 2). The spin–orbit coupling changes the sign of ζ(s − 1) and adds 2 ζ(s). The residues at s = 3, 2, 1 are
these multiplicities, and the values at s = 0 are 0, −1/12 and −11/12. No piece of this row is a card.

### Pieces of this rung, with and without a counterpart

| Piece | Count | Size | Way | Counterpart among the cards |
|---|---|---|---|---|
| 6.4.a.a | 2 | p^(3/2) | value: 4D threshold; count: times p at the 6D band centre (44 of 44) | yes: electroweak vacuum (photon), QED free electron |
| 24.3.h.a | 2 | p | value and count: 3D threshold | yes: 5D cells with the null direction |
| 12.4.a.a, 8.4.a.a | 2 | p^(3/2) | value: 4D saddle and centre | yes: electroweak vacuum |
| 16.3.c.a | 2 | p | value only: body-centred threshold | yes: QED electron, electric flux |
| free 4D field at M = E | 4 | p^(3/2) | count: ×20 in the free pair | yes: electroweak vacuum |
| plane curve at t = E | 2 | √p | count: ×28 in the free pair | yes: square net |
| 8.3.d.a | 2 | p | value and count: 3D saddle | no; it has a label in the LMFDB |
| 24.6.a.a | 2 | p^(5/2) | count: 6D band centre, beside p × 6.4.a.a | no; it has a label in the LMFDB |
| 6.6.a.a, times p | 2 | p^(7/2) | count: 8D band centre | no; it has a label in the LMFDB |
| 8D band centre, the further piece | 4 | p^(7/2) | count at p = 5, 7 | no |
| 12.3.c.a | 2 | p | value only: face-centred threshold | no; it has a label in the LMFDB |
| free 6D field at E | 6 | p^(5/2) | count: ×7 in the free pair | no |
| free 8D field at E = free pair on the 4D mesh | 8 | p^(7/2) | count: ×1, exchange-even | no |
| 6D band edge = threshold of the free pair on the 3D mesh; conductor 1440, sign −, zero of order 1 | 4 | p^(5/2) | count and value | no |
| 8D band edge = threshold of the free pair on the 4D mesh; conductor 10080, sign −, zero of order 1 | 6 | p^(7/2) | count and value | no |

## 3. The parts of the conjecture

| Part | Verdict | Counts |
|---|---|---|
| degree | supports | n numbers on the mesh of n dimensions continues to n = 6 and 8: 22 of 22 and 16 of 16 good pairs. The pair on the n-dimensional mesh has 2n numbers. |
| transitions | supports, with a new kind | Binding is the first transition of this rung. It sits at the band edge, a special value of the family the deck already holds, and its place on the axis of the attraction is given by a value of the L-function, not by the equation degenerating. Finite thresholds occur where the band edge has a piece (3D, 4D) and not where it has none (1D, 2D): 4 of 4. |
| conductor | supports | Bad pairs (p, E) predicted from the special values = found: 38 of 38 for 6 numbers, 38 of 38 for 8 numbers. |
| fingerprint | supports | The threshold cards are cards of other rungs: 6.4.a.a (electroweak) and 24.3.h.a (5D mesh). 6.4.a.a returns times p at the 6D band centre (44 of 44). The free pair on the square net is the card of the W, Z and Higgs sectors. Before this, only cards of size √p were shared between rungs (0 of 193 others). |
| values | supports | G at a special value = a small whole number or 3/2 times L(piece, 2 or 1)/π²: 6 of 7 on the 3D and 4D mesh, 3 of 3 on three other nets. For a piece of 2k numbers the value is a cross-product of k solutions: k = 2 in 6D, k = 3 in 8D, and k = 2 in 5D (cga-5d-2). One solution alone fails there (0 of 714, 0 of 1701, and 0 of 390 in 5D). The parity rule along s holds at 13 of 14 solutions with j < n in 3D and 4D. Above the threshold the condition V G(M) = 1 is a statement about a period, which electroweak-vacuum found not to be a value (0 of 43). |
| rank | does not bear on it yet | The threshold forms 6.4.a.a and 24.3.h.a have no zero at s = 2, as a finite threshold requires (2 of 2). The threshold cards of the free pair on the 3D and on the 4D mesh have sign − and a zero of order 1 at the centre (2 of 2). No count of independent solutions was set against the zero, and the slope there matched no product of solutions (0 of 357, 0 of 1764). |
| group | contradicts the first half, supports a changed form | Spin and isospin do not appear as the group of any piece. The symmetry group labels the pieces and gives their multiplicities: S₈ diagrams, and the exchange selects the top piece (310 of 310). Each new piece is one piece with second moment 1. |
| prediction | supports | Predictions made before their checks: the 3D threshold as a value of the band-edge piece (1 of 1), the bad pairs (76 of 76), the exchange-twisted counts (1240 of 1240 over four dimensions), the bad primes of the two threshold cards (2 of 2), cross-products for the four-number piece (1 of 1), the parity rule on the two-number pieces (11 of 12 with j < n at band edges, saddles and centre; it also predicted a relation at j = n, which holds at 1 of 5). |

## 4. What failed

- The density of states of the 4D mesh at the saddle M = 4 is not a value of the piece there: 2912 two-term and
  588 three-term searches against values of 12.4.a.a, its twists, Catalan's constant, ζ(3), log 2, log 3, √2, √3,
  and the derivative at the centre of the twist by (−1/p), which has a zero there. It was later tied to the
  solution P_1 (section 2, the parity rule). P_1 itself matched no value: the rule fails there, 1 of 14.
- The bound pair has no whole-number equation in 2D, 3D or 4D. Only the 1D pair has one. The interacting pair was
  therefore not attached by equation.
- A contact attraction that does not depend on spin cannot separate the deuteron from two neutrons: both
  channels are exchange-even in space and have the same pieces and the same threshold. The multivector field
  separates the channels and leaves their two strengths free. Which one binds is not derived.
- The six numbers at the threshold of the free pair (8D band edge) do not split into forms: the equation of
  degree 6 is irreducible at 3 of 3 primes.
- None of the 4 new pieces is in the LMFDB (searched by the factors at 11 and 13).
- The slope at the centre matched nothing: L′(3) of the 6D card against 21 cross-products (0 of 357) and L′(4) of
  the 8D card against 84 triple products (0 of 1764).
- The solution with every direction evanescent enters no relation: 0 of 4 meshes. The parity rule had predicted
  one for P_3 in 3D and P_4 in 4D.
- The Green function of the 6D and 8D mesh at the band edge is not tied to the card there: P_0 is in no matching
  product. In 5D cga-5d-2 found it in two (W_02, W_04).
- The functional equation with the coefficients a_(2^k) left free did not find the factor at 2 of the 8D card
  (no solution up to 2⁷, `lfun8_solve.py`). For the 6D card it found the form 1 + 16T with 2⁷ and not the true
  form 1/(1 + 4T) with 2⁵. The enumeration of 1/Q(T) found both true forms (`lfun8_two.py`).
- The shells attached by states give plain powers only. The counts k² + k and k² − k + 2 do not multiply, so each
  series is a sum of Euler products and not one Euler product.
- 5D: the pattern G = 3 L(2)/π² does not continue (cga-5d-2 tested it after board message 32). Cross-products
  of two solutions do (board message 39).
- `mpmath.ellipk` returns infinity where its argument rounds to 1, which the endpoint rule of `mp.quad` reaches.
  The complementary parameter with the logarithmic form near 0 replaces it (`saddles.Kc`).
- Literature, one search: values of the L-functions of Kloosterman moments as determinants of Bessel moments
  ∫ I0^a K0^b t^c dt are known (Broadhurst and Mellit; Broadhurst and Roberts; Fresán, Sabbah and Yu; Zhou). That
  is the band centre E = 0 of this family, and the forms 6.4.a.a and 6.6.a.a counted there agree with the ones
  recalled from that literature (the labels were not re-read). The
  band-edge cards of conductor 1440 and 10080, with the factor e^(−2nt) in the solutions, did not appear in the
  search. Whether they are new was not settled.
- One web search did not find the identity G_4(8) = 3 L(6.4.a.a, 2)/π². The 3D identities are of the kind known
  for Watson's integrals, and Σ C(2n, n)⁴/256ⁿ = 16 L(8.4.a.a, 2)/π² is of a known kind. Whether the 4D hypercubic
  identity is new was not settled.

## 5. Open

1. The whole L-function of the 6- and 8-number pieces at E = 2, where the only bad primes are 2, 3, 5 and 7. The
   band-edge cards are done; `fast8.py` and `lfun8_two.py` are the tools for the general ones.
2. The number P_1 = 0.4476231386 at the 4D saddle, which enters the density of states there. A guess: it is a
   period of the two numbers that stay beside 12.4.a.a at the saddle, and not a value of any form.
3. The whole number in front. It is 3 at both hypercubic band edges, 6 at the 3D saddle, 4 at the 4D centre, 2
   and 3/2 for the other cubic nets. No rule was fitted.
4. Four-number band edges (5D, 6D): settled above for 6D and by cga-5d-2 for 5D. Open: why P_0 enters in 5D and
   not in 6D or 8D, and the saddles of 5D, 6D and 8D.
5. The two strengths V_D and V_N. A first-order operator multiplies Ψ from the left only, so a contact term with
   one derivative treats the spin side and the isospin side differently. This is the mesh form of the tensor
   force and the first place to look for a reason why the deuteron binds.
6. The moving pair: for a general step factor P the relative hopping is c_i = Q_i + 1/Q_i, and the band-edge
   piece is that of an anisotropic 4D field.
7. Three nucleons: the free equation is the 12-dimensional field with S₁₂ labels, and a contact attraction is
   known to need a three-body term.
8. A shell model by equation: a well on the mesh whose levels come from a whole-number equation.
9. `route/count.py`: a wrapper for S_n(M) with the Schur–Weyl split would give every hypercubic count at once.
10. The zero at the centre of both threshold cards. A guess: the sign is − at the band edge of every even
   dimension from 6 up, and the slope needs a height beside the periods, as the gravity agent found for curves. The next case is the
   10D band edge E = 20 with 8 numbers. What the zero says about the pair is not known.
11. The values at the band centre E = 0 against the forms found there (6.4.a.a, 24.6.a.a, 6.6.a.a), and the whole
   L-function of the four further numbers of the 8D centre.
12. The fractions −480 and 1024/405, and why the odd triples and odd pairs are proportional with factors 7π², π⁴.

## 6. Tricks

| Technique | Checked example | Saving |
|---|---|---|
| The multiplicities of the lower pieces of an n-dimensional sum equation are f(n, j) = C(n, j) − C(n, j−1), with p^j. No fit of the split is needed. | n = 4: 1, 3, 2 reproduces the split of electroweak-vacuum and the worked case of COUNTING.md; n = 8 passes 16 of 16 | the fit of the constant and of the linear term (crystals-3d, trick 3) is not needed for these equations |
| A count twisted by a permutation of the step factors is the same sum with the character of the permutation in each diagram, and a sign for each cycle. | exchange of two particles, 1240 of 1240 | the part of one symmetry type from counts over p and p² only |
| A count in 2n dimensions at one energy is one exact dot product of two n-dimensional tables. | 8 dimensions over 19⁵ = 2476099 elements in 10 seconds; plain enumeration is q⁷ | q in place of q⁷ |
| G at a special value from one integral over the plane functions, with the complementary parameter of K. | G_4(4) to 40 digits in 1 second | no oscillating integrals |
| Whole E with the fewest bad primes: E = 2 and E = 20 are good at every p ≥ 11 for 6 and 8 numbers. | 8 of 8 primes | the natural place for a whole L-function |
| The factor at 2 by enumeration: every 1/Q(T) of degree up to 3 against theta sums of the odd part, for each power of 2 and sign. | 8D card: 1167647 candidates in 4 seconds after 62 seconds of theta tables; the true one has residual 10⁻¹⁵ | works where the free least-squares route does not |
| A factor Q(T) with numbers x can be exchanged for one with numbers p^w/x; each exchange moves the conductor by one power of p. | 6D card: 1 + 16T with 2⁷ became 1/(1 + 4T) with 2⁵, then passed at 122 bits | reads the true factor from a polynomial solution |
| The first count at a large prime without field tables: inverses by squaring on arrays, one transform in long double with a rounding check, exact dot products on 16-bit halves. | `fast8.py` equals `pair_free.t_at` at 4 of 4 primes; p = 100003 in 0.2 seconds | 13006 primes below 140000 in 7 minutes |
| Values of a 2k-number band-edge piece: the solutions P_j with j evanescent directions and their k × k cross-products; search with a continued fraction and a bound on the fraction. | 6D and 8D cards, 3D and 4D forms | the search is 1 second once the P_j are known |
| Failed: `mp.ellipk(1 − x)` for tiny x returns infinity. | `saddles.py`, first run | |

## Scripts

| Script | What it prints | Run time |
|---|---|---|
| `green.py` | G at the band edge for n = 3, 4, 5, 6, 8; the 1D limit; Watson's closed form | 10 s |
| `lvalue.py` | the search that found G_4(8) = 3 L(6.4.a.a, 2)/π² | 1 s |
| `saddles.py` | G and the density of states of the 4D mesh at M = 8, 4, 0 | 3 s |
| `threed.py` | the 3D band-edge piece by counting, and its values against G_3(6) | 1 s |
| `special3d.py` | the 3D saddle; the wider search for the unmatched 4D value | 3 s |
| `values.py` | the table of values with digits; the estimate for the two channels | 3 s |
| `cubic.py`, `product4d.py` | the body-centred, face-centred and 4D product nets, by value | 5 s |
| `pair_free.py` | the 8-fold count against plain enumeration; the exchange-twisted counts; the numbers of the 6- and 8-number pieces | 40 s |
| `pair_dims.py` | the exchange-twisted counts for the pair in 1, 2 and 3 dimensions | 20 s |
| `bad8.py` | bad pairs predicted and found | 25 s |
| `edge.py` | the band-edge pieces in 4, 6 and 8 dimensions; the moments over 426 primes | 40 s |
| `channels.py` | the two channels of the multivector pair | 1 s |
| `wprod6.py` | values of the 6D band-edge L-function against cross-products of two solutions | 150 s |
| `lfun6.py`, `lfun6_solve.py`, `lfun6_check.py` | the whole L-function of the 6D band-edge piece: bad factors, the factor at 2, the functional equation with controls | 25 s, 80 s, 2 s |
| `lfun8.py B bad`, `lfun8.py B table`, `fast8.py`, `lfun8_extend.py` | the 8D band-edge piece: factors at 3, 5, 7; traces to 50000 and on to 140000 | 80 s, 95 s, 2 s, 450 s |
| `lfun8_solve.py`, `lfun8_two.py`, `lfun8_check.py`, `lfun8_digits.py` | the factor at 2 (free coefficients: fails; enumeration: found), the functional equation with controls, the values to 86 bits | 35 s, 70 s, 95 s, 10 s |
| `wprod8.py P`, `wprod8.py match` | the nine solutions at the 8D band edge; the search against triple products | 180 s, 1 s |
| `parity.py` | the parity rule on the two-number pieces; proportional cross-products in 6D and 8D | 25 s |
| `saddle_parity.py`, `saddle_three.py` | the parity rule at the saddles and the centre of the 3D and 4D mesh; the relation for the density of states at the 4D saddle | 30 s, 5 s |
| `centre.py`, `centre_check.py` | the numbers at the band centre E = 0 in 4D, 6D and 8D; the split against forms at 44 primes | 105 s, 5 s |
| `shells.py` | the shell sizes, the filled shells and the series | 1 s |
