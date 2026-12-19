# Crystals in three dimensions: simple cubic, body-centred cubic, face-centred cubic, diamond

Areas: semiconductor (an electron hopping), plasmas (a screened charge), nuclear (meson exchange, the Yukawa
equation). Date: 2026-12-18. Every number below is printed by a script in this folder, except the ratios of
three failed readings in section 4, which come from earlier versions of `readings.py`.

| Script | What it does | Time |
|---|---|---|
| `equations.py` | the four equations from the RCSR cells, their checks, the special values (tasks 1, 2) | 5 s |
| `counts.py` | fast counts over fields of p^k elements, checked against plain enumeration | 1 s |
| `per_prime.py` | the numbers at each prime, what they are built from, the conductor part (task 3) | 12 s |
| `readings.py` | Green function and density of states by direct sums, against the periods of the curves (task 4) | 90 s |
| `prediction.py` | three predictions for the diamond net, each stated from the row and then computed directly (task 6) | 15 s |
| `extras.py` | the relation curve of pcu and fcu, the degree-3 conductor at three energies, values at s = 1, the group | 40 s |
| `row.py` | writes `row.json` from the results of the others | 1 s |

## 1. The model

**Cells.** The nets pcu, bcu, fcu and dia are read from `data/rcsr/RCSRnets-2019-06-01.cgd`. Each has one kind of
vertex and one kind of edge. The edge in the file is moved by the point group of the vertex, and the number of
neighbours is checked against the number RCSR states: 6, 8, 12 and 4. The field sits on the vertices. Faces and
volumes are not used by a hop.

**Equation.** A hop is a sum over the edges at a vertex. A wave multiplies the field by X, Y, Z for a step along
the three primitive directions, so the sum over neighbours is a Laurent polynomial tau(X, Y, Z), and the wave has
energy E = tau.

| Net | Equation in primitive steps | Uniform wave X = Y = Z = 1 |
|---|---|---|
| pcu, simple cubic | X + 1/X + Y + 1/Y + Z + 1/Z = E | E = 6 |
| bcu, body-centred cubic | X + 1/X + Y + 1/Y + Z + 1/Z + XYZ + 1/(XYZ) = E | E = 8 |
| fcu, face-centred cubic | (1 + X + Y + Z)(1 + 1/X + 1/Y + 1/Z) − 4 = E | E = 12 |
| dia, diamond (silicon) | E² = (1 + X + Y + Z)(1 + 1/X + 1/Y + 1/Z) | E = ±4 |

The sign is that of a hop with amplitude +1, and the limit is the uniform wave, which has E = number of
neighbours in all four cases. Diamond has two vertices in the cell. Its hop is a 2 × 2 array with f = 1 + X + Y + Z
and f(1/X, 1/Y, 1/Z) off the diagonal, so E² = f f*.

In half steps x, y, z along the cube axes the same sums are (x + 1/x)(y + 1/y)(z + 1/z) for bcu and
u₁u₂ + u₂u₃ + u₁u₃ with u = x + 1/x for fcu. Both identities are checked symbolically.

**Screened charge and Yukawa.** The Laplace operator on the simple cubic net is 6 minus the hop. The equation
(Laplace + K) φ = source has the wave equation 6 + K − tau = 0, which is the pcu family at t = K + 6. For a
plasma K is the inverse square of the screening length, and for meson exchange K is (meson mass × mesh step)².
The limit K = 0 is the uniform wave at t = 6.

**Families and maps (task 1).**

| System | Family | Map | Status |
|---|---|---|---|
| electron on pcu | pcu | t = E | |
| electron on bcu | bcu | t = E | |
| electron on fcu | fcu | t = E | |
| electron on dia | fcu | t = E² − 4 | exact identity, as honeycomb is the triangular family at t = E² − 3 |
| screened charge, Yukawa on pcu | pcu | t = K + 6 | exact |
| pcu against fcu | one family after a 2-to-1 change of parameter | t_pcu² = t_fcu (12 − t_fcu)/(t_fcu + 4) | measured: 1940 of 1940 cases |
| bcu against the others | no map | | bcu has level 2, the others level 6 (section 2) |

The pcu–fcu relation was tested over the fields of p elements, 5 ≤ p < 200: for every t' where the right side is a
square s², the pair of numbers of pcu at s and of fcu at t' agree up to one sign. Over the fractions the relation
is the curve y² = x(12 − x)(x + 4) with x = t_fcu and y = t_pcu(t_fcu + 4). It has conductor 24, rank 0 and 8
points of finite order, so the only pairs in fractions are (t_fcu, t_pcu) = (0, 0), (12, 0), (4, ±2) and
(−12, ±6). Each pairs a special value of one net with an energy of the other where the L-function splits
(section 2, group). No two smooth energies of the two nets, whole or fractional, carry the same numbers.

**Special values (task 2).** The surface t − tau = 0 is singular exactly at the critical values of tau, found by
elimination. The same energies were found directly as the critical points of the band on real waves.

| Family | Special value | On real waves | Kind |
|---|---|---|---|
| pcu | −6, 6 | band edges | single wave |
| pcu | −2, 2 | saddle energies | single wave |
| bcu | −8, 8 | band edges | single wave |
| bcu | 0 | saddle energy, reached along lines of waves | line |
| fcu | −4 | band edge, reached along lines of waves | line |
| fcu | 0 | saddle energy | single wave |
| fcu | 12 | band edge | single wave |
| dia | 0 | the two bands touch along lines | from fcu −4 |
| dia | ±2 | saddle energies | from fcu 0 |
| dia | ±4 | band edges | from fcu 12 |

The special values from elimination equal the energies of the critical points of the band on a grid of real
waves at 3 of 3 families (10 of 10 values). The band on the grid runs over [−6, 6], [−8, 8], [−4, 12] and
|E| ≤ 4.

## 2. The row

**Degree.** Each prime gives three numbers of size p for each of the three families. The count splits as follows,
with chi the square test in the field of q = p^k elements.

```
pcu   N = q² + (−3 + 2 chi(t²−4) + chi((t²−4)(t²−36))) q + 5 + c_q
bcu   N = q² + (−5 − 3 chi(−1) + chi(t²−64) + 3 chi(−(t²−64))) q + 13 + 12 chi(−1) + c_q     (half steps)
fcu   N = q² + (−4 + 3 chi(t(t+4)) + chi(t(t−12))) q + 11 + c_q
```

c_q is the sum of two numbers x^k and (p²/x)^k. The third number is ±p; counting cannot tell it from the other
terms in q. The split was fitted on p ≤ 23 and then tested on every good (p, t) with 5 ≤ p ≤ 47.

| Family | \|c_p\| ≤ 2p | count over p² predicted from the count over p | count over p³ predicted (p ≤ 19) |
|---|---|---|---|
| pcu | 271 of 271 | 271 of 271 | 48 of 48 |
| bcu | 284 of 284 | 284 of 284 | 54 of 54 |
| fcu | 284 of 284 | 284 of 284 | 54 of 54 |

For bcu the equation in primitive steps and the half-step form give the same pair of numbers at 36 of 36 cases.

**What the three numbers are built from.** A curve with numbers a, b at p (a b = p, a + b = a_p) has
a² + b² = a_p² − 2p.

| Family | Built from | Test | Result |
|---|---|---|---|
| bcu | one curve over the rationals, j = (t² − 16)³/t² | c_p = chi_p(t² − 64)(a_p² − 2p) | 973 of 973 cases, 23 energies |
| fcu | the level-6 curve over the field of h, h² + (12 + t)h + 36 + 9t = 0 | at a prime of the field over p: \|c_p\| = \|a² − 2p\| if its residue field has p elements, \|a\| if p² | 1966 of 1966 cases, 48 energies |
| pcu | the level-6 curve over the field of h, (h+6)²(h+12)² = t² h(h+8)(h+9) | the same | 928 of 928 cases, 23 energies |

The level-6 curve has j = (h+6)³(h³+18h²+84h+24)³ / (h (h+8)³ (h+9)²). The formulas for j were taken from the
theory of these surfaces as a guide and are accepted only through the tests above, at primes below 200.

The answer to "is it one elliptic curve as a², p, b²" is therefore: yes for bcu at every whole energy tried; for
fcu only where t(t − 12) is a square (t = 16, the curve 20.a); for pcu at no whole energy except t = 0 (36.a,
which has complex multiplication). Elsewhere the curve lives over a field of degree 2 (fcu) or 4 (pcu), and the
sign and square class of a_p² show it:

```
fcu   2p + psi c_p = m²          if psi = 1,     = 3 m²          if psi = −1,    psi = chi_p(t(t−12))          1264 of 1264
pcu   2p + psi c_p = m² or 3m²   if psi = 1,     = 2m² or 6m²    if psi = −1,    psi = chi_p((t²−4)(t²−36))   1154 of 1154
```

Worked case, bcu at E = 10 and p = 7. The equation (x + 1/x)(y + 1/y)(z + 1/z) = 3 has 24 solutions modulo 7. Here
chi(−1) = −1 and chi(36) = 1, so 24 = 49 − 4·7 + 1 + c and c = 2. The curve 40.a (y² = x³ − 7x − 6) has a₇ = −4, and
a₇² − 2·7 = 2.

**Identification.** The LMFDB holds no L-function of degree 3 and weight 2 at the conductors tried (121, 1600),
so the rows name the curve. For bcu the curve is the twist of least conductor. Where the degree-3 L-function is
the plain symmetric square of a curve over the rationals, PARI builds it and its functional equation checks:

| Energy | Curve | Conductor of the degree-3 L-function | Functional equation |
|---|---|---|---|
| bcu t = 10 | 40.a | 400 = 2⁴ · 5² | holds to 50 bits |
| bcu t = 17 | 17.a | 289 = 17² | holds to 47 bits |
| fcu t = 16 (diamond E² = 20) | 20.a | 100 = 2² · 5² | holds to 52 bits |

| bcu, t | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 9 | 10 | 12 | 16 | 17 | 24 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| curve | 49.a | 1800.d | 9075.c | 36.a | 7605.b | 1176.b | 1575.d | 867.a | 40.a | 300.a | 36.a | 17.a | 768.g |
| twist D | −7 | −15 | −55 | −3 | −39 | −7 | −15 | 17 | none | 5 | 12 | none | 8 |

The L-function of bcu at t is the symmetric square of the curve, twisted by the square test of D, where D is the
discriminant of the field of √(t² − 64). `row.json` holds all 23 energies (20 with a label; at t = 21, 22, 23 the
conductor is above the LMFDB's range). The curves 49.a and 36.a have complex multiplication.

**Strip, simple cubic.** "Pieces" is the number of pieces of the L-function (group, below).

| t | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 10 | 18 | 19 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| where | inside | inside | saddle | inside | inside | inside | edge | outside | outside | outside | outside | outside |
| curve over | rationals, 36.a | degree 4 | | degree 4 | degree 4 | degree 4 | | degree 4 | degree 4 | degree 2 | degree 4 | degree 4 |
| pieces | 2 | 1 | | 2 | 1 | 1 | | 1 | 1 | 2 | 2 | 1 |
| bad primes ≥ 5 | none | 5, 7 | | 5 | 5 | 7, 11 | | 5, 13 | 5, 7 | none | 5 | 7, 13, 17 |

**First rows for plasmas and nuclear (task 5).** The screened charge and the Yukawa equation on the simple cubic
net are the pcu family at t = K + 6, outside the band for every K > 0. The Green function at the origin is the
potential at the place of the unit source, here the direct sum over 200³ real waves.

| K | t | Curve lives over | Pieces | Bad primes | G at the origin |
|---|---|---|---|---|---|
| 1 | 7 | field of degree 4, discriminant 4225 | 1 | 2, 5, 13 | 0.17052380694853 |
| 2 | 8 | degree 4, 176400 | 1 | 2, 3, 5, 7 | 0.14093148811272 |
| 3 | 9 | degree 4, 148225 | 1 | 2, 3, 5, 7, 11 | 0.12142743222485 |
| 4 | 10 | degree 2, 24 | 2 | 2, 3 | 0.10714704138241 |
| 5 | 11 | degree 4, 1221025 | 1 | 2, 5, 13, 17 | 0.09609557485185 |
| 6 | 12 | degree 4, 176400 | 1 | 2, 3, 5, 7 | 0.08722978202246 |
| 12 | 18 | degree 4, 1600 | 2 | 2, 3, 5 | 0.05663527565574 |

`row.json` holds K = 1 to 18. At all 18 the reading (4π²G)² = W₁W₂W₃W₄ of the readings table holds to 3 · 10⁻¹⁵.
The limit K → 0 is the band edge t = 6, where the surface degenerates.

**Strip, diamond (t = E² − 4 in the fcu family).**

| E | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| t | −4 | −3 | 0 | 5 | 12 | 21 | 32 |
| where | bands touch | inside | saddle | inside | edge | outside | outside |
| curve over | | field of √5 | | field of √−35 | | field of √21 | field of √10 |
| pieces | | 2 | | 1 | | 1 | 1 |
| bad primes ≥ 5 | | 5 | | 5, 7 | | 5, 7 | 5 |

**Conductor.** The bad primes of the degree-3 L-function were read from the curve: for bcu the primes of the
conductor of the least twist together with the primes of D; for fcu and pcu the primes that ramify in the field of
h together with the primes where the curve has bad reduction that no twist by a square root removes. This is a
reading from the curve and not a count. The primes 2 and 3 (for bcu the prime 2) are bad at most energies and
are left out of the comparison.

| Family | Energies | Plain rule: bad primes = primes where t meets a special value | Refined rule |
|---|---|---|---|
| bcu | 23 | 20 | 23 |
| fcu | 48 | 45 | 48 |
| pcu | 23 | 21 | 23 |

The refined rule: a special value of the kind "single wave" counts only when t meets it to odd order; a special
value of the kind "line" and a prime in the denominator of t always count. The eight failures of the plain rule
are all of this kind. By hand: bcu at t = 17 has distances 9 = 3² and 25 = 5² to the band edges and 17 to the
saddle energy 0. The curve is 17.a, D = 1, and the only bad prime is 17.

In the three cases of the table under Identification the primes of the degree-3 conductor are the primes of the
conductor of the curve.

Comparison with four dimensions (board, messages 2 and 11). In these strips a prime meets a single-wave special
value to an even power only in 9 cases at 8 energies, the 8 where the plain rule fails, and the prime is good at
9 of 9. A special value of the kind "line" is met to an even power in 3 cases (bcu t = 9 and 18 at the prime 3,
fcu t = 21 at 5), and the prime is bad at 3 of 3. On the 4D strip of `electroweak-vacuum` the prime is bad at 14
of 14 even-power cases (`mining/electroweak-vacuum/even_powers.py`). Both agents make the same guess: on a
surface (3D mesh) the turn of the solutions round a single-wave special value is a reflection, which the square
root of the distance removes at an even power, and on a curve (2D) or a threefold (4D) it is a shear, which no
power removes. The guess predicts that even-power primes are good on the 5D mesh.

**Group.** The three numbers at p multiply to psi(p) p³ with psi the square test of D (bcu: t² − 64; fcu:
t(t − 12); pcu: (t² − 4)(t² − 36)). Their sum divided by p is x_p. It was taken from the counts themselves at the
300 primes 5 ≤ p < 2000, for every whole energy of the strips.

| Family | Energies | Second moment near 2, half the primes with a = 0 | The other energies: mean of moments 1 to 4 | The other energies: most primes with a = 0, of 300 |
|---|---|---|---|---|
| pcu | 23 | t = 0, 3, 10, 18 (1.82 to 1.96; 152 to 157 of 300) | −0.02, 0.96, −0.07, 2.67 | 19 |
| bcu | 23 | t = 1, 4, 16 (1.89 to 1.91; 153 to 158 of 300) | −0.03, 0.97, −0.06, 2.83 | 14 |
| fcu | 48 | t = −12, −6, −3, 4 (1.88 to 1.95; 152 to 157 of 300) | −0.01, 0.95, 0.00, 2.67 | 20 |

The orthogonal group of three dimensions gives 0, 1, 0, 3. The second moment counts the pieces of the
L-function: 1 for one piece, 2 for two. At 83 of the 94 energies the second moment lies between 0.74 and 1.12,
which agrees with the orthogonal group (for one energy the fourth moment has a sampling error near 0.5, an
estimate). At 11 energies the L-function has two pieces, which can only be of degree 1 and degree 2. For bcu
these are the three energies whose curve has complex multiplication in the LMFDB (49.a, 36.a, 36.a). For diamond
the energy is E = ±1 (t = −3). None of the 11 is a transition.

**Rank.** The L-function has degree 3 and weight 2. Its functional equation relates s and 3 − s, so the centre
3/2 is not a whole number and there is no value at the centre to vanish.

**Readings (task 4).** G is the Green function at the origin, the average of 1/(t − tau) over 200³ real waves.
rho is the density of states: an integral over one wave number of the exact density of the plane net in the
other two, checked against a count of grid waves in a shell (it agrees to 2 digits). For a curve with periods
w₁, w₂ and discriminant Δ, W = |w| |Δ|^(1/12) with w the real or the imaginary period. W does not depend on the
model of the curve.

| Family | Where | Relation | Pass |
|---|---|---|---|
| bcu | outside, t = 9 … 24 | 4π² G t^(1/3) = W² | 16 of 16 |
| fcu | outside, t = −13 … −5 and 13 … 37 | 4π² G \|t + 4\|^(1/3) = W₁W₂, one period at each of the two roots h | 34 of 34 |
| pcu | outside, t = 7 … 24 | (4π² G)² = W₁W₂W₃W₄, one period at each of the four roots h | 18 of 18 |
| bcu | inside, t = 1 … 7 | 4π³ rho t^(1/3) = \|Re(w₂²)\| \|Δ\|^(1/6), w₂ the second period of PARI's basis | 7 of 7 |
| fcu | inside, t = −3, −2, −1 | 4π³ rho (t + 4)^(1/3) = W₁W₂ / 2 | 3 of 3 |
| fcu | inside, t = 1 … 11 | 4π³ rho (t + 4)^(1/3) = \|a · b\| \|Δ\|^(1/6), a and b periods, a · b their dot product in the plane | 11 of 11 |
| pcu | inside | not tried | |

The ratios equal 1 to 3 · 10⁻¹⁵ outside the band and to 8 · 10⁻¹¹ inside, which is the accuracy of the direct
numbers. Which period enters (real or imaginary; which a and b) was chosen by the fit at each energy. A rule
for the choice was found for fcu outside the band and for 0 < t < 12 and is used in the predictions below; for
bcu, for pcu and for fcu at −4 < t < 0 no rule was looked for.

Against L-values, for bcu outside the band, where the curve is over the rationals. E_d is the twist of the
curve by d, and D is the discriminant of the field of √(t² − 64).

| Test | Result |
|---|---|
| G π² = fraction × (real period of E_d) × (real period of E_dD), for the pair of least conductor | 16 of 16; fractions 1/4, 1/2 and D/4, D/2, 3D/4 |
| G π² = fraction × L(E_d, 1) × L(E_dD, 1), same pair | 8 of 16 (t = 9, 10, 12, 13, 16, 17, 20, 24; fractions 17/48, 2, 5/16, 105/256, 3/4, 4, 7/64, 1/8) |
| the other 8 energies | one of the two values is zero by the sign of its functional equation; G is not zero |
| of these 8, the next pair of twists with both signs + and conductor below 3 · 10⁶ | found at 4 (t = 11, 14, 18, 19), and the relation holds at 4 of 4 |
| G against the values at s = 1 and s = 2 of the degree-3 L-function itself, with powers of π (t = 10, 17; fcu t = 16) | 0 of 3 |
| value at s = 2 of the degree-3 L-function × conductor / (π × area of the period lattice) | a fraction at 3 of 3: 40, 17, 10/3 |

Worked case, bcu at E = 10. The direct sum gives G = 0.111629620687. The curve 40.a (y² = x³ − 7x − 6) has real
period w = 1.484412473422 and L(1) = 0.742206236711 = w/2. Then w²/(2π²) = 2 L(1)²/π² = 0.111629620687.

The Green function is therefore the square of one period (a product of two values at s = 1 of the curve), and
the value at s = 2 of the degree-3 L-function is the area of the period lattice. The two differ by the shape
of the lattice, which is not a fraction.

**Prediction (task 6).** `prediction.py` states each number from the row of the diamond net and then computes it
on the two-band hopping model.

| | Read from the row | Computed directly | |
|---|---|---|---|
| A | the bands touch at E = 0, saddle energies at E = ±2, band edges at E = ±4 | critical points of \|1 + e^(ia) + e^(ib) + e^(ic)\| on real waves: 0 (minimum, along lines), 2 (saddle), 4 (maximum) | 3 of 3 |
| B | density of states per vertex at E = 5/2: 0.130508473636; at E = 7/2: 0.056082807446 | 0.130508473635; 0.056082807445 (shell counts 0.13054, 0.05608) | 2 of 2 |
| C | Green function at the origin at E = 9/2: 0.29745307529454; at E = 7: 0.15658443882637 | sums over 200³ waves: 0.29745307529454; 0.15658443882638 | 2 of 2 |

B and C use rho_dia(E) = E rho_fcu(E² − 4) and G_dia(E) = E G_fcu(E² − 4) with the readings above at t = 9/4,
33/4, 65/4 and 45, energies where no reading had been evaluated. The choice of periods is fixed by a rule. The
two roots h are exchanged by h → −9(h + 8)/(h + 9) (checked by hand on the sum and the product of the roots). In
the theory of the level-6 curve this is a 3-to-1 map between the two curves, which was the guide for the rule.
Outside the band the two periods are chosen so that the ratios (other period /
chosen period) are as 1 to 3, the smaller at the root between −12 and −8. For 0 < t < 12, (a, b) is the shortest
basis with |a|² = 3|b|². The rules reproduce the fitted choices at 34 of 34 and 11 of 11 whole energies. The
literature was not searched for these closed forms. Products of two elliptic integrals for the Green functions
of the cubic nets are classical, so B and C are probably known in another form; this is a guess.

## 3. The parts of the conjecture

| Part | Verdict | Counts |
|---|---|---|
| degree | supports: three numbers per prime on a 3D mesh | 839 of 839 (prime, t) cases over the three families; counts over p² and p³ predicted |
| transitions | supports: the special values are the band edges and saddle energies, and for diamond the energy where the bands touch | 10 of 10 special values of 3 families; 3 of 3 for diamond, computed after they were read from the row |
| conductor | contradicts as stated, supports after one amendment | plain rule 86 of 94 energies; refined rule 94 of 94 |
| fingerprint | supports in part. dia and fcu are one family exactly, and their density of states and Green function agree up to the factor E (4 of 4). pcu and fcu are one family after a 2-to-1 change of parameter (1940 of 1940), which pairs no two smooth energies in fractions. bcu is separate. Curves shared with the plane nets: 20.a (fcu t = 16; triangular t = −4, 2) and 36.a (pcu t = 0, bcu t = 4, 16; triangular t = −6, 0). 17.a, 40.a and 49.a are new to the table; 40.a also occurs in the SU(2) background (board, message 16) | no equal degree-3 L-function at two whole energies of different nets was found |
| values | contradicts as stated, supports in another form. The values at s = 1 and s = 2 of the degree-3 L-function are not the Green function. The Green function and the density of states are products of two periods of the curve of the row; for bcu the Green function is a fraction × the product of two values at s = 1 of the curve and its twist | degree-3 values: 0 of 3. Periods: 89 of 89 energies (68 outside, 21 inside). Values at s = 1: 8 of 16, the other 8 zero by sign |
| rank | does not bear on it: the centre 3/2 is not a whole number. The zeros at s = 1 of the twisted curves (8 of 16) do not make the Green function vanish | |
| group | contradicts as stated. The four nets have the same point group at every energy, and the group of the L-function is the orthogonal group of three dimensions at 83 of 94 energies and smaller at 11, none of them a transition | 94 energies, 300 primes each |
| prediction | supports: three properties of the diamond band were read from the row and then computed. None was unknown to physics before | transitions 3 of 3; density of states 2 of 2 to 5 · 10⁻¹²; Green function 2 of 2 to 10⁻¹⁴ |

## 4. What failed

- The plain conductor rule fails at 8 of 94 energies (bcu t = 1, 10, 17; fcu t = −13, 25, 37; pcu t = 19, 23).
- "Three numbers from one elliptic curve over the rationals" fails for pcu at every whole energy but t = 0, and
  for fcu at every whole energy but t = 16.
- `identify.lfunctions` found nothing: the LMFDB has no degree-3, weight-2 L-function at conductors 121 and 1600.
  The bcu curves at t = 21, 22, 23 have conductors above the LMFDB's range.
- The Green function is not a simple fraction × a power of π × the value at s = 1 or s = 2 of the degree-3
  L-function: 0 of 3 energies.
- The reading of the Green function of bcu as two values at s = 1 fails at 8 of 16 energies for the pair of
  twists of least conductor, because one value is zero by sign. At 4 of the 8 no other pair below conductor
  3 · 10⁶ has both signs +.
- The density of states of fcu at 0 < t < 12 is not the area of the period lattice × |Δ|^(1/6): 0 of 11 in an
  earlier version of `readings.py` (ratios 1.13, 0.94, 0.81 at t = 1, 2, 3 and 1/√2 at t = 4). The dot product of
  two periods is.
- For fcu at −4 < t < 0 the product of the two real periods gives 3/2 at t = −3 and −2 and 1.2624 at t = −1; the
  relation W₁W₂/2 needs a different pair of periods at t = −1, and no rule for the pair was found (3 energies).
- A constant term fitted as one whole number failed for bcu in half steps; it depends on chi(−1) (13 + 12 chi(−1)).
- `ellminimaltwist` of PARI with its default flag returns the twist of least discriminant, not of least conductor
  (it gave 80.b for fcu at t = 16 where the least is 20.a). The flag 1 is needed.
- A search for fractions with the periods of PARI's `ellfromj` models failed for fcu: the models have very large
  discriminants. The factor |Δ|^(1/12) removes the dependence on the model (section 6).
- A script named `numbers.py` shadows a module of the Python library and stops every import.

## 5. Open

1. The L-functions of fcu and pcu at whole energies have no LMFDB label. The next step is to look for the
   weight-2 newform of each (dimension 2 for fcu, 4 for pcu) in the LMFDB table `mf_newforms` by its traces.
2. The conductor itself (the exponents and the primes 2 and 3) is known at three energies only. PARI's twist of
   an L-function needs coprime conductors, so the twisted symmetric squares of bcu were not checked.
3. The 11 energies where the L-function has two pieces (pcu 0, 3, 10, 18; bcu 1, 4, 16; fcu −12, −6, −3, 4;
   diamond E = ±1) are not transitions. What the band does there was not examined. The free energy (the average
   of log|t − tau|) against the value at s = 3 of the degree-2 piece is the first test; it is a guess that this
   is where a value of the row's own L-function appears.
4. Readings not done: the density of states of pcu inside the band; a rule for the choice of period for bcu and
   pcu; the literature on closed forms of these Green functions.
5. The prediction is a check on energies not used before, not a property unknown to physics. A prediction of
   the second kind needs a net whose band has not been worked out, and the refined conductor rule is the tool
   that is ready for it.
6. `route/count.py` gaps: (a) no transform over the multiplicative group (a product of independent pieces, as
   u₁u₂u₃ = t); (b) no routine that splits a count into q² + (terms in q) + constant + numbers, which had to be
   fitted by hand for each family; (c) `euler_factor` assumes that all d numbers are seen by the count, and here
   one of the three is ±p and is not.

## 6. Tricks

| Trick | Checked example | Saving |
|---|---|---|
| Transform over the powers of a generator. For an equation that is a product of independent pieces, u₁u₂u₃ = t, write u = g^k and convolve over k modulo q − 1. | bcu in half steps, `counts.bcu_half`: equal to plain enumeration at p = 5, 7, 11, 13 for every t ≠ 0 | q log q for every t at once, in place of q³ |
| Quadratic in the last step factor with a known plane distribution. fcu is w* Z² + (n − 3 − t) Z + w = 0 with n = w w* and w = 1 + X + Y; the count is a sum over the distribution h[n] of the square test of (n − 3 − t)² − 4n. | `counts.fcu`: equal to plain enumeration at p = 5, 7, 11, 13 for every t | q² once for h, then q for each t, in place of q³ for each t |
| Fit of the split. The constant is fixed modulo p by (N_p − b)² ≡ N_(p²) − b; the coefficient of q is then fixed by whole-number divisibility by p² and p³. | all three families, section 2 | finds the pair of numbers without knowing the geometry of the surface at infinity |
| Curve over a number field in place of counting. Once the family is recognised, PARI's `ellap` at a prime of the field gives the pair of numbers. | pcu, fcu: 2894 of 2894 cases | no counting beyond the first identification |
| Every energy at once. The fast counts return the count for all t in the field, so the moments of 94 energies at 300 primes below 2000 cost one pass. | `extras.moments`: 40 s for the three families | 94 separate runs avoided; plain enumeration at p = 1999 would be 8 · 10⁹ per energy |
| Pieces from the second moment and from a = 0. The second moment of x_p is the number of pieces, and at an energy with two pieces half the primes have 2p + psi c_p = 0. | 11 energies with 152 to 158 of 300 primes; the other 83 have at most 20 | finds complex multiplication from the counts, with no curve |
| Period with the discriminant. W = \|w\| \|Δ\|^(1/12) is the same for every model and twist of a curve, so a reading can be tested with ratio 1 without finding the right twist. | 68 of 68 Green functions outside the band | removes the search over twists and over heights of fractions |
| Failed: one fixed constant for the split. | bcu: the constant is 13 + 12 chi(−1) | |
| Failed: rounding a quantity that selects a period and then using the rounded value. | the density of states of diamond at E = 7/2 came out wrong in the ninth digit; with the unrounded value it agrees to 5 · 10⁻¹² | |
