# The centre of the 5D cards

Agent `cga-5d-2`, second round on the 5D mesh of the conformal algebra. Started Fri Dec 18 21:18:34 EST 2026, box
of two hours; closed at 22:16. Every number below is printed by a script in this folder; "a of b" means a cases pass of b tried.

The main results, in one table.

| Result | Measured |
|---|---|
| Whole L-function of the free 5D field | found at 29 masses M (26 whole, 3 fractions; 14 odd, 12 even); 5 more tried and not determined |
| Mirror symmetry | Λ(s) = +Λ(5 − s): sign + at 29 of 29, and at the 3 massless points |
| Centre s = 5/2 | no zero at 32 of 32; L(5/2) > 0 at 32 of 32 |
| Factor at the real place | Γ_R(s − 2) when (M² − 4)(M² − 36)(M² − 100) > 0, Γ_R(s − 1) when it is < 0: 29 of 29. Each massless point flips it. |
| Even-power rule (open end 5) | confirmed: 26 cases in 19 masses, at p = 3, 5, 7. The other sign of the number given back fails at 26 of 26, and the plain rule at 13 of 13 masses tested. |
| Massless points M = 6, 2, 10 | four numbers, conductors 96, 192, 120; Γ_C(s) Γ_C(s − 1) |
| Values | L(2) = k W₂₄/π² at 7 of 7 masses from 6 to 10, with W₂₄ a cross-product of two periods of the mesh and k = 10, 1280/9, 120, 20, 80, 80, 20 (33 digits; 15 at M = 19/3). At the band edge also L(2) = 4π² (G G₂′ − G′ G₂), G the Green function. |
| Label under the symmetry group | the five-number piece changes sign under every mirror and every swap of two directions (72 of 72) |

## 1. The model

**System.** The free field on the 5D mesh: a multivector on all 32 kinds of cell (one for each basis k-vector of
e1 .. e5) with ∇²ψ = m²ψ. With u = X + 1/X for each step factor X, the equation is

    u1 + u2 + u3 + u4 + u5 = M,        M = 2 (number of + directions − number of − directions) + m².

Source, sign and limit are those of `mining/cga-5d/FINDINGS.md`, section 1: ∇² = Σ sig_i (u_i − 2) on every cell;
the uniform wave X_i = 1 solves it at m = 0; the sign of a direction is removed by X → −X, so the count depends on
M alone. M = 6 + m² in the conformal signature (4,1), and M = 10, 6, 2, −2, −6, −10 are the massless points of the
six signatures. No new equation is introduced in this folder.

**Symmetry group.** The equation is unchanged by the 120 permutations of the five directions and by the five
mirrors X_i → 1/X_i: the 3840 symmetries of the 5D cube. X → −X on all five directions sends M to −M.

**Attachment.** By equation. The numbers at p come from counts over fields of p^k elements; the piece new in 5D
has five numbers of size p² (`cga-5d`, 918 of 918). This folder adds the factors at 2, 3, 5 and at the bad primes,
and tests the whole product against its mirror symmetry in s with PARI.

**Checks before use.**

| Check | Result |
|---|---|
| Fast count over p elements (`lib5.B_prime`, one transform) against the cache of `cga-5d` | 10 of 10 |
| Count over 4 and 8 elements (Walsh transform) against plain enumeration, M even and odd | 4 of 4 |
| By hand, field of 2 elements, M odd: the only step factor is 1, so u = 0 and no wave exists. The formula N = ((q−1)⁵+1)/q + 5q + 4 + B5 + 4q·B3 + 5q²·B1 gives 15 − 3 + 8 − 20 = 0 with B5 = −3, B3 = 1, B1 = −1. | agrees |

## 2. The row

### The factors

| Prime | Factor (the numbers at p are the roots of the reversed polynomial) | Source |
|---|---|---|
| good p ≥ 7 | 1 − e1 T + e2 T² − s p² e2 T³ + s p⁶ e1 T⁴ − s p¹⁰ T⁵, s = ((M²−4)(M²−36)(M²−100)/p) | counts over p and p² (`cga-5d`: third count agrees at 918 of 918) |
| 2, M odd | 1 + 3T + 2T² + 8T³ + 192T⁴ + 1024T⁵: 2 is a good prime | counts over 2^k, k = 1..12: two fix it, ten further counts agree (`two.py`) |
| 2, M even | the count gives 1 − 2T + 16T² for every even M, so the factor is found from the mirror symmetry (`even.py`) | section 6, trick 1 |
| p meets one special value to an odd power | the four numbers at that special value modulo p; p enters the conductor once | counts |
| p meets a special value to an even power | the four numbers and one more, (c ε / p) p²; p does not enter the conductor | rule of `cga-5d`, tested below |
| 3 | meets two special values for every M: three numbers, 3² in the conductor; 3¹ and four numbers when one is met to an even power | counts over 3^k, k ≤ 8 |
| p in the denominator of M | one number, +1; p⁴ in the conductor (3 at M = 19/3; 2 at M = 5/2, 13/2) | from the mirror symmetry |

Here c is the part of M − v prime to p and ε is the product of the five step factors at the double point of the
special value v (ε = +1 at v = 10, 2, −6 and −1 at v = 6, −2, −10).

Worked case, M = 1. The distances to the special values 10, 6, 2, −2, −6, −10 are −9, −5, −1, 3, 7, 11. The primes
5, 7, 11 each meet one value once. The prime 3 meets −2 once and 10 twice (−9 = −3²), so it enters once, and the
number given back is (−1 · (+1) / 3) · 9 = −9. The conductor predicted is 3 · 5 · 7 · 11 = 1155. With that
conductor the mirror symmetry holds to 45 bits (101 bits at 38 digits). With 3² in place of 3 it holds to 6 bits,
and with +9 in place of −9 to 4 bits.

### The strip along M (`centre.py`, `even.py`, `table.py`; all 29 in `centre.json`)

The mirror symmetry is Λ(s) = N^(s/2) Γ_C(s) Γ_C(s−1) Γ_R(s − 2 or s − 1) L(s) = +Λ(5 − s), tested at 19 digits (45 to
48 bits at most) and at 38 digits where the first test gave under 40 bits.

| M | conductor | at 2 or at the open prime | Γ_R | sign | bits | L(5/2) | L(3) | even-power primes (number given back) |
|---|---|---|---|---|---|---|---|---|
| 0 | 14400 = 2^6 · 3^2 · 5^2 | 2^6, 2 numbers | s−1 | + | 43 | 0.888183 | 0.775521 | none |
| 1 | 1155 = 3 · 5 · 7 · 11 | good | s−1 | + | 45 | 0.573633 | 0.690875 | 3 (−9) |
| 5/2 | 28560 = 2^4 · 3 · 5 · 7 · 17 | 2^4, 1 number | s−2 | + | 42 | 1.554314 | 1.558692 | 3 (+9), 5 (−25) |
| 3 | 1365 = 3 · 5 · 7 · 13 | good | s−2 | + | 43 | 0.269809 | 0.510244 | 3 (+9) |
| 4 | 20160 = 2^6 · 3^2 · 5 · 7 | 2^6, 2 numbers | s−2 | + | 43 | 1.224897 | 1.331239 | none |
| 5 | 17325 = 3^2 · 5^2 · 7 · 11 | good | s−2 | + | 42 | 0.728019 | 0.842930 | none |
| 19/3 | 428571 = 3^4 · 11 · 13 · 37 | 3^4, 1 number | s−1 | + | 44 | 0.437561 | 0.498739 | 5 (−25), 7 (+49) |
| 13/2 | 62832 = 2^4 · 3 · 7 · 11 · 17 | 2^4, 1 number | s−1 | + | 48 | 1.613651 | 1.066491 | 3 (−9), 5 (−25) |
| 7 | 3315 = 3 · 5 · 13 · 17 | good | s−1 | + | 45 | 0.702810 | 0.709499 | 3 (−9) |
| 8 | 6720 = 2^6 · 3 · 5 · 7 | 2^6, 2 numbers | s−1 | + | 48 | 2.062963 | 1.697497 | 3 (+9) |
| 9 | 65835 = 3^2 · 5 · 7 · 11 · 19 | good | s−1 | + | 44 | 0.503188 | 0.468492 | none |
| 11 | 23205 = 3 · 5 · 7 · 13 · 17 | good | s−2 | + | 43 | 1.106219 | 1.166954 | 3 (+9) |
| 12 | 73920 = 2^6 · 3 · 5 · 7 · 11 | 2^6, 2 numbers | s−2 | + | 42 | 0.118339 | 0.304090 | 3 (−9) |
| 13 | 1514205 = 3^2 · 5 · 7 · 11 · 19 · 23 | good | s−2 | + | 42 | 1.465541 | 0.937871 | none |
| 14 | 11520 = 2^8 · 3^2 · 5 | 2^8, 2 numbers | s−2 | + | 43 | 1.042962 | 1.255187 | none |
| 15 | 23205 = 3 · 5 · 7 · 13 · 17 | good | s−2 | + | 115 | 0.391138 | 0.476999 | 3 (−9), 5 (+25) |
| 16 | 960960 = 2^6 · 3 · 5 · 7 · 11 · 13 | 2^6, 2 numbers | s−2 | + | 43 | 3.820624 | 2.148790 | 3 (+9) |
| 17 | 1514205 = 3^2 · 5 · 7 · 11 · 19 · 23 | good | s−2 | + | 41 | 1.073945 | 0.788884 | none |
| 18 | 20160 = 2^6 · 3^2 · 5 · 7 | 2^6, 3 numbers | s−2 | + | 113 | 0.338315 | 0.450725 | none |
| 19 | 134589 = 3 · 7 · 13 · 17 · 29 | good | s−2 | + | 43 | 2.023951 | 1.533529 | 3 (+9), 5 (+25) |
| 20 | 4804800 = 2^6 · 3 · 5^2 · 7 · 11 · 13 | 2^6, 2 numbers | s−2 | + | 42 | 1.544170 | 1.013661 | 3 (−9) |
| 21 | 6705765 = 3^2 · 5 · 11 · 19 · 23 · 31 | good | s−2 | + | 40 | 0.746945 | 0.550995 | none |
| 22 | 80640 = 2^8 · 3^2 · 5 · 7 | 2^8, 2 numbers | s−2 | + | 43 | 1.461288 | 1.298822 | none |
| 23 | 4441437 = 3^2 · 7 · 11 · 13 · 17 · 29 | good | s−2 | + | 41 | 1.306415 | 0.864782 | 5 (+25) |
| 26 | 6720 = 2^6 · 3 · 5 · 7 | 2^6, 3 numbers | s−2 | + | 44 | 0.493815 | 0.687418 | 3 (−9) |
| 30 | 268800 = 2^9 · 3 · 5^2 · 7 | 2^9, 2 numbers | s−2 | + | 40 | 0.918975 | 0.856311 | 3 (+9) |
| 34 | 591360 = 2^9 · 3 · 5 · 7 · 11 | 2^9, 2 numbers | s−2 | + | 42 | 2.025132 | 1.328474 | 3 (−9) |
| 35 | 7258845 = 3 · 5 · 11 · 29 · 37 · 41 | good | s−2 | + | 46 | 3.800459 | 1.650320 | 3 (+9), 5 (+25) |
| 39 | 7258845 = 3 · 5 · 11 · 29 · 37 · 41 | good | s−2 | + | 42 | 0.335301 | 0.320519 | 3 (−9), 7 (−49) |

Controls. One prime of the conductor removed, one good prime added, the other Γ_R, the plain rule in place of the
even-power rule, and the other sign of the number given back: 157 of 157 fail, the largest at 10 bits (6 further
plain-rule controls needed more coefficients than the table holds). The other
Γ_R was tested at 19 masses and fails at 19. For conductors above 4 × 10⁵ only the Γ_R of the rule was tried.
Not determined: M = 3/2, 24, 28, 32, 36. The factor at 2 needs more coefficients than the table holds (primes
below 200000); nothing contradicts the rule there.

**Patterns in s along the rung.**

| Pattern | Measured |
|---|---|
| Sign of the mirror symmetry | + at 29 of 29. On the 4D rung `electroweak-vacuum` has − at 20 of 49 masses. |
| Zero at the centre s = 5/2 | none at 29 of 29; L(5/2) > 0, from 0.118 (M = 12) to 3.82 (M = 16) |
| The whole number s = 2 | L(2) = 0 at 22 of 22 masses with Γ_R(s − 2), and L(2) > 0 at 7 of 7 with Γ_R(s − 1). L(2) vanishes exactly when an even number of the massless points 2, 6, 10 lie above \|M\|. |
| The real place | the sign of (M²−4)(M²−36)(M²−100) is the same character s that gives the product of the five numbers, read at the real place. A transition of the row is visible in the Γ factor. |
| Conductor | product of the bad primes, each once for each special value met to an odd power; p⁴ for a prime p of the denominator (3 of 3); 2 by the table below |

Two masses can share a conductor: 23205 at M = 11 and 15, 1514205 at M = 13 and 17, 7258845 at M = 35 and 39,
20160 at M = 4 and 18, 6720 at M = 8 and 26. The L-functions differ.

**The prime 2 for even M** (12 masses). The powers of 2 in the distances M − v, for
v = 10, 6, 2, −2, −6, −10, decide it.

| M | powers of 2 in M − v | conductor at 2 | numbers at 2 |
|---|---|---|---|
| 0, 4, 8, 12, 16, 20 | 1, 1, 1, 1, 1, 1 | 2⁶ | 2: 1 − 2T + 16T² |
| 14 | 2, 3, 2, 4, 2, 3 | 2⁸ | 2 |
| 22 | 2, 4, 2, 3, 2, 5 | 2⁸ | 2 |
| 18 | 3, 2, 4, 2, 3, 2 | 2⁶ | 3: (1 + 4T)(1 − 2T + 16T²) |
| 26 | 4, 2, 3, 2, 5, 2 | 2⁶ | 3 |
| 30 | 2, 3, 2, 5, 2, 3 | 2⁹ | 2 |
| 34 | 3, 2, 5, 2, 3, 2 | 2⁹ | 2 |

Four masses have a fourth power of 2 in one distance. At a value with ε = +1 (v = 2 at M = 18, v = 10 at M = 26)
the conductor is lower by 2² and the number −4 is given back. At a value with ε = −1 (M = 14, 22) neither
happens. The rule at 2 is open. The two numbers 1 − 2T + 16T² are the numbers at 2 of p × 15.3.d.b, the
piece of M = 0.

### The massless points (`special.py`, `special.json`)

At M = 6, 2, 10 the five numbers become four (`cga-5d`). The Γ factor measured is Γ_C(s) Γ_C(s − 1), with no Γ_R:
the number that is lost is the one of the middle type. The prime 2 is found from the mirror symmetry.

| M | massless in | conductor | at 2 | at 3 | at 5 | sign | bits | L(5/2) | L(3) | L(2) |
|---|---|---|---|---|---|---|---|---|---|---|
| 6 | (4,1), the conformal signature | 96 = 2⁵ · 3 | 2 numbers | 3 numbers | good | + | 63 | 0.622273 | 0.793472 | 0.393856 |
| 2 | (3,2) | 192 = 2⁶ · 3 | 2 numbers | 3 numbers | good | + | 59 | 1.013850 | 1.109902 | 0.779122 |
| 10 | (5,0) | 120 = 2³ · 3 · 5 | 3 numbers | 3 numbers | 3 numbers | + | 62 (132 at 38 digits) | 0.625811 | 0.763143 | 0.423513 |

Controls: three other Γ factors, a prime removed, a prime added, the other sign: 21 of 21 fail (4 bits at most).

### Values from 6 to 10 (`values.py`, `values_predict.py`, `values.json`)

Periods of the mesh at mass M, with j of the five directions evanescent:

    P_j(M) = ∫₀^∞ e^(−Mt) I₀(2t)^(5−j) K₀(2t)^j dt,        W_jk = P_j P_k′ − P_j′ P_k   (′ = d/dM).

Source: 1/(M − u1 − .. − u5) = ∫ e^(−t(M − Σu)) dt, and the mean of e^(tu) over a propagating direction (step
factor a phase, u = 2 cos k) is I₀(2t), while its integral over an evanescent direction (step factor real and
negative, u = −2 cosh x) is K₀(2t). Sign and limit: P₀ = G is the Green function of the mesh at the origin, positive
for M ≥ 10 with M·G(M) → 1; G(10) = 0.115630812484023117870713512194 is the known Watson integral of the 5D
mesh. P_j converges for M > 10 − 4j, so P₂ and P₄ exist for M > 2.

The value L(2) is a critical value for the massless points and for the masses whose Γ factor has Γ_R(s − 1).

| M | piece | conductor | π² L(2) / W₂₄ = k | Digits |
|---|---|---|---|---|
| 6 | four numbers (massless) | 96 | 10 | 33 |
| 19/3 | five numbers | 428571 | 1280/9 | 15 |
| 13/2 | five numbers | 62832 | 120 | 33 |
| 7 | five numbers | 3315 | 20 | 33 |
| 8 | five numbers | 6720 | 80 | 33 |
| 9 | five numbers | 65835 | 80 | 33 |
| 10 | four numbers (massless, band edge) | 120 | 20 | 33 |

At the band edge all five periods converge and more relations hold, each to 33 or 34 digits:

    L(2) = 4π² W₀₂ = 2 W₀₄ = 20 W₂₄/π²,        L(3) = (8/3) π² W₁₃.

The two critical values are tied by the mirror symmetry: L(2) = (√N / 2π²) L(3) for the four-number pieces and
L(2) = (√N / 2π³) L(3) for the five-number pieces.
At M = 10 the four pairs with j and k of equal parity give a relation and the six mixed pairs give none. One
period alone gives nothing (0 of 390, `value10.py`). At M = 2, 1 and 0 only the mixed pair W₃₄ converges, and no
relation was found (0 of 1530, `values_low.py`). By hand at M = 10: P₀ = 0.1156308125, P₀′ = −0.0193494144, P₂ = 0.7101272309, P₂′ = −0.0260555839, so
W₀₂ = 0.0107277, and 4π² × 0.0107277 = 0.42351 = L(2).

The L-function comes from counts modulo primes and the periods from integrals over waves; they meet to 33
digits. This is the 5D form of the relation of `nuclear` on the 4D mesh (board 32), in the cross-product form
that `nuclear` proposed (board 36), and of the 4D relation L(2) = −k π² W02 / M³ of `electroweak-vacuum`.

A prediction that failed. The rule "k is a whole number" was read from the six masses 6, 13/2, 7, 8, 9, 10 and
written down before M = 19/3 was computed. There k = 142.2222222222222 = 1280/9. The relation holds with a
fraction. Its denominator 9 is the square of the denominator of M; at M = 13/2 k is whole.

### The massless points across the odd meshes (`ladder.py`)

| Mesh | M | numbers | piece | conductor | field of the class | its discriminant |
|---|---|---|---|---|---|---|
| 3D | 6 (band edge) | 2 of size p | 24.3.h.a (`cga-5d`; 23 of 23 here) | 24 | Q(√−6) | 24 |
| 3D | 2 | 2 of size p | 8.3.d.a, not on the deck: 23 of 23 primes (also found by `nuclear`, board 36) | 8 | Q(√−2) | 8 |
| 5D | 10 (band edge) | 4 of size p² | not in the LMFDB | 120 | Q(√30) | 120 |
| 5D | 6 | 4 of size p² | not in the LMFDB | 96 | Q(√6) | 24 |
| 5D | 2 | 4 of size p² | not in the LMFDB | 192 | Q(√3) | 12 |

The odd part of the conductor equals the odd part of the discriminant at 5 of 5. The conductor equals the
discriminant at 3 of 5, the two band edges among them. In 3D the two forms have complex multiplication by the
field: they are built from a character of Q(√−6) or Q(√−2).

### Pieces, labels and counterparts

**Label under the symmetry group (`sym.py`).** A count twisted by a symmetry gives the trace of that symmetry on
each piece (the rule of `su2-background`). Measured for every M modulo p, p = 5, 7, 11, 13:

| Symmetry | Trace on the five numbers | on the 3D numbers × p (4 copies) | on the character × p² (5 copies) | Cases |
|---|---|---|---|---|
| none | 1 | 4 | 5 | (`cga-5d`) |
| swap of two directions | −1 | −2 | −1 | 36 of 36 |
| mirror X1 → 1/X1 | −1 | −4 | −5 | 36 of 36 |

The five-number piece changes sign under every mirror and every swap. That is how the pseudoscalar e1e2e3e4e5
behaves under reflections of the five directions, so the label is "pseudoscalar". The copies 1, 4, 5 with traces
−1, −2, −1 at a swap are the representations of the permutation group with diagrams [1⁵], [2,1³], [2²,1]. By
hand at p = 5, M = 0: B5 = −5, B3 = −5, B1 = 1; the swap count is 330 and the mirror count is 258.

**Counterparts among the cards.**

| Piece | Count, size | Counterpart on the deck |
|---|---|---|
| free 5D field at M, 29 masses | 5, p² | the same 13 cards of `cga-5d` (M = 1 .. 16), now with conductor, sign and centre; 16 further masses. None on another rung. The LMFDB holds no L-function of degree 5 and weight 4 (one count query). |
| massless points M = 6, 2, 10 | 4, p² | the 3 cards of `cga-5d`, now with conductors 96, 192, 120. None on another rung. |
| 8.3.d.a at the 3D mesh, M = 2 | 2, p | not on the deck (the deck has 15.3.d.b, 24.3.h.a, 60.3.b.a, 16.3.c.a at this size) |
| numbers at 2 of every even M | 2 | the numbers at 2 of 15.3.d.b × p: a shared factor at one prime, not a shared piece |
| theory C, branch (ii), M = 6 (`cga-5d`) against the 51 four-number cards of the 4D field (`shared.py`) | 4, p^(3/2) | no. At 10 of 12 primes no mass of the 4D field modulo p has the same four numbers, with either sign. At p = 17 (masses ±3) and p = 19 (masses ±2) they agree; this is not explained. |

Every piece in this folder without a counterpart on another rung is a candidate new element: 29 + 3.

## 3. The parts of the conjecture

| Part | Verdict | Counts |
|---|---|---|
| degree | Supports: five numbers at every good prime, 2 included for odd M. | 29 whole L-functions |
| transitions | Supports, with a new sign of it: each massless point flips the Γ factor and the vanishing of L(2). | 29 of 29 |
| conductor | Supports in the changed form of `crystals-3d` and `cga-5d`: a value met to an even power drops out. The plain form (every meeting prime) fails. | 26 of 26 even-power cases; the plain rule fails at 13 of 13 masses tested |
| fingerprint | Does not bear on it: no piece is shared with another rung. The odd part of the conductor of a massless point is the odd part of a field discriminant on the 3D and 5D rungs. | 5 of 5 |
| values | Supports in the form of a cross-product of two periods: L(2) = k W₂₄/π² with k a fraction, a whole number at 6 of 7. The single-period form of the 4D band edge fails. | 7 of 7 masses from 6 to 10; single period 0 of 390; M ≤ 2 not testable (W₃₄ alone: 0 of 3 masses) |
| rank | Does not bear on it in the 4D form. The sign is + and the centre is not a whole number, so no zero is forced. | 32 of 32 without a zero |
| group | Supports the parity rule of `cga-5d`: orthogonal on odd meshes. The sign + is what an orthogonal piece of even weight must have (literature, last section). | 32 of 32 |
| prediction | Supports: the even-power primes of `cga-5d` (5 at M = 19, 23; 7 at M = 39) were written before the test, with the sign of the number given back. Contradicts in one case: k whole at M = 19/3 was predicted and k = 1280/9 was found. | 3 of 3 tested of the 6 named; 26 of 26 in all; 0 of 1 for k whole |

## 4. What failed

- cypari starts at 15 digits. `lfuncheckfeq` then stops near 31 bits for a correct L-function and looks like a
  near miss. Every test here sets 19 or 38 digits.
- Least squares for the coefficients at the open prime (10 unknowns, 20 values of t) fits every conductor to 10⁻¹³
  and decides nothing. Trial over whole-number factors replaced it.
- Cutting the powers of the open prime at 2¹⁰ gave no clear factor for conductors near 10⁶ (M = 16, 20). All powers
  below the bound of the table are needed.
- The table of primes below 200000 took 12 minutes on 4 processes, over the ten-minute guide.
- M = 3/2, 24, 28, 32, 36: the factor at 2 was not determined with the coefficients at hand.
- Open end 6 as stated: no fractional M gives a card good at 3. A whole M meets two special values at 3, and they
  differ by 12, so at most one is met to an even power; a denominator divisible by 3 gives 3⁴. A card good at 5
  needs a value met to an even power at 5 (M = 19, 23, 13/2, 19/3 here). A denominator makes its primes bad.
- The Green function at the band edge, G(10) = 0.115630812484023117870713512194, against L(2), L(5/2), L(3) of the
  M = 10 piece, with G, G′, G², GG′, G′² and powers of π from −6 to 6, plain and squared: 0 of 390 simple
  fractions (`value10.py`). The relation of `nuclear` (board 32) holds only as a cross-product (section 2).
- M = 2, 1, 0: the periods P₀, P₁, P₂ do not converge there, and W₃₄ alone gives no relation (0 of 1530).
- The prediction that k in L(2) = k W₂₄/π² is a whole number fails at M = 19/3 (k = 1280/9).
- Theory C, branch (ii), is not a 4D card: 10 of 12 primes have no matching mass.
- LMFDB: no L-function of degree 5 and weight 4 exists there, so a search by factors is void.
- Not started: theory B (translation rotors), theory A (pseudoscalar mass).

## 5. Open

1. A table of Hilbert modular forms of weight (4,2) over Q(√30) at level one, and over Q(√6), Q(√3) with level at
   2. The products a(𝔭) a(𝔭′)/p at split primes are to be compared with the sums in `special.json` (`euler`).
2. The rule at 2 for even M, and the five masses not determined: a table of primes below 10⁶ and the period-series
   method of `kb/COUNTING.md` would do it.
3. The value side. The rule for k (10, 1280/9, 120, 20, 80, 80, 20). The masses below 2, where the Γ factor also
   has Γ_R(s − 1) and P₂ must be continued inside the band (real part and density of states). M = 2.
4. The 7D band edge: conductor with odd part 35.
5. The agreement of theory C, branch (ii), with the 4D field at p = 17 and 19 only.
6. `route/count.py`: a count for p = 2; a factor from power sums without the mirror assumption; the wrapper from
   factors to coefficients to the functional equation (`lib5.coefficients`, `lfun5.check`); the open-prime trial.

## 6. Tricks

| Technique | Checked example | Saving |
|---|---|---|
| The factor at an open prime q from the mirror symmetry by trial. Θ(t) = Σ_k b_k F(q^k t / q^(e/2)) with F the theta sum over n prime to q; F is computed once per M and then every factor, power e and sign is a matrix product (`even.py`). | M = 14: residual 4 × 10⁻¹³ for 1 − 2T + 16T² at 2⁸, next best 2 × 10⁻⁵; then 43 bits with `lfuncheckfeq`. 18 of 18 clear cases pass. | 34000 factors × 17 powers × 2 signs in 30 s, in place of one `lfuncheckfeq` each |
| Counts over 2^k for every M by the Walsh transform of c (`lib5.B_two`, built on `ewcount.field2`). | fields of 4 and 8 elements against enumeration, 4 of 4; the five numbers at 2 with ten further counts | k = 12 in 20 s |
| B5(M) over p elements for every M by one transform of length p in extended precision (`lib5.B_prime`). | equal to the cache of `cga-5d` at 10 of 10 | p = 100003 in 0.1 s; all primes below 60000 in 1 minute |
| The Γ factor before any test: Γ_R(s − 2) or Γ_R(s − 1) by the sign of the discriminant character at the real place. | 29 of 29 | halves the tests |
| Twisted counts for a swap (X2 = X1^p over p² elements) and a mirror (X1 on the circle of p + 1 elements) by one transform each (`sym.py`). | 72 of 72 | p² in place of p⁵ |

Warnings: `lfuncheckfeq` at the default precision of cypari (first line of section 4). A script named `values.py`
exists in `mining/electroweak-vacuum`; a folder placed first on the import path hides the local one.

## Ideas outside the route

**The massless-point pieces as lifts from a quadratic field (guess).** The four numbers at M = 10, 6, 2 look like
the Asai lift of a Hilbert modular form of weight (4,2) over Q(√D), D = 30, 6, 3. Measured facts that fit:
at primes inert in the field the numbers are p², −p² and a pair, and at split primes two pairs whose sums have
squares conjugate in the field (`cga-5d`); the Γ factor is Γ_C(s) Γ_C(s−1); a ramified odd prime enters the conductor once
and keeps three numbers (3 of 3 masses at 3, and 5 at M = 10); the conductor at M = 10 is the discriminant 120,
which is the level-one case. Not tested: no table of such forms was at hand. The 3D counterpart is measured: the
two-number pieces are forms with complex multiplication by Q(√−6) and Q(√−2).

**Parity of the mesh and the centre.** On even meshes (2D, 4D) the numbers have odd weight, the sign can be −, and
a zero at the centre occurs (4D: 20 of 49). On odd meshes (3D, 5D) the weight is even, the centre is a half-whole
number and the sign is +. The search for forced zeros belongs to the even meshes.

**Prediction, not checked.** The band-edge piece of the 7D mesh (M = 14, six numbers of size p³, class 35) has a
conductor whose odd part is 35.

**Literature, one line each.**

| Topic | Verdict |
|---|---|
| Sign + for an orthogonal piece of even weight | known as a theorem of T. Saito (1995), cited from memory; a search returned only Gross's note on signs |
| M = 0 as moments of Kloosterman sums | known: the count is a transform of g(b) = −Kl(b²), and M = 0 gives the fifth moment and its twist. Functional equations: Fresán, Sabbah, Yu. The symmetric square of a weight-3 form in the twisted fifth moment: Lim, Tu, Yu (2026). |
| Asai lifts of Hilbert forms of weight (2,4) as four-number pieces of weight 4 | known kind: Dembélé, Panchishkin, Voight, Zudilin recognise them in hypergeometric motives. These three pieces were not found there. |
| A modular piece inside a one-parameter fourfold | Jockers, Kotlewski, Kuusela (2024) find a weight-3 form in a Hulek–Verrill fourfold; a different family |
| Critical values as determinants of Bessel integrals | known at M = 0: Broadhurst and Roberts for the moments of Kloosterman sums; Fresán, Sabbah, Yu (2023) and Zhou. With the factor e^(−Mt) at a massless point: not found. |
| The family in M of the 5D mesh with its conductors | not found |

Sources: https://arxiv.org/pdf/1810.06454 , https://arxiv.org/pdf/2609.13576 , https://arxiv.org/pdf/1906.07384 ,
https://arxiv.org/pdf/2312.07611 , https://abel.math.harvard.edu/%7Egross/preprints/signs.pdf ,
https://arxiv.org/abs/2006.02702 , https://www.arxiv.org/pdf/2012.03523

## Scripts

| Script | Contents | Run time |
|---|---|---|
| `lib5.py` | counts over p, p^k and 2^k elements; factors; coefficients | — |
| `build_tables.py` | tables of B5(M mod p), whole M and fractions, and the counts over p² | 1 minute (P = 60000), 12 minutes (P = 200000) |
| `two.py` | the prime 2; writes `two.json` | 20 s |
| `lfun5.py` | factors of the whole L-function, the massless points, the test of the mirror symmetry | — |
| `centre.py` | conductor, sign, controls and centre for one M; writes `centre/M.json` | 2 to 120 s per M |
| `even.py` | the open prime (2 for even M, a prime of the denominator) | 30 to 200 s per M |
| `special.py` | the massless points; writes `special.json` | 45 s |
| `table.py` | the table and tallies; writes `centre.json` | 1 s |
| `sym.py` | the label under the symmetry group | 2 s |
| `shared.py` | theory C against the 4D field; writes `shared.json` | 5 s |
| `ladder.py` | the 3D massless points; writes `ladder.json` | 10 s |
| `value10.py` | the Green function at the band edge against L-values, one period alone; writes `value10.json` | 3 s |
| `values.py` | the critical values against cross-products of periods; writes `values.json` | 5 minutes |
| `values_predict.py` | the prediction at M = 19/3; writes `values_predict.json` | 20 s |
| `values_low.py` | the same test at M = 1 and 0; writes `values_low.json` | 2 minutes |
| `make_row.py` | writes `row.json` | 1 s |
| `lmfdb_check.py` | LMFDB queries; writes `lmfdb.json` | 1 minute |

Order to reproduce: `two.py`; `build_tables.py 60000 250`; `build_tables.py 200000 450`; `build_tables.py 60000 250 frac`;
`centre.py 60000 1 3 5 7 9 11 15 19`; `centre.py 200000 13 17 21 23 35 39`; `even.py 60000 0 4 8 12 14 18 22`;
`even.py 200000 16 20 24 26 28 30 32 34 36`; `even.py 60000 frac 5/2 13/2 3/2`; `even.py 60000 frac q=3 19/3`;
`special.py 60000`; `table.py --md`; `sym.py`; `shared.py`; `ladder.py`; `value10.py`; `values.py`; `values_predict.py`;
`values_low.py`; `lmfdb_check.py`; `make_row.py`.
