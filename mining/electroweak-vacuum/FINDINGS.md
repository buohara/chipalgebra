# Electroweak theory on the 4D mesh, free sector about the Higgs vacuum

Mined on 18 December 2026. Every number below is printed by a script of this folder; the table at the end lists
the scripts.

## 1. The model

**Cells** (from `experiments/mesh_lfunction/electroweak.py`, rerun here, 0.5 s).

| Cell | What sits on it |
|---|---|
| vertex | the Higgs field φ, an even multivector (1, e2e3, e3e1, e1e2) of an internal 3D algebra |
| edge | the potentials: W, a bivector that turns φ from the left (strength g), and B, one number that turns φ from the right in the e1e2 plane (strength g′) |
| face | the field strengths dW and dB |
| volume | the primal constraint dF = 0; the dual constraint δF = J sits on the dual edges, J the Higgs current |

**Equation.** The action is expanded to second order about φ = v and put on a wave with step factors X1..X4 (20
parts per site). Its eigenvalues are 0 (×4, the choice of gauge), k² (×3), k² + 10 (×8), k² + 13 (×4) and k² + 24
(×1), with k² = 8 − u1 − u2 − u3 − u4 and u_i = X_i + 1/X_i. The masses are whole numbers for g² : g′² = 10 : 3.
Each sector therefore has the equation

    u1 + u2 + u3 + u4 = M,      M = 8 + m²:   photon 8,  W 18,  Z 21,  Higgs 32.

All four directions enter alike. The four sectors are four points of one family with the parameter M, and the
gauge structure enters this sector only through the values of M and the multiplicities.

**Sign and limit.** For X_i = exp(i k_i) the left side is 8 − k² + ..., so the equation reads k² + m² = 0. At
m² = 0 the uniform wave X_i = 1 solves it (8 = 8). Real waves have |u1 + u2 + u3 + u4| ≤ 8, so for M > 8 no real
wave solves it and the solutions decay: along one axis X + 1/X = M − 6, which is X = 13 + 2√42 = 25.96 per step for
the Higgs. With the opposite sign of m² the W and Z would sit at M = −2 and −5, inside the band.

**Check of the count.** The fast count (one transform and one dot product) equals plain enumeration at 23 of 23
pairs (p = 5, 7, 11; every M modulo p). Hand case: over the field of 2 elements the only step factor is 1, so
every u_i = 1 + 1 = 0 and the Z equation 0 = 1 has no solution. The plane curve has no solution either, so its
a_2 = 2 − 3 − 0 = −1, and the split of section 2 reads 0 = 8 − 16 + 8 − 7 − t_2 + 6. This gives t_2 = −1, the first
coefficient of the factor at 2, 1 + T − 2T² + 8T³ + 64T⁴.

## 2. The row

**The split of the count** over a field of q elements (from `wzh_lfunction.py`):
N_q = q³ − 4q² + 4q − 7 − t_q − 3q·a_q(E_M). E_M is the plane curve u + v = M (photon 24.a, W 1848.g, Z 1785.e,
Higgs 42.a). t_q is the sum of the k-th powers of the numbers of the new piece at q = p^k.

| Entry | Value | Cases |
|---|---|---|
| degree | 4 numbers per prime, each of size p^(3/2) | 2146 of 2146 pairs (38 M, good primes below 300); the count over p³ elements is predicted at 323 of 323 |
| functional equation | s ↔ 4 − s with Γ_R(s−1)Γ_R(s)²Γ_R(s+1); the centre is s = 2; L(1) = 0 (12 of 12 checked, the M of `predict.py`) | 38 of 38 M to 51 bits or more (64 possible) |
| bad primes | exactly the primes dividing M(M² − 16)(M² − 64) | 38 of 38, and 11 of 11 predicted |
| group | USp(4), the largest group that four numbers in mirrored pairs x, p³/x can have | 38 of 38 M |
| zero at the centre | none at 21 M, simple at 16 M (W and Z among them), double at M = 39 | 38 M |
| in the LMFDB | none (the LMFDB holds 3451 L-functions of degree 4 and weight 3) | 0 of 38 |
| splits into two pairs | no whole M from 1 to 40; no fraction a/b with b ≤ 60 and a/b ≤ 40 | 0 of 38; 0 of 44078 |

**The transitions** are M = 0, ±4, ±8 (M and −M have equal counts, by X → −X; 23 of 23 in `ewcount.py`). They are the five critical energies of
the band u1 + u2 + u3 + u4 on real waves: the edges ±8 and the saddles ±4 and 0. At each one the four numbers drop
to a pair, which belongs to a modular form of weight 4, and one number of size p.

```
M:        0          1  2  3         4          5  6  7         8          9 ... 40
       8.4.a.a      four numbers  12.4.a.a     four numbers   6.4.a.a     four numbers
       and p        USp(4)        and (−1/p)p  USp(4)         and p       USp(4)
       saddle                     saddle                      band edge   W 18, Z 21, Higgs 32
                    └────────── inside the band ───────────┘  photon      └── outside ──┘
```

The three forms are in the LMFDB (coefficients 1 to 60 equal). Each factor (1 − εpT)(1 − a_p T + p³T²) comes from
counts over p, p², p³ at 15 of 15 primes 5 ≤ p ≤ 59 for each of the three values, and the fourth count is predicted
at 18 of 18.

**The rule for the conductor**, read from M = 1..40.

| Prime | Power in the conductor | Factor |
|---|---|---|
| p ≥ 5 dividing M, M² − 16 or M² − 64 | p¹, also when p² divides (9 of 9 cases, `even_powers.py`) | the pair and the number of the special value that M meets modulo p |
| 3 dividing M | 3¹, also when 9 divides M (5 of 5) | (1 − 3T)(1 + 4T + 27T²) |
| 3 not dividing M (M meets ±4 and ∓8 at once) | 3² | 1 − 9T² |
| 2, M odd | good prime | 1 + T − 2T² + 8T³ + 64T⁴ (from counts over 2^k elements, k ≤ 16) |
| 2, M = 2 mod 4 | 2⁵ | 1 (10 of 10 M, by search) |
| 2, M = 4 mod 8 | 2⁶ | 1 (4 of 4) |
| 2, M = 8 mod 16 | 2² | 1 − 4T² (2 of 2) |
| 2, M = 0 mod 16 | 2⁴ | 1 − 2T (2 of 2) |

Hand case, the Z: the distances from 21 to 0, ±4, ±8 are 21, 17, 25, 13, 29. Their primes are 3, 7, 17, 5, 13, 29,
and the conductor is 3·5·7·13·17·29 = 672945. The W: distances 18, 14, 22, 10, 26 give 2, 3, 5, 7, 11, 13 and
480480 = 2⁵·3·5·7·11·13. The Higgs: 32, 28, 36, 24, 40 give 2, 3, 5, 7 and 5040 = 2⁴·3²·5·7.

**The strip.** k is the whole number of section 3 (values); it is given for sign + and M > 8.

| M | conductor | | sign | zero at s = 2 | L(2), or L′(2), or L″(2) | k |
|---|---|---|---|---|---|---|
| 1 | 315 | 3² · 5 · 7 | + | 0 | 0.4910416070 | |
| 2 | 1440 | 2⁵ · 3² · 5 | + | 0 | 1.0601047056 | |
| 3 | 1155 | 3 · 5 · 7 · 11 | + | 0 | 0.8540456522 | |
| 5 | 585 | 3² · 5 · 13 | + | 0 | 0.6642532904 | |
| 6 | 3360 | 2⁵ · 3 · 5 · 7 | − | 1 | 1.2476225581 | |
| 7 | 3465 | 3² · 5 · 7 · 11 | + | 0 | 1.3328867122 | |
| 9 | 3315 | 3 · 5 · 13 · 17 | − | 1 | 1.1223254406 | |
| 10 | 10080 | 2⁵ · 3² · 5 · 7 | + | 0 | 1.6698458618 | 24 |
| 11 | 65835 | 3² · 5 · 7 · 11 · 19 | − | 1 | 2.6418491165 | |
| 12 | 960 | 2⁶ · 3 · 5 | + | 0 | 0.8864539891 | 24 |
| 13 | 69615 | 3² · 5 · 7 · 13 · 17 | + | 0 | 1.8334745001 | 64 |
| 14 | 110880 | 2⁵ · 3² · 5 · 7 · 11 | + | 0 | 2.1898126202 | 96 |
| 15 | 504735 | 3 · 5 · 7 · 11 · 19 · 23 | − | 1 | 4.1733965166 | |
| 16 | 720 | 2⁴ · 3² · 5 | + | 0 | 0.9803317055 | 64 |
| 17 | 69615 | 3² · 5 · 7 · 13 · 17 | − | 1 | 3.6236518710 | |
| 18 (W) | 480480 | 2⁵ · 3 · 5 · 7 · 11 · 13 | − | 1 | 6.5628008531 | |
| 19 | 216315 | 3² · 5 · 11 · 19 · 23 | − | 1 | 2.9127027669 | |
| 20 | 20160 | 2⁶ · 3² · 5 · 7 | − | 1 | 2.6232511311 | |
| 21 (Z) | 672945 | 3 · 5 · 7 · 13 · 17 · 29 | − | 1 | 4.7842039599 | |
| 22 | 1441440 | 2⁵ · 3² · 5 · 7 · 11 · 13 | − | 1 | 7.0815515761 | |
| 23 | 609615 | 3² · 5 · 19 · 23 · 31 | − | 1 | 5.8617972599 | |
| 24 | 420 | 2² · 3 · 5 · 7 | + | 0 | 0.6157342085 | 128 |
| 25 | 1708245 | 3² · 5 · 7 · 11 · 17 · 29 | + | 0 | 1.0983733929 | 256 |
| 26 | 3500640 | 2⁵ · 3² · 5 · 11 · 13 · 17 | + | 0 | 1.4764172259 | 384 |
| 27 | 1422435 | 3 · 5 · 7 · 19 · 23 · 31 | − | 1 | 4.6665792521 | |
| 28 | 20160 | 2⁶ · 3² · 5 · 7 | + | 0 | 2.4012910755 | 768 |
| 29 | 3717945 | 3² · 5 · 7 · 11 · 29 · 37 | + | 0 | 0.7259109891 | 256 |
| 30 | 22170720 | 2⁵ · 3 · 5 · 11 · 13 · 17 · 19 | + | 0 | 2.9725873201 | 1152 |
| 31 | 2919735 | 3² · 5 · 7 · 13 · 23 · 31 | + | 0 | 1.2060537026 | 512 |
| 32 (Higgs) | 5040 | 2⁴ · 3² · 5 · 7 | + | 0 | 2.2084857662 | 1024 |
| 33 | 7258845 | 3 · 5 · 11 · 29 · 37 · 41 | − | 1 | 3.8799187281 | |
| 34 | 42325920 | 2⁵ · 3² · 5 · 7 · 13 · 17 · 19 | − | 1 | 5.7748051010 | |
| 35 | 5458635 | 3² · 5 · 7 · 13 · 31 · 43 | + | 0 | 0.9687668238 | 576 |
| 36 | 73920 | 2⁶ · 3 · 5 · 7 · 11 | − | 1 | 2.7608748363 | |
| 37 | 21776535 | 3² · 5 · 11 · 29 · 37 · 41 | + | 0 | 3.3217650446 | 2304 |
| 38 | 74884320 | 2⁵ · 3² · 5 · 7 · 17 · 19 · 23 | − | 1 | 12.6589613745 | |
| 39 | 85518615 | 3 · 5 · 7 · 13 · 31 · 43 · 47 | + | 2 | 24.9132856097 | 0 |
| 40 | 1980 | 2² · 3² · 5 · 11 | + | 0 | 1.1894959727 | 1024 |

The W and Z rows reproduce the conductors and values of the notes of 5 December (480480 and 672945, sign −,
L′(2) = 6.5628008531 and 4.7842039599). They were already done there; the brief listed them as open.

**The double zero at M = 39.** The functional equation holds with sign + to 63 bits and fails with sign − (0 bits). The
direct sum for L(2) (section 6) gives −3 × 10⁻³³ with all 344987 terms in PARI at 38 digits (`central.py --pari 39`),
where the last term is 9 × 10⁻³⁵. L″(2) = 24.9133. The other 21 sign + values lie between 0.49 and 3.32.

**Controls.** For each M the test was repeated with one bad prime taken out of the conductor, and with one good
prime put in, for both signs. All 224 controls fail (10 bits at most, against 51 to 66).

## 3. The parts of the conjecture

| Part | Verdict | Counts |
|---|---|---|
| degree | supports | Four numbers per prime on the 4D mesh at 2146 of 2146 good pairs. At 2, a good prime for odd M, the 16 counts give exactly four numbers. |
| transitions | supports, with nothing new | The equation degenerates at M = 0, ±4, ±8: these are 5 of 5 critical energies of the band. No other whole M up to 40 degenerates, and the period equation of the notes has no other singular point. The drop from four numbers to a pair and one is seen at 45 of 45 (three values, 15 primes). The W, Z and Higgs lie outside the band and meet no transition. Away from the special values the row looks the same inside and outside the band. |
| conductor | supports | Primes of the conductor = primes dividing M(M² − 16)(M² − 64): 38 of 38, and 11 of 11 more that were predicted first. 224 of 224 controls fail. A prime that divides a distance to an even power stays in the conductor: 14 of 14 cases (9 with p ≥ 5, 5 with 9 dividing M). In the 3D strip of crystals-3d such primes drop out when the critical point is isolated, 9 of 9 (board messages 2 and 19). |
| fingerprint | supports, 1 case | The free electron of qed-electron at mass m has this family's equation with one step factor of the opposite sign, at M = m² + 4. Its m = 1 row has the conductor 585 and the L(2) of M = 5 here, equal to 30 digits (board messages 3 and 9). Inside the strip no two M share an L-function, also not up to a sign character: 0 of 703 pairs. The lower piece of each sector is a plane curve; 3 of the 4 (24.a, 1785.e, 42.a) are in the knowledge base under plasmas and semiconductor, and exact quantities were not compared across those. |
| values | supports in a changed form; contradicts the literal form | s = 1 is a zero for every M, and s = 2 is the only value where a relation with periods is expected. There, for sign + and M > 8, L(2) = −k π² W02 / M³ with k a whole number at 24 of 24 M (17 to 22 digits, 7 predicted M to 11 digits). W02 = y0·θy2 − y2·θy0 is the cross-product of the Green function (y0 = M·G(M)) with the solution y2 that carries log² of the same order-4 equation. The Green function alone is not a simple fraction of the central value times a power of π: 0 of 43. For sign − (W and Z) L(2) = 0 and L′(2) is not matched. |
| rank | contradicts the literal carry-over from the plane | Exact waves whose four step factors are fractions exist at 38 of 38 M, so at 21 of 21 M with no zero at the centre. Example for the Higgs: X = (−12/11, −10/3, −10/3, 165/4) gives −265/132 − 109/30 − 109/30 + 27241/660 = 32. The orders measured are 0 (21 M), 1 (16 M) and 2 (M = 39). |
| group | contradicts the first half; does not bear on the gauge group | The group is USp(4) at 38 of 38 M (averages of x², x⁴, x⁶ within 3 standard errors of 1, 3, 14 over 29572 primes or more). The W, Z and Higgs, which are different representations of the gauge group, have the same group, and the symmetry of the mesh does not reduce it. The free sector has no gauge turn, so the second half is not tested. At M = 4 and M = 8 the pair has SU(2): 0.998, 1.989, 4.96 and 0.999, 1.994, 4.98 against 1, 2, 5. |
| prediction | supports for a property, not for a transition | The rule of section 2 was applied to M = 41, 42, 44, 45, 46, 48, 52, 56, 60, 72, 80. Conductor and every bad factor were fixed before the test, with no search: 11 of 11 pass (58 to 62 bits). M = 43 and 47 have predicted conductors above 10⁸ and were out of reach. |

The predicted rows:

| M | predicted conductor | | sign found | bits | zero at s = 2 | k |
|---|---|---|---|---|---|---|
| 41 | 5256405 | 3² · 5 · 7 · 11 · 37 · 41 | − | 58 | 1 | |
| 42 | 24961440 | 2⁵ · 3 · 5 · 7 · 17 · 19 · 23 | + | 59 | 0 | 2304 |
| 44 | 411840 | 2⁶ · 3² · 5 · 11 · 13 | + | 62 | 0 | 1536 |
| 45 | 8442105 | 3 · 5 · 7 · 37 · 41 · 53 | + | 59 | 0 | 1728 |
| 46 | 4404960 | 2⁵ · 3² · 5 · 7 · 19 · 23 | + | 60 | 0 | 1152 |
| 48 | 240240 | 2⁴ · 3 · 5 · 7 · 11 · 13 | + | 62 | 0 | 6144 |
| 52 | 2882880 | 2⁶ · 3² · 5 · 7 · 11 · 13 | + | 61 | 0 | 6144 |
| 56 | 16380 | 2² · 3² · 5 · 7 · 13 | + | 62 | 0 | 4096 |
| 60 | 1485120 | 2⁶ · 3 · 5 · 7 · 13 · 17 | − | 58 | 1 | |
| 72 | 19380 | 2² · 3 · 5 · 17 · 19 | − | 58 | 1 | |
| 80 | 1053360 | 2⁴ · 3² · 5 · 7 · 11 · 19 | − | 58 | 1 | |

The 24 values of k are 24, 24, 64, 96, 64, 128, 256, 384, 768, 256, 1152, 512, 1024, 576, 2304, 0, 1024 (M = 10 to
40) and 2304, 1536, 1728, 1152, 6144, 6144, 4096 (M = 42 to 56). Every nonzero one is a product of powers of 2 and
3. Two of the 24 were known before (M = 16 and 32: −1/64 and −1/32 in `mass_family.py`, which is k = 64 and 1024);
the known M = 64 (−3/128) is k = 6144.

## 4. What failed

- No whole M from 1 to 40 has a piece that splits (the equation factors at 0 to 6 of about 57 primes, the chance rate), so nothing of degree 2 was left to look up apart from the three special values.
- The LMFDB has none of the 38 L-functions.
- `count.convolve` refuses the four-fold sum over p² elements for p > 215 (its bound for exactness is q⁴ < 2⁶²).
- `count.Field` does not take p = 2.
- For even M the count over 2^k elements gives t = 4^k exactly (16 of 16), so it leaves nothing for the factor at 2. The factor and the power of 2 had to be searched.
- The Green function alone against the central value: 0 of 43.
- The plane's rank statement in 4D: fraction waves exist for every M.
- PARI's `lfun` at 19 digits shows the zero at M = 39 only to 10⁻¹⁶, and 38 digits need 832469 coefficients. The direct sum replaced it.
- The direct sum with every Bessel value from PARI took 9.5 minutes for the 22 M. The split version takes 3.
- The table of t_p to 300000 fell short for M = 39, which needs 343000 coefficients; it was extended to 345000.
- M = 43 and 47 (predicted conductors 1.4 × 10⁸ and 2.2 × 10⁸) need more than 345000 coefficients.

## 5. Open

1. M = 39. The double zero should be confirmed with more coefficients, and its neighbours with large conductors (43, 47) computed. The reading is open: by the analogy with curves it asks for two independent objects on the solution set, and they are not fraction waves.
2. The rule for k. It behaves like the whole number in the formula for curves (local numbers at the bad primes times a square). No rule was fitted.
3. Sign −, which includes the W and the Z. L′(2) has no formula. The earlier searches against cross-products failed, and s = 3 is not a critical value, so L(3) is not expected to be a cross-product either.
4. Inside the band (M = 1 to 7) the periods need continuation past z = 1/64 before k can be tested.
5. The factor at 2 for even M is a rule by classes found by search (18 M in sample, 9 predicted). It is not derived from counts.
6. Even powers. In 4D (and for curves in 2D) an even power of p in a distance keeps p bad; crystals-3d finds the opposite in 3D. A guess: the turn of the solutions round a special value is a shear when the solution set has odd dimension and a reflection, whose square is the identity, when it has even dimension. The 5D mesh would then behave like 3D. The strip has no case of a fourth power.
7. Gaps in `route/count.py`: the exactness bound of `convolve` (use `ewcount.t_from_tables`); no p = 2 (`ewcount.field2`, `walsh`, `counts2`); no factor from power sums without the mirror assumption, which the bad primes need (`local.factor_from_sums`); no wrapper from factors to coefficients to the functional equation (`feq.Coefficients`, `feq.check`). `euler_factor` with exactly two sums cannot test itself (board messages 6 and 9); here the third count (323 of 323) and the functional equations do that.
8. The gauge-group half of the group part needs a sector with gauge turns; this folder cannot test it.

## 6. Tricks

| Trick | Checked example | Saving |
|---|---|---|
| Four-fold sum as one transform and one dot product per M. G2 = g∗g with g = c − 1, then T4(M) = Σ_s G2(s)·G2(M − s) in whole numbers, t = q − 3 + 3q·G2(M) − T4(M). | equals enumeration at 23 of 23; M = 9, p = 101 gives the equation of `kb/COUNTING.md` | exact where `convolve` refuses; 2146 equations in 6 s |
| A cyclic sum of prime length done as a plain product at a fast transform length, then folded. | same t_p at p = 10007 | 31.6 ms → 14.1 ms per prime at p = 99991 (40 values of M) |
| Bad factors from the special values. For p ≥ 5 the count depends on M modulo p, and a bad M meets one special value. | 45 of 45 factors; then 49 of 49 functional equations | 3 counts per prime instead of one per (M, p) |
| Conductor predicted, then one test per sign. | odd M: 20 of 20 with no search | 4 to 35 s per M instead of a search |
| Central value by a direct sum: L(2) = (16π²/√N) Σ (a_n/n)·K₂(4π√n / N^(1/4)) for sign +. Terms with argument above 30 are summed in extended precision with the series of K₂. | agrees with PARI to 12 digits at 22 of 22; the two versions differ by 7 × 10⁻³⁰ at most | 27 digits from 345000 coefficients, where PARI at 38 digits asks for 832469 |
| p = 2 by the Walsh–Hadamard transform. | fields of 4 and 8 elements against enumeration: 41, 40 and 409, 192 | fields up to 2¹⁶ in seconds |

## Scripts

| Script | What it prints | Time |
|---|---|---|
| `ewcount.py` | the counting helper and its checks | 1 s |
| `strip.py` | the equation at every good prime below 300, M = 1..40; which M split | 6 s |
| `split_scan.py` | the same test for fractions a/b | 7 s |
| `local.py` | the factors at the special values, at 3 and at 2; the three modular forms | 3 s |
| `tp_table.py LO HI` | t_p for every prime in a range and M = 0..40, into `cache/` (ranges used: 0–150000, 150000–300000, 300000–345000) | 99 s, 363 s, 142 s |
| `feq.py M ...`, `feq.py --table` | conductor, sign, controls, order of the zero | 4 to 35 s per M |
| `central.py`, `central.py --pari 39` | L(2) by the direct sum for sign +; every term in PARI for M = 39 | 3 min; 70 s |
| `group.py` | the moments | 3 s |
| `lookup.py` | the LMFDB search and the comparison of pairs | 20 s |
| `predict.py` | the 11 predicted M; L(1) = 0 | 4 min, then 1 min |
| `even_powers.py` | primes met to an even power | 1 s |
| `values.py` | k, and the Green function alone | 10 s |
| `rational_waves.py` | fraction waves for every M | 5 s |
| `make_row.py` | `row.json` | 1 s |
