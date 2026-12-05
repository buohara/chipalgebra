# Hypotheses and experiments

The principle under test: a mesh and its dual, the geometric derivative, and an action with
its symmetries together determine the quantum theory through an arithmetic structure, and
L-functions are the bookkeeping for that structure.

The competing explanation (the null): values of mesh propagators are integrals attached to
the frequency equation, such integrals are sometimes L-values for reasons already known in
number theory, and nothing specific to the physics is involved.

Each hypothesis below has a prediction that can fail. "Status" records what has been run.

## H1. The free partition function is an L-value of the frequency equation

**Claim.** For a free massive field on a regular mesh, at masses where the frequency
equation has whole-number coefficients, the free energy per cell is a fraction times a power
of pi times an L-value of that equation.
**Experiment.** Repeat the square-mesh test on a different mesh: equilateral triangles (the
DSTA in-plane mesh). Compute the free energy to 20+ digits, build the L-function from point
counts, search for a relation with small fractions.
**Fails if.** No relation at 20 digits for any of several whole-number masses.
**Status.** Passed on the square mesh at one mass (15 digits, `mesh_lvalue.py`). Not tried
elsewhere. Even if it passes it does not separate the principle from the null.

## H2. The sign pattern on primes corresponds to a physical operation

**Claim.** The propagator needed the L-function with a sign on each prime set by its
remainder mod 4 (`twist_probe.py`). That sign is produced by a definite change to the mesh
theory: a twisted boundary condition, a change of metric signature, or a staggered sign.
**Experiment.** Write the frequency equation for each modified theory, count points mod p,
compare with the signed counts.
**Fails if.** None of the modifications reproduces the signed counts.
**Status.** FAILED for the candidates tried (`h2_sign_pattern.py`, primes 7 to 79): flipping the
sign of one hop (equivalently one direction counted negatively) gives the unsigned a_p;
counting genuine oscillations (cos, sin mod p) gives a_p plus a constant; weighting by
"XY is a square" in single-step (Dirac) variables gives only the bare sign. The weight
"X is a square" gives a different sequence altogether (a second curve attached to the
electron's single-step description; not identified). Current reading: the sign comes from
which of the curve's two periods the propagator is, not from a change of theory.

## H3. Changing mesh resolution by a prime acts as the coarsening operation

**Claim.** The per-prime numbers a_p are eigenvalues of "coarsen the mesh by p" acting on a
quantity of the mesh theory itself, not only on an abstract wave attached to the curve.
**Experiment.** For the square mesh at mass^2 = 1: take a mesh quantity as a function of the
mesh's shape (for example the propagator on a sheared or rescaled mesh), sum it over the
p + 1 sub-meshes of index p, and test whether the result is a_p times the original.
**Fails if.** No mesh quantity behaves this way for p = 7, 11, 13.
**Status.** PASSED in a precise form (`h3_resolution.py`, `h3_refinement.py`). Let g(N) be the
point-to-itself propagator on the periodic N x N square mesh, an exact fraction.
- g(p) = a_p / (M - 4) modulo p: 10 of 10 cases (M = 5, 6, 7; p = 7 to 17).
- g(p^2) / g(p) = the unit root of T^2 - a_p T + p, modulo p^2: 20 of 20 cases (p = 5, 11, 13),
  when M equals its own p-th power modulo p^2.
- g(p^3) / g(p^2) = the same unit root modulo p^3: 2 of 2 cases (p = 5).
- Control with M not its own p-th power: one mismatch, one agreement.
So refining the mesh by a factor p multiplies the propagator by the L-function's root at p.
Caveat: level 1 can be derived by hand from the frequency equation alone, so this does NOT
separate the principle from the null as originally hoped. It is a property of the free
theory's equation. It may be a known kind of congruence; not checked.

## H4. Diagram values live in a small space with exact fractional coordinates

**Claim.** At fixed mass and zero external momentum, every one-loop diagram is a combination
with fractional coefficients of a short, fixed list of mesh constants, and conservation laws
are linear relations among the coefficient vectors.
**Experiment.** Count the basis constants needed for one-loop diagrams in four dimensions,
and for two loops in two dimensions.
**Fails if.** The list grows with each new diagram instead of closing.
**Status.** Passed in two dimensions at one loop with a basis of three
(`massive_selfenergy.py`, `massive_four_photon.py`). This is the computational hypothesis and
stands or falls independently of the L-function ones.

## H5. Each diagram has its own L-function

**Claim.** A diagram that is not built from one-loop pieces has its own frequency-type
equation, and its value is a combination of L-values and related constants of that equation.
**Experiment.** The sum of G(x)^3 on the square mesh (25 digits already in
`interacting_probe.py`): write its equation, count points mod p, look for a matching wave,
test for a relation.
**Fails if.** The per-prime numbers match no wave of small level, or no relation appears.
**Status.** A first search against the one-loop curve's L-values found nothing.
Refinement test run (`interaction_refinement.py`, `interaction_levels.py`, `interaction_level4.py`),
with S_k = sum over x of G(x)^k on the p^s meshes, exact modulo p^3 or p^4:
- g and S2 (both free-theory quantities; S2 is the mass-derivative of g) settle on the free root
  alpha. S2 lags g by one level. p = 5: ratios 18, 88, 113 against alpha = 113 mod 125; p = 11: all
  eight masses reach alpha at the third level.
- S3 and S4 (two and three loops) do not settle: p = 11, three levels, ratios differ even modulo p in
  most cases; p = 5, four levels, S3 ratios are 24, 14, 19 modulo 25.
So no interacting quantity shows a refinement number of its own at the depth reachable.
Limit of the test: it detects one dominant root. A quantity governed by several roots of equal
size would need a recurrence test over two or three more levels (meshes of 3125 and up).
The diagram's own equation has still not been written down.

## H6. Stability and the bound on per-prime numbers are the same statement

**Claim.** "Conserved positive form, so roots on the unit circle" (DSTA) and the bound
|a_p| <= 2 sqrt(p) are one theorem, not an analogy.
**Experiment.** None yet. It needs a construction in which the layer map and the per-prime
operation are literally the same operator.
**Status.** Analogy only. Not falsifiable in its present form.

## H7. Particle quantum numbers have an arithmetic meaning

**Claim.** Handedness, charge or hypercharge assignments correspond to arithmetic data.
**Status.** No testable form. Depends on H2. On the mesh side, the DSTA operator supports
exactly a phase and a handed phase as internal symmetries (`dsta_symmetry_explained.py`);
nothing links them to an L-function.

## H8. An interaction changes the constraint itself (raised by the user)

**Claim.** Coupling the field to a gauge field does not just add diagrams built from the free
propagator; it changes the frequency equation, and with it the L-function.
**Experiment.** Square mesh, charged field, uniform background flux P/Q per cell
(`flux_constraint.py`).
**Status.** PASSED for a fixed background field.
- The two mesh shifts stop commuting: shift_x shift_y = q shift_y shift_x, q = exp(2 pi i P/Q).
  Their Q-th powers X, Y still commute.
- The frequency equation becomes Pi(M) = X + 1/X + Y + 1/Y with Pi a degree-Q polynomial set by
  the flux: M^2 - 4 (flux 1/2), M^3 - 6M (1/3), M^4 - 8M^2 + 4 (1/4), M^6 - 12M^4 + 24M^2 - 4 (1/6).
  Checked to 1e-12. Whole-number coefficients only for Q = 2, 3, 4, 6; for Q = 5 they involve sqrt 5.
- The free energy with the field on is (1/Q) times the no-field value at the shifted parameter,
  to 9 digits in five cases. Flux 1/2 at M = 3 and flux 1/3 at M = -1 both give Pi = 5, i.e. the
  same L-value as the no-field mesh at M = 5.
This is a background field, not a fluctuating one. The earlier negative results were all for
terms of the expansion around zero field. Open: what happens when the field is summed over.

**Summed over (first case, `gauge_sum.py`).** 4 x 4 periodic mesh, gauge field = a sign on each
edge, all 2^17 inequivalent backgrounds enumerated exactly, weight w per frustrated cell,
Z(M, w) = sum over backgrounds of w^f det(M - A).
- At w = 1 (all backgrounds equal) Z is exactly 2^17 times the pairing polynomial of the mesh
  (sum over ways to pair neighbouring sites, (-1)^pairs M^unpaired). Verified coefficient by
  coefficient.
- Its 16 roots are all real and lie within 2 sqrt(3) = 3.4641 (largest 3.2161). Equivalently each
  root M has T^2 - M T + 3 = 0 with |T| = sqrt 3: the shape of an L-function factor with the prime
  replaced by (neighbours - 1) = 3. The free mesh violates this bound (band edge 4).
- As w goes 0 -> 1 the largest root moves 3.67 -> 3.22, crossing the bound near w = 0.3; roots are
  complex at small w and all real from w = 0.2 on.
Limits: sign-valued field only, one small mesh, first power of the determinant, and the bound at
w = 1 is (as recalled) a known theorem about pairing polynomials.

**General form, independent of the interaction (`loop_product.py`).** Matter on vertices, any group
element on each edge. With M = T + (neighbours - 1)/T, the matter determinant det(M - A_U) equals,
up to explicit powers of T, det(1 - B_U/T)^... where B_U acts on directed edges without reversal;
and 1/det(1 - B_U/T) is a product over the mesh's prime closed loops, each entering only through
the gauge field's holonomy around it, in the representation the matter carries. Verified to 1e-14
for sign, phase and SU(2) fields on the 4 x 4 mesh. This is the T^2 - M T + 3 of the summed case.
Dictionary: prime loop <-> prime; holonomy <-> per-prime rotor; charge <-> representation;
eigenvalues of the matter operator <-> the other side of the identity.

## Already falsified

- Conserved sums of diagrams become L-values. (Massive electron: the conserved coefficient
  needs the non-L constant; some non-conserved pieces do not.)
- The extra modes of the DSTA Dirac scheme are the opposite-handed partners. (They carry
  both hands.)
- A weak-type rotation group exists among local operations on the DSTA mesh. (Search up to
  one step found only the phase and the handed phase.)

## Decision rule

Outcome of the first round: H2 failed, H3 passed. H3 establishes "per-prime numbers are
eigenvalues of mesh refinement" for the free theory, but as a consequence of the frequency
equation. What would separate the principle from the null must involve interaction or
symmetry: H5 (a two-loop diagram's own equation and its refinement behaviour) is the next
target. A sharper version of H5 to try first: does the refinement rule of H3 hold for the
two-loop sum of G(x)^3 on the p^s meshes, and with which roots?
