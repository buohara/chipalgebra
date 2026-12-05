# Exact fixed-width arithmetic for field-theory sums on a mesh

Status: plan only. Nothing here is built beyond the prototype scripts listed below.

## Goal

Define a computational scheme, on an algebra, that evaluates Feynman-diagram sums on a
finite mesh **exactly**, using only fixed-width modular arithmetic, in a form that
chipalgebra can take as a specification and turn into proven hardware.

Success means: one diagram, specified as an algebra plus an algorithm, built as a circuit,
with its laws proven of the circuit, and its output matching the known value.

## What already exists (in `scripts/`)

| script | what it shows |
|---|---|
| `sta.py` | Spacetime algebra product with exact coefficients (rationals or mod p). Blade labels combine by XOR with a sign. |
| `tree_exact.py` | Tree-level e⁻e⁺ → μ⁻μ⁺ reproduced exactly with that product. |
| `lattice_exact.py` | One-loop bubble on a periodic 8×8 mesh: transforms in F_p, 24 primes, Chinese remainder, exact rational 3041616501001/33509684450025. |
| `loop_schwinger.py` | Photon self-energy of 2D massless QED on an N×N mesh. Converges to the known 4/π (four species). Gauge invariance is an exact zero in F_p. |
| `loop_rationals.py` | Exact rational values of that loop: 1, 5/4, 173/136, 30225406541/23740281872 for N = 4, 8, 16, 32. |
| `bubble_incidence.py` | The same bubble from the mesh's incidence matrix (entries 0, ±1), no transform. Gives the identical rational, and the same residue mod a prime that has no 8th roots of unity. |

All of these are Python with unbounded integers. None is fixed-width and none is hardware.

## The scheme

**Elements.** A field on a mesh with N points per axis, whose value at each point is a
multivector with coefficients in F_p.

**Operations.** All closed, all exact.

1. Transform along each axis (number-theoretic transform). Needs p ≡ 1 mod 4N
   (the 4 covers half-step shifts and √−1).
2. Pointwise geometric product. Over F_p the spacetime algebra is 4×4 matrices, so the
   product can use a matrix scheme (49 multiplications by Strassen, against 256).
3. Pointwise inverse of the momentum-space operator: one field inversion plus products.
   Inversions can be batched (one inversion and about 3n multiplications for n values).
4. Sum over the mesh.

**Width.** One machine word per prime. Larger answers use more primes as independent
channels. Recombination (Chinese remainder, rational reconstruction) happens once, outside
the hardware.

**Laws to prove of the circuit.**

- The algebra's own: associativity and distributivity of the product; transform followed
  by inverse transform is the identity; convolution becomes pointwise product.
- Physical: gauge invariance of the photon self-energy, Σ_μ 2 sin(q_μ/2) Π_μν(q) = 0,
  as an exact zero residue.

## Two routes for the arithmetic

- **Transform route.** Fast (N log N per axis) but restricts the prime to p ≡ 1 mod 4N and
  needs a regular periodic mesh.
- **Incidence route.** Build the operator from the mesh's incidence matrix (entries 0, ±1)
  and solve a sparse linear system mod p. Works for any prime and any mesh shape. Slower.
  Worth keeping because it needs no roots of unity and because its determinant is a
  count of spanning trees, which may matter for direction 1.

## Decisions to make first

1. **Which diagram is the target.** Recommended: the 2D photon self-energy, because the
   answer is known (4/π), the sum is small, and it has a physical law to prove.
2. **Which prime(s).** Candidates: 2³¹ − 2²⁷ + 1 and 2⁶⁴ − 2³² + 1. Both support
   power-of-two transforms far beyond any mesh used here. Check each for bad residues
   (a denominator that vanishes) at the chosen N.
3. **Whether the gamma-matrix trace is done in hardware.** In `loop_schwinger.py` it was
   reduced by hand to a closed formula. Doing it with the algebra's product in the
   circuit is the more honest test of "a scheme on an algebra" and costs more.
4. **How the specification is written.** chipalgebra's specifications currently select a
   built-in family. This needs a field-on-a-mesh layout and a transform; see what its
   transform family already provides (the paper mentions ZMOD exists only inside it).

## Milestones

1. **Fixed-width software model.** Rewrite `loop_schwinger.py`'s F_p path with explicit
   word widths and modular reduction, no unbounded integers. Pass: residues equal the
   existing script's for N = 8, 16, 32.
2. **Trace in the algebra.** Replace the hand-reduced trace with products from `sta.py`
   (or its 4×4 matrix form). Pass: same residues.
3. **Multi-prime run.** k primes in parallel, reconstruct the rational. Pass: reproduces
   5/4 and 173/136. Record how k grows with N.
4. **Specification in chipalgebra.** Pass: the software model is generated from, or
   proven against, the specification.
5. **Circuit and proofs.** Pass: gauge invariance and the algebra's laws proven of the
   netlist; output equals the model on every input tried, and a planted fault is rejected.

Stop and reassess after milestone 3 if the number of primes needed grows faster than
about N². At that point exact reconstruction is impractical and the scheme is only
useful for verification, not for producing answers.

## Known limits

- Exact answers on a finite mesh are rationals. The physical number is their limit as
  the mesh refines. This scheme does not take that limit.
- The simplest mesh derivative describes several particle species at once (4 in two
  dimensions, 16 in four). The staggered form reduces this to 2 and 4.
- Electron loops use the standard sign rule. The spacetime-algebra action with
  anticommuting components is unresolved (see `lfunction.tex`, Section 3).
- Four dimensions has not been attempted. It needs a mass or a large box, and
  convergence will be slower than the two-dimensional case.
- General multi-loop diagrams do not reduce to transforms and pointwise products.

## First session, concretely

Do milestone 1 for N = 8 with one 31-bit prime, then milestone 2. Both are a few hours
and neither needs chipalgebra changes.

## Later finding that bears on this plan (massive electron, m = 1/2, 2D mesh)

Scripts: `massive_selfenergy.py`, `massive_four_photon.py`, `four_photon.py`.

At zero photon momentum, every one-loop diagram is an exact combination
`a + b*A1 + c*A2` with fractions a, b, c, where A1 and A2 are the mesh averages of 1/den
and 1/den² (den = sin²k1 + sin²k2 + m²). Examples: each four-photon box is
2 − A1/2 − A2/2; the q² coefficient of the photon self-energy is (67·A2 − 28·A1)/48.
Charge conservation shows up as the three coefficients each cancelling separately.

Consequence for the scheme: a diagram's answer can be carried as a short vector of
fractions against a fixed basis of mesh constants. Computing those fractions is exact
rational arithmetic and needs no limit and no transcendental numbers. This may be a
better target for fixed-width hardware than reconstructing one large rational per mesh size.
The coefficients above were found by integer-relation search on 15 to 40 digit values,
not derived; deriving them by exact reduction is the work to do.
