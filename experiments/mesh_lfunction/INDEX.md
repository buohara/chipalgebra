# Scripts

One line per script, from its docstring. Results: [NOTES.md](NOTES.md); status: [STATUS.md](STATUS.md).


## Shared code and checks

| Script | What it does |
|---|---|
| [meshga.py](meshga.py) | Mesh, multivector field, constraint, counter: one library for the mesh experiments. |
| [ga.py](ga.py) | A small geometric-algebra helper for meshes in any dimension. |
| [sta.py](sta.py) | Spacetime algebra with exact coefficients. A multivector is a dict {blade bitmask: coefficient}. |
| [references.py](references.py) | Reference values for the comparison tests (compare.py). Each is independent of the mesh method. |
| [compare.py](compare.py) | The mesh method (meshga.py) against independent references (references.py). |
| [meshga_check.py](meshga_check.py) | Checks of meshga.py against results already known, then first runs of the new pieces. |
| [check.py](check.py) | Numerical checks of the identities stated in lfunction.tex. Run: python3 scripts/check.py |
| [worked_examples.py](worked_examples.py) | The small worked examples of the second draft (docs/lfunction/lfunction2.tex), each recomputed. |

## Line and plane: free and massive fields

| Script | What it does |
|---|---|
| [cell_derivative.py](cell_derivative.py) | Free field on all the cells of a square mesh (vertices, edges, faces). |
| [cell_walks.py](cell_walks.py) | The field on every kind of cell (vertices, edges, faces) of a square mesh, and its walks. |
| [prime_steps.py](prime_steps.py) | Steps along any direction, and steps of prime size, for the field on all the cells of a square mesh. |
| [mesh_lvalue.py](mesh_lvalue.py) | Free energy per site of a free field on the infinite square mesh with mass^2 = 1, |
| [plane_grades.py](plane_grades.py) | The plane, cell by cell: which L-values appear on vertices, edges and faces. |
| [dual_mass.py](dual_mass.py) | Mesh and dual as two fields, mass as the coupling between them (meshga DualPair), plane. |
| [volume_mass.py](volume_mass.py) | Mass written with the volume element, on the plane (meshga Constraint kind="volume"). |
| [mass_tests.py](mass_tests.py) | Two readings of mass, tested. |
| [rotation_mass.py](rotation_mass.py) | The plane at the one mass where the counts are built from prime multivectors: c = 4 sqrt 2 (c^2 = 32). |
| [tilted_grids.py](tilted_grids.py) | Refinements that scale and turn: tilted grids on the plane and in four dimensions. |
| [tilted_refinement.py](tilted_refinement.py) | Tilted refinement on the plane: lambda = a + b e12 (a^2 + b^2 = p) acting on patterns modulo p by |
| [h3_refinement.py](h3_refinement.py) | H3, level 2 and 3: refine the periodic square mesh from p^s x p^s to p^(s+1) x p^(s+1). |
| [h3_resolution.py](h3_resolution.py) | H3: does a mesh whose size is a prime p 'see' the per-prime number a_p? |
| [three_readings.py](three_readings.py) | One mesh operator read three ways: as waves (count of solutions), as paths, and as checks. |
| [projector_mod_p.py](projector_mod_p.py) | One operator, three readings, modulo p. |
| [paths_mod_p.py](paths_mod_p.py) | Sums over closed mesh paths, read modulo p, against the numbers a_p from counting solutions. |

## Plane: gauge fields and interactions

| Script | What it does |
|---|---|
| [flux_constraint.py](flux_constraint.py) | A background gauge field changes the constraint itself. |
| [rotor_constraint.py](rotor_constraint.py) | A field whose internal direction turns as it hops (uniform non-commuting background). |
| [turning_all_cells.py](turning_all_cells.py) | The field on all the cells in the turning field (steps along x turn by R1, steps along y by R2). |
| [turning_lvalue.py](turning_lvalue.py) | Turning field (quarter turns that do not commute): is the free energy a value of its L-function? |
| [placement2d.py](placement2d.py) | Where do the gauge turns and the mass go? The plane, half a unit of flux through every face. |
| [electron_lvalue.py](electron_lvalue.py) | The lattice electron (Wilson-Dirac field) on the square mesh: constraint, count mod p, L-value. |
| [electron_masses.py](electron_masses.py) | Lattice electron: at which masses is the free energy a value of the constraint's L-function? |
| [ising.py](ising.py) | The two-dimensional Ising model on the chain: mesh, dual, one equation, primes, L-function. |
| [clock.py](clock.py) | The three-state clock (Potts) model: flux conserved modulo 3, no known reduction to free paths. |
| [refinement_tests.py](refinement_tests.py) | Prime refinement on models with interactions: what carries over, and what does not yet. |
| [interaction_levels.py](interaction_levels.py) | Do interacting quantities have their own refinement number? |
| [four_photon.py](four_photon.py) | One electron loop with four photons attached, massless QED on a 2D mesh. |
| [loop_schwinger.py](loop_schwinger.py) | One-loop photon self-energy of massless QED in two dimensions on an N x N mesh. |
| [lattice_exact.py](lattice_exact.py) | One-loop bubble on a periodic N x N lattice, computed exactly: modular Fourier transforms |

## 4D: free and massive fields

| Script | What it does |
|---|---|
| [mesh4d.py](mesh4d.py) | The massless field on the four-dimensional mesh. |
| [dual_mass_nd.py](dual_mass_nd.py) | Mass as the coupling between each cell and its dual partner, in 2, 3, 4 (and 5) dimensions, with and |
| [neighbour_nd.py](neighbour_nd.py) | Neighbour coupling (each cell to the dual cells of its kind half a diagonal away, averaged) in 2D and 4D. |
| [wzh_lfunction.py](wzh_lfunction.py) | The L-functions of the W, Z and Higgs on the 4D mesh: u1 + u2 + u3 + u4 = M, M = 18, 21, 32. |
| [wz_precise.py](wz_precise.py) | W and Z (sign -): L-functions with more coefficients, then a search for the Higgs-shaped formula. |
| [periods4d.py](periods4d.py) | Massive 4D field (W, Z, Higgs masses): L-values against cross-products of periods. |
| [mass_family.py](mass_family.py) | More masses for the identity L(2) = r x pi^2 x (y0 th y2 - y2 th y0) (found at M = 32 with r = -1/32). |
| [mass_limit4d.py](mass_limit4d.py) | Mass as a limit of ratios on the 4D mesh (plan A1, A2). |
| [freeenergy4d.py](freeenergy4d.py) | Massive 4D field: L'(2) against cross-products of the free-energy family with the loop family. |
| [freeenergy_lvalues.py](freeenergy_lvalues.py) | Massive 4D field: free energy f(M) against L(4), L(3), L(E_M, 2 or 3), zeta(3), logs (single quantities). |
| [scan4d_masses.py](scan4d_masses.py) | 4D: is there a mass where the counts of u1 + u2 + u3 + u4 = M become simple (vanish on a class of primes, or split |
| [mirrored_pair.py](mirrored_pair.py) | Mirrored-pair test for the two angles per prime (W, Z, Higgs masses, 4D). |
| [angles.py](angles.py) | Each prime acts on the solutions as one operation; its trace is the count. Pull out its angles. |
| [free_ladder.py](free_ladder.py) | The free field on meshes of 2 to 5 dimensions: how many numbers each prime gives. |

## 4D: electron and gauge fields

| Script | What it does |
|---|---|
| [dsta_handedness.py](dsta_handedness.py) | Tests on the DSTA Dirac operator (imported read-only from ~/Documents/resuem/dsta/code), massless, |
| [electron4d.py](electron4d.py) | The DSTA electron on the 4D mesh, neutral and charged, counted modulo primes. |
| [electron4d_equation.py](electron4d_equation.py) | Check: the charged mesh electron (whole multivector, half a unit of flux in the 1-2 plane, time direction 0) |
| [placement4d.py](placement4d.py) | The plane's placement, carried to four dimensions. |
| [slides.py](slides.py) | Right multiplication on the mesh as a half-step slide. |
| [trivector_mass.py](trivector_mass.py) | Hestenes' equation with the mass term as one trivector:  nabla psi = m psi T,  T = g0 g1 g2,  psi even, 4D (+ - - -). |
| [trivector_count.py](trivector_count.py) | Counts modulo p for Hestenes' equation in the centre-label form  k psi = m psi T  (trivector_mass.py). |
| [trivector_law.py](trivector_law.py) | Pieces of the counts for the centre-label Hestenes equation, and the rules they follow (4D, + - - -). |
| [gauge_lfunction.py](gauge_lfunction.py) | L-function of the 4D charged field in a uniform half-flux (face turn w = -1 in the 0-1 plane). |
| [su2_mesh.py](su2_mesh.py) | An SU(2) gauge field on the four-dimensional mesh, counted modulo p, and the rotation at each prime. |
| [electroweak.py](electroweak.py) | The electroweak fields on the four-dimensional mesh, to second order about the Higgs vacuum. |
| [w_self.py](w_self.py) | The W's self-interaction on the mesh: a W moving through a W field. |

## QED against an Euler product

| Script | What it does |
|---|---|
| [qed_e2.py](qed_e2.py) | The e^2 term on the 4D mesh (electron loop with one photon), by direct expansion: a reference for two-loop counts. |
| [two_loop_count.py](two_loop_count.py) | Two-loop diagram (electron loop with one photon) counted modulo primes; modulo p it is the diagram with every line cut off at p steps. |
| [one_line_counts.py](one_line_counts.py) | The photon and electron lines of that diagram, one time direction: counts split into a polynomial and the numbers per prime; the photon line's closed loop as (3/pi^2) L(g, 2), g of level 12. |
| [two_loop_split.py](two_loop_split.py) | The two-loop count with everything built from fewer lines taken away; size of the leftover, whole and for the part the integrand can see. |
| [two_loop_slices.py](two_loop_slices.py) | The two-loop count cut into slices, one for each photon wave (the electron in a fixed wave of A); along an axis each slice is a plane curve plus a 3D part with four numbers per prime. |
| [slice_family.py](slice_family.py) | How a slice's rule changes with the photon wave: one counting rule for the family, two signs that fix the shape of its four numbers, special waves, exact solutions in fractions. |
| [line_gas.py](line_gas.py) | The line read as a gas: states are whole-number solutions, energy is log Q, the L-function zeta(s) L(s) is the partition function and s the inverse temperature. |
| [group_gap.py](group_gap.py) | The first nonzero level of the mesh {N,3} with rotation group PSL(2, Z/N), against a circle of N points, as N grows. |
| [lattice_constants.py](lattice_constants.py) | The three constants of one-loop perturbation theory on the 4D mesh, Z0, Z1 and F0, to 30 digits, and a search for whole-number relations with values of the card 6.4.a.a. |
| [lattice_slopes.py](lattice_slopes.py) | The averages ⟨ln k²⟩ and ⟨k² ln k²⟩ on the 3D and 4D meshes to 60 digits, searched against the slopes of the cards at s = 0 and s = −1, with a control on the square net. |
| [partner_test.py](partner_test.py) | Partner numbers: the values of φ at the source and at the diagonal neighbour with their twins, on the square net, the 3D mesh and the 4D mesh, searched for product relations; F0 searched with Euler's constant in every list. |
| [twin_rule.py](twin_rule.py) | The rule behind the formula for F0: 96 P′ + 4 P at M = 8 for the four twins of Z0, searched against elementary numbers. |
| [seven_directions.py](seven_directions.py) | The free field on a mesh of 7 directions, counted exactly modulo primes l = 1 mod p: the test of the row predicted from the meshes of 2 to 5 directions. The counts are kept in `seven_directions.json`. |
| [nine_directions.py](nine_directions.py) | The free field on a mesh of 9 directions: the row written before any count, then counted with the exact counter of `seven_directions.py`. The counts are kept in `nine_directions.json`. |
| [su3_face.py](su3_face.py) | The gluon field with its group switched on. The elements of SL(2, Z/p) and SL(3, Z/p) are counted by trace, and one face of SU(3) carries the card of the triangular net times p³. The states on a loop are the points of the lattice of the triangular net, and two sums over them are L-functions of the field Q(√−3). |
| [group_average.py](group_average.py) | The bridge test. The average of 1/(2n − tr U₁ − … − tr U_n) over n independent elements of SU(2), for n = 2, 3, 4, searched against the constants of the mesh of n directions at 100 digits. |
| [plane_families.py](plane_families.py) | The plane with mass: where L(1) vanishes there are exact waves with fraction step factors, and one such wave generates more. |
| [consistency.py](consistency.py) | Checks of the two-loop equations against the mesh's own: sign of the mass, and the photon from F on faces. |
