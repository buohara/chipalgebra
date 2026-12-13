# Investigation topics: where counting on meshes could beat existing methods

12 December 2026. Criterion: the count modulo p is itself the physical answer, with no step from counts to a
real number. Linear problems that only reproduce what Fourier numerics already do are ranked low.

| Rank | Area | What the count is | Current practice | What the method could add |
|---|---|---|---|---|
| 2 | Z_N phases with erratic ground-state counts (fractons, the Z_N Laplacian model) | number of lowest-energy states: solutions of the mesh Laplace equation modulo N (our free-field count) | case by case | an L-function organising the counts over sizes and primes; new models from massive, flux and Dirac constraints |
| 3 | Black holes and string vacua (HEP theory, gravity) | the 4D massive constraint sum (x + 1/x) = M is a Calabi-Yau family; at special M the L-function splits and black-hole entropy there is an L-value | the same counting pipeline, with Deligne-type identities | a lattice-field reading (mass <-> shape parameter, loop integrals <-> periods); the M = 16, 32, 64 identities as new cases |
| 4 | Grain boundaries, twisted bilayers, quasicrystals (materials) | matching rotations are whole-number rotors; the supercell size is the rotor's norm | zeta functions count them; supercell electronics by brute-force numerics | idea, untested: refinement by a prime rotor reduces a supercell problem to the small cell (the user's guess 2) |
| 5 | 4D quantum Hall effect (cold atoms, photonics) | 4D mesh with flux in two planes (equation in `placement4d.py`) | numerics | exact spectra and whole-number invariants |
| 6 | Interacting systems (QED, frustrated magnets in 3D) | ground states or weighted patterns | Monte Carlo, perturbation theory | the largest prize; blocked by products of unknowns |

Speculative link for gravity: the tree of refinements by p is the discrete space used in p-adic holography.

Not confirmed by the search: no source links rotor counting to twisted bilayers (row 4 is our idea); no source
gives a modular or L-function closed form for the 4D massless loop (consistent with ours being new; a full
literature check is still needed).

## First tests

| Topic | Test | Check against |
|---|---|---|
| 2 | ground-state counts of the Z_N Laplacian model on L x L tori from step-factor counting | the mod-N Jacobian formula |
| 3 | the M family's split points against known rank-two attractor examples | Candelas et al. |
| 4 | coincidence rotations of the square and triangular meshes as prime rotors; one twisted-bilayer supercell | direct diagonalisation |

## Sources

- Gapped lineon and fracton models on graphs: https://arxiv.org/abs/2210.03727
- A one-parameter family of Calabi-Yau manifolds with attractor points of rank two: https://arxiv.org/abs/1912.06146
- Rank-2 attractors and Deligne's conjecture: https://arxiv.org/abs/2001.07211
- Lattice Green function (at 0) for the 4d hypercubic lattice: https://arxiv.org/abs/cond-mat/9408097
- Coincidence site modules in 3-space: https://arxiv.org/abs/math/0609793
- Coincidences in 4 dimensions: https://arxiv.org/abs/0712.0363
