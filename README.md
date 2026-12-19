# lfunctions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902116.svg)](https://doi.org/10.5281/zenodo.24902116)

This project builds a periodic table of physical systems from their L-functions. A system is put on a mesh,
where its equation has whole-number coefficients. The solutions of that equation are counted modulo each prime,
and the counts build an L-function. Physical quantities of the system are then read from the L-function. The
goal is to find and classify the L-functions of physical systems, in order to assist materials research.

The first results are in. Three constants that papers on lattice field theory tabulate as decimals come from one
L-function, and one of them has a closed formula. The features of an L-function follow from the geometry of its
system, by rules checked on hundreds of counts. The work is numerical: identities are checked to 60 or 70
digits, and each rule is stated with the number of cases it was checked on.

## Background

A statistical model has a partition function, which is the sum over its states of e^(−energy/temperature). The
model changes phase where that function blows up or vanishes. For some model systems the partition function is a
zeta function or an L-function, and s is the inverse temperature.

| System | Partition Function | Phase Change |
|---|---|---|
| states are the whole numbers n, with energy log n (Bost and Connes) | ζ(s) | at s = 1 |
| a chain of spins with energies taken from whole numbers (Knauf) | ζ(s − 1)/ζ(s) | at s = 2 |

The free energies of several plane models (dimers, spanning trees, the Ising magnet at some temperatures) are
values of L-functions. Kapustin and Witten derived the geometric form of the Langlands programme from a
four-dimensional gauge theory, and Ben-Zvi, Sakellaridis and Venkatesh carry that picture over to number theory,
where L-functions are treated as partition functions. This project takes that picture as its guide. A search on
18 December 2026 found no use of L-functions to classify materials or their phases, so the field is open.

In this project the transitions of a system lie along the parameter of its equation, which is an energy, a mass
or a temperature. The L-function at whole numbers s gives the physical constants of the system.

## One Worked Example

An electron hops on a square net. A wave is multiplied by X for each step in one direction and by Y for each step
in the other, and its energy is E = X + 1/X + Y + 1/Y. At energy 5 the equation of the system is

```
X + 1/X + Y + 1/Y = 5
```

| Stage | At Energy 5 |
|---|---|
| count modulo a prime | Modulo 7 the values of X + 1/X for X = 1, …, 6 are 2, 6, 1, 6, 1, 5. Two of them add to 5 only as 6 + 6, which happens for 4 pairs (X, Y). |
| the number at each prime | The equation is a curve of genus one, and its count modulo a good prime p is p − 3 − a_p. So a_7 = 0. The counts of 12 modulo 11 and modulo 13 give a_11 = −4 and a_13 = −2. |
| the L-function | The numbers a_p are those of the L-function with the label 15.a in the LMFDB, the public catalogue of L-functions. |
| a physical value | The average of 1/(5 − X − 1/X − Y − 1/Y) over all waves with \|X\| = \|Y\| = 1 is 0.254049840024. It is the response of the net at the point where it is driven, and it equals a period of the curve divided by 2π. |
| the conductor | The equation degenerates at E = −4, 0 and 4, which are the edges and the middle of the band. The distances from 5 are 9, 5 and 1. Their primes are 3 and 5, and the conductor of the L-function is 15. |

The same L-function belongs to a screened charge on the square net and to the electron in a magnetic field of
half a unit of flux per face at E = ±3.

## Results

| Result | Evidence |
|---|---|
| Three constants enter every first-order calculation for a massless field on the 4D mesh, and papers tabulate them as decimals. All three are read from one L-function, 6.4.a.a. Z0 = 3 L(2)/π². F0 = γ + 4 ln 2 + (2π²/3) Z0. Z1 is tied to L(1), L(2) and one further number by one product relation. | 70 digits each. Papers list F0 as an independent decimal, and three searches of the literature found no formula for it. The formula reduces the three constants to two. |
| The growth rate of the number of spanning trees of the 4D mesh is 12 L′(6.4.a.a, 0) + (14/3) ζ(3)/π² = 1.99970764… | 60 digits |
| A free field on a mesh of n directions gives n numbers per prime, each of size p^((n−1)/2). | n = 2, 3, 4, 5: 74 of 74, 48 of 48, 16 of 16 and 6 of 6 cases, where a case is one prime and one mass |
| The bad primes of an L-function are the primes that divide the distance from the parameter to a special value. | 108 of 108 curves of the two shared plane families and 117 of 132 curves that belong to one net; 94 of 94 cases in 3D and 38 of 38 in 4D |
| At the massless point M = 2n the L-function loses numbers, and its bad primes are exactly the primes up to n. | n = 3, 4, 5, 6, 8: 5 of 5 |
| In the plane, the density of states and the response at the origin are a simple fraction times a period of the curve, and the free energy is a simple fraction times L′(0). | 17 of 17, 79 of 79 and 54 of 54 curves. The rule for the free energy fails at all 25 fractional parameters, and all three rules fail for the 15 curves that belong to one net. |
| One L-function serves several systems. | 15 L-functions occur in more than one physics area. The triangular and honeycomb Ising magnets at dual temperatures have equal L-functions. |
| A zero of the L-function at the centre of its strip goes with exact waves whose step factors are fractions. | 33 of 33 cases with a zero and 0 of 44 without, on curved meshes |
| A pair of particles on a mesh of n directions is a free field on 2n directions. For n = 4 its L-function splits into pieces that enter 1, 7, 20, 28 and 14 times. | 1240 of 1240 counts |
| On a curved mesh, a level that lies in a number field of degree d gives 2d numbers per prime. | 178 of 178 counts for d = 1 and 2, and 27 of 27 for d = 3 |

The last three rows come from the [mining](mining/) folders, and six independent checks of their claims passed.
The pieces of
L-functions found so far are listed in [mining/CARDS.md](mining/CARDS.md): 663 pieces, 233 of them with a label in
the LMFDB, and 34 that occur in readings at more than one energy scale. The detailed tables are in
[docs/RESULTS.md](docs/RESULTS.md), the dated record of every measurement is in
[NOTES.md](experiments/mesh_lfunction/NOTES.md), and what was tried and failed is in
[TRIED.md](experiments/mesh_lfunction/TRIED.md).

## The Conjecture

The L-functions of physical systems form a table that does for physical systems what the periodic table does for
the elements and what the standard model does for the particles, and the phase diagram of each system is read
from its L-functions. The reason to expect such a table is that all three are tables of representations. The
periodic table sorts the elements by the representations of rotation symmetry, which are the shells. The standard
model sorts the particles by the representations of its gauge groups. An L-function belongs to a representation
as well.

The known tables describe ordinary matter. The same format can be applied to plasmas, nuclear matter, the
electroweak and strong fields, gravity, and invented theories on a 5D mesh. The aim is to find structures there
that the known tables do not contain.

The table is ordered by the geometry of a system and by its group, because every regularity measured so far is
geometric. The dimension of the mesh fixes how many numbers each prime gives and their size. An odd or even
dimension fixes the kind of group and whether a zero at the centre can occur. The special values of the
parameter are the points where every step factor is 1 or −1. A group and one of its representations give an
equation: the trace of an element of SU(2) is the step X + 1/X of the meshes here, and the trace for SU(3)
gives the triangular net. The energy scales of physics are the places where systems are looked for, and they
are not an axis. A scale is a label of how a system is read: the equation of the square net is an electron at
room temperature and a screened charge in a plasma.

The entry of the table is a family, which is an equation with its parameter. The L-function at one value of the
parameter depends on the arithmetic of that value: the square net has conductor 15 at energy 5 and conductor
450,590,150,010 at energy 5.001, and the physics is the same at both.

| Part | Statement | State |
|---|---|---|
| degree | The number of numbers per prime is fixed by the geometry. For the free field it is the dimension of the mesh. | measured for 2 to 5 directions |
| transitions | A transition of the system is a value of the parameter where its equation degenerates. | measured for band edges, saddle energies, touching bands and the Ising critical temperatures, all known before |
| conductor | The primes of the conductor are the primes at which the parameter meets a transition. | measured, as in the results above |
| fingerprint | Two systems with the same L-function share their exact quantities up to simple fractions, and a duality appears as equal L-functions. | measured in 15 cases |
| values | The values and slopes of the L-function at whole numbers s are physical quantities. | measured in the plane and for the constants of the 4D mesh; it fails at fractional parameters |
| rank | A zero at the centre goes with exact waves whose step factors are fractions. | measured on curved meshes |
| group | The group of the L-function is the symmetry of the system, and in 4D the gauge group appears in it. | open; the group is orthogonal for an odd number of directions and symplectic for an even number |
| prediction | A row predicts a transition or a property that had not been computed or measured. | next: the mesh of 7 directions, which the rules predict before it is counted |

A part that fails for a system is a result, and it is recorded with the system. The plan of the search, with the
energy scales, the pieces of L-functions as candidate elements and the mass gap of a gauge field, is in
[docs/SEARCH.md](docs/SEARCH.md).

## How a System Is Processed

| Stage | What happens |
|---|---|
| 1. Cells | The lattice is taken as vertices, edges, faces and volumes, from a dataset where one exists. |
| 2. Equation | The field and the operator are placed on the cells. Step factors turn this into one whole-number equation with a parameter: energy, mass or temperature. |
| 3. Family | The equation is studied along the parameter, and the values where it degenerates are found. |
| 4. Counting (Frobenius) | Solutions are counted modulo p. Each prime gives a fixed set of numbers. |
| 5. Identify | The numbers are looked up in the LMFDB. An L-function that is not there is recorded as new. |
| 6. Read | Values of the L-function are compared with direct sums on the mesh. |

The knowledge base in [kb](kb/) holds 114 systems that went through all six stages: 4 Ising magnets, 63 electron
systems and 47 screened charges, all on plane nets. They carry 128 different L-functions with a label. The
results in 3D, 4D and 5D come from separate scripts and from the mining folders, and they are not entries yet.

## Vocabulary

| Term | Meaning |
|---|---|
| step factor | the number X by which a wave is multiplied for one step along a direction of the mesh; the equation contains u = X + 1/X |
| equation of a system | for a free field on a mesh of n directions, u₁ + … + uₙ = M with M = 2n + m², where m is the mass |
| numbers per prime | counting the solutions modulo p, p², p³, … gives a fixed set of numbers for each prime; a_p is their sum |
| L-function | the product over all primes built from those numbers; a label such as 15.a or 6.4.a.a names its entry in the LMFDB |
| bad primes, conductor | the primes at which the equation degenerates modulo p, and one whole number built from them |
| family, special value | the equation with its parameter, and a value of the parameter where the equation degenerates |
| card | one piece of an L-function that does not split further, with its count, size, bad primes and group |

## Next Targets

1. The formula for F0 is to be proved. It is one case of a rule that holds for five related integrals: at the
   massless point the rate of change of each integral is −1/24 of the integral plus an elementary number.
2. The mesh of 7 directions is the first test of the table as a predictor. The rules give its row before it is
   counted: 7 numbers per prime of size p³, and special values ±2, ±6, ±10 and ±14.
3. The mass gap of a gauge field has a statement in these terms, and three steps toward it are listed in
   [docs/SEARCH.md](docs/SEARCH.md).
4. The constants of lattice field theory with quarks are the next candidates for closed forms. They are tabulated
   as decimals, as Z0, Z1 and F0 were.
5. The six stages are to be extended from two step factors to four, which brings QED, the electroweak theory and
   the strong force into the knowledge base.
6. The nets are to be matched to materials. JARVIS-WTB and the OPTIMADE providers hold hopping models and
   structures for them.
7. The ordinary periodic table is to get a counted row, which calibrates the new table against the known one.

## Where Things Are

| Folder | Contents |
|---|---|
| [kb](kb/) | the knowledge base: systems by physics area ([INDEX.md](kb/INDEX.md)) and by L-function ([LFUNCTIONS.md](kb/LFUNCTIONS.md)), and the counting techniques ([COUNTING.md](kb/COUNTING.md)) |
| [route](route/) | the code for the six stages, which writes the knowledge base |
| [mining](mining/) | one folder for each agent and model, and the list of pieces found so far ([CARDS.md](mining/CARDS.md)) |
| [experiments/mesh_lfunction](experiments/mesh_lfunction/) | scripts ([index](experiments/mesh_lfunction/INDEX.md)), measured results ([NOTES.md](experiments/mesh_lfunction/NOTES.md)), and what was tried and failed ([TRIED.md](experiments/mesh_lfunction/TRIED.md)) |
| [docs](docs/) | the plan of the search ([SEARCH.md](docs/SEARCH.md)), the detailed tables ([RESULTS.md](docs/RESULTS.md)), and the article [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf) with an [interactive picture](docs/lfunction/waves.html) |
| [archive](archive/) | earlier work: hardware from algebras, whole-number rotors, a learning-cell chip, and two [earlier threads](archive/docs/lfunction_threads.md) of the L-function work |

```sh
pip install -r requirements.txt       # numpy, scipy, mpmath, sympy, cypari, psycopg2-binary
python3 -m route fetch                # download the RCSR files into data/rcsr (not kept in git)
python3 -m route build                # run every system through the six stages and rewrite kb/ (about 3 minutes)
python3 -m route check                # rebuild in a scratch folder and report every entry that differs
```

## Citation and Licence

The article is [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf), DOI
[10.5281/zenodo.24902116](https://doi.org/10.5281/zenodo.24902116). It describes the method. The citation is in [CITATION.cff](CITATION.cff).
The licence is MIT, in [LICENSE](LICENSE).
