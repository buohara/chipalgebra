# lfunctions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902116.svg)](https://doi.org/10.5281/zenodo.24902116)

This repository studies the L-functions of physical systems. A system is placed on a mesh, on which its equation
has integer coefficients. The solutions of the equation are counted modulo each prime, and the counts determine an
L-function. Physical quantities of the system are then compared with values of that L-function. The principal
conjecture is that these L-functions form a table that classifies physical systems, as the periodic table
classifies the elements. The purpose is to find and classify the L-functions of physical systems in support of
materials research.

The work is numerical. Each identity is reported with the number of digits to which it was verified, and each
rule is reported with the number of cases on which it was tested.

## Background

A statistical model has a partition function, which is the sum over its states of e^(−energy/temperature). The
model changes phase where that function diverges or vanishes. For some model systems the partition function is a
zeta function or an L-function, and s is the inverse temperature.

| System | Partition Function | Phase Change |
|---|---|---|
| The states are the positive integers n, with energy log n (Bost and Connes). | ζ(s) | at s = 1 |
| A chain of spins has energies taken from the integers (Knauf). | ζ(s − 1)/ζ(s) | at s = 2 |

The free energies of several planar models (dimers, spanning trees, the Ising magnet at certain temperatures) are
values of L-functions. Kapustin and Witten derived the geometric form of the Langlands programme from a
four-dimensional gauge theory. Ben-Zvi, Sakellaridis and Venkatesh extend that picture to number theory, where
L-functions are treated as partition functions. This work takes that picture as its guide. A literature search on
18 December 2026 found no prior use of L-functions for the classification of materials or their phases.

In this work the transitions of a system occur along the parameter of its equation, which is an energy, a mass or
a temperature. The values of the L-function at integers s give physical constants of the system.

## Example

The example is an electron on the square net. A wave acquires the factor X for each step in the first direction
and the factor Y for each step in the second, and its energy is E = X + 1/X + Y + 1/Y. At energy 5 the equation of
the system is

```
X + 1/X + Y + 1/Y = 5
```

| Stage | At Energy 5 |
|---|---|
| Count modulo a prime | Modulo 7 the values of X + 1/X for X = 1, …, 6 are 2, 6, 1, 6, 1, 5. Two of these values sum to 5 only as 6 + 6, which occurs for 4 pairs (X, Y). |
| Number at each prime | The equation defines a curve of genus one, and its count modulo a good prime p is p − 3 − a_p. Hence a_7 = 0. The count is 12 modulo 11 and modulo 13, which gives a_11 = −4 and a_13 = −2. |
| L-function | The numbers a_p are those of the L-function with the label 15.a in the LMFDB, the public database of L-functions. |
| Physical value | The average of 1/(5 − X − 1/X − Y − 1/Y) over all waves with \|X\| = \|Y\| = 1 is 0.254049840024. It is the response of the net at the point where it is driven, and it equals a period of the curve divided by 2π. |
| Conductor | The equation degenerates at E = −4, 0 and 4, which are the edges and the middle of the band. The distances from 5 are 9, 5 and 1. Their prime factors are 3 and 5, and the conductor of the L-function is 15. |

The same L-function occurs for a screened charge on the square net, and for the electron in a magnetic field of
half a unit of flux per face at E = ±3.

## Conjectures

The principal conjecture is that the L-functions of physical systems form a table that classifies those systems,
as the periodic table classifies the elements and the standard model classifies the particles, and that the phase
diagram of each system is determined by its L-functions. The motivation is that all three are tables of
representations. The periodic table orders the elements by the representations of the rotation group, which are
the shells. The standard model orders the particles by the representations of its gauge groups. An L-function is
likewise attached to a representation.

The known tables describe ordinary matter. The conjecture extends the same format to plasmas, nuclear matter, the
electroweak and strong fields, gravity, and model theories on a five-dimensional mesh. The aim is to identify
structures in those regimes that the known tables do not contain.

The table is ordered by the geometry of a system and by its group. The dimension of the mesh determines the number
of numbers that each prime contributes, and their size. The parity of the dimension determines the type of the
group and whether a zero at the centre can occur. The special values of the parameter are the points at which
every step factor equals 1 or −1. A group together with one of its representations determines an equation: the
trace of an element of SU(2) is the step X + 1/X of the meshes used here, and the corresponding trace for SU(3)
gives the triangular net. The energy scales of physics indicate where systems are sought, and they are not an axis
of the table. A scale is a label for the reading of a system: the equation of the square net describes an electron
at room temperature and a screened charge in a plasma.

An entry of the table is a family, which is an equation together with its parameter. The L-function at a single
value of the parameter depends on the arithmetic of that value. The square net has conductor 15 at energy 5 and
conductor 450,590,150,010 at energy 5.001, and the physics is the same at both.

The principal conjecture is divided into eight parts, which are tested separately.

| Conjecture | Statement | Status |
|---|---|---|
| Degree | The number of numbers per prime is determined by the geometry. For a free field it equals the dimension of the mesh. | Confirmed for 2 to 5 directions in 144 of 144 cases, and for 7 directions in 87 of 87 cases. |
| Transitions | A transition of a system is a value of the parameter at which its equation degenerates. | Confirmed for band edges, saddle energies, touching bands and the Ising critical temperatures, all of which were known beforehand. |
| Conductor | The primes of the conductor are the primes at which the parameter meets a transition. | Confirmed for 225 of 240 planar curves, 94 of 94 cases in 3D and 38 of 38 cases in 4D. |
| Fingerprint | Two systems with the same L-function share their exact quantities up to rational factors, and a duality appears as an equality of L-functions. | Confirmed in 15 cases. |
| Values | The values and derivatives of the L-function at integers s are physical quantities of the system. | Confirmed in the plane at integer parameters and for the constants of the 4D mesh. It fails at fractional parameters. |
| Rank | A zero at the centre corresponds to exact waves with rational step factors. | Confirmed on curved meshes, in 33 of 33 cases. |
| Group | The group of the L-function is the symmetry group of the system, and for a gauge field the gauge group appears in it. | Open. The group is orthogonal for an odd number of directions and symplectic for an even number. |
| Prediction | A row of the table predicts a transition or a property that had not been computed or measured. | Confirmed for a property in one test. The row of the mesh of 7 directions was written from the meshes of 2 to 5 directions and then counted, and it holds in 143 of 143 cases. No transition has been predicted. |

A part that fails for a system is recorded as a result for that system.

## Results

| Result | Evidence |
|---|---|
| Three constants enter every first-order calculation for a massless field on the 4D mesh, and the literature tabulates them as decimals. All three are determined by one L-function, 6.4.a.a. Z0 = 3 L(2)/π². F0 = γ + 4 ln 2 + (2π²/3) Z0. Z1 is related to L(1), L(2) and one further number by a single product relation. | Each identity holds to 70 digits. The literature lists F0 as an independent constant, and three literature searches found no formula for it. The formula reduces the three constants to two. |
| The growth rate of the number of spanning trees of the 4D mesh equals 12 L′(6.4.a.a, 0) + (14/3) ζ(3)/π² = 1.99970764… | 60 digits |
| A free field on a mesh of n directions contributes n numbers per prime, each of size p^((n−1)/2). | For n = 2, 3, 4, 5: 74 of 74, 48 of 48, 16 of 16 and 6 of 6 cases. A case is one prime and one mass. |
| The row of the mesh of 7 directions was predicted from the meshes of 2 to 5 directions and then counted. Each prime contributes seven numbers of size p³, and six at the special values ±2, ±6, ±10 and ±14. One of the seven is ±p³, with the sign given by a stated rule. The seven are the numbers of a rotation in 7 directions, and the 8 numbers of its rotor lie behind them. | 87 of 87 cases off the special values and 56 of 56 on them, at the primes 11 to 31. The sign holds in 87 of 87 cases and the rule for the rotor numbers in 82 of 82. The counts are exact, over fields of up to 893,871,739 elements. |
| The bad primes of an L-function are the primes that divide the distance from the parameter to a special value. | 108 of 108 curves of the two shared planar families, 117 of 132 curves that belong to a single net, 94 of 94 cases in 3D and 38 of 38 cases in 4D |
| At the massless point M = 2n the L-function has fewer numbers per prime, and its bad primes are exactly the primes up to n. | 5 of 5 cases: n = 3, 4, 5, 6, 8 |
| In the plane, the density of states and the response at the origin are rational multiples of a period of the curve, and the free energy is a rational multiple of L′(0). | 17 of 17, 79 of 79 and 54 of 54 curves. The rule for the free energy fails at all 25 fractional parameters, and all three rules fail for the 15 curves that belong to a single net. |
| A single L-function occurs in several systems. | 15 L-functions occur in more than one area of physics. The triangular and honeycomb Ising magnets at dual temperatures have equal L-functions. |
| A zero of the L-function at the centre of its strip corresponds to exact waves with rational step factors. | On curved meshes: 33 of 33 cases with a zero, and 0 of 44 cases without |
| A pair of particles on a mesh of n directions is a free field on 2n directions. For n = 4 its L-function decomposes into pieces with multiplicities 1, 7, 20, 28 and 14. | 1240 of 1240 counts |
| On a curved mesh, a level that lies in a number field of degree d contributes 2d numbers per prime. | 178 of 178 counts for d = 1 and 2, and 27 of 27 counts for d = 3 |

The last three rows are results of the agent runs recorded in [mining](mining/). Six independent checks of these
results were made, and all six agreed. The pieces of L-functions found to date are listed in
[mining/CARDS.md](mining/CARDS.md). There are 663 pieces, of which 233 have a label in the LMFDB and 34 occur in
readings at more than one energy scale. The detailed tables are in [docs/RESULTS.md](docs/RESULTS.md). The dated
record of every measurement is in [NOTES.md](experiments/mesh_lfunction/NOTES.md), and the approaches that failed
are in [TRIED.md](experiments/mesh_lfunction/TRIED.md).

## Exploration Directions

1. The formula for F0 requires a proof. It is one instance of a rule satisfied by five related integrals: at the
   massless point, the derivative of each integral with respect to the parameter M equals −1/24 of the integral
   plus an elementary number.
2. The mesh of 9 directions is the next test of the table as a predictor. Its row is written in
   [NOTES.md](experiments/mesh_lfunction/NOTES.md) in advance of any count: nine numbers per prime of size p⁴, the
   special values ±2 to ±18, the sign of the real number, and sixteen rotor numbers.
3. The mass gap of a gauge field admits a statement in these terms. Three steps toward it are listed in
   [docs/SEARCH.md](docs/SEARCH.md).
4. The constants of lattice field theory with quarks are candidates for closed forms of the same kind, since the
   literature likewise tabulates them as decimals.
5. An extension of the method from two step factors to four would admit QED, the electroweak theory and the strong
   force to the knowledge base.
6. The nets remain to be matched to materials. JARVIS-WTB and the OPTIMADE providers supply hopping models and
   structures for this purpose.
7. A counted row for the ordinary periodic table would calibrate the new table against the known one.

The full plan of the search is in [docs/SEARCH.md](docs/SEARCH.md).

## Method

| Stage | Description |
|---|---|
| 1. Cells | The lattice is represented by its vertices, edges, faces and volumes, taken from a dataset where one exists. |
| 2. Equation | The field and the operator are placed on the cells. Step factors reduce the problem to a single equation with integer coefficients and one parameter: an energy, a mass or a temperature. |
| 3. Family | The equation is studied as a function of the parameter, and the values at which it degenerates are determined. |
| 4. Counting (Frobenius) | The solutions are counted modulo p. Each prime contributes a fixed set of numbers. |
| 5. Identification | The numbers are compared with the LMFDB. An L-function that is absent from the database is recorded as new. |
| 6. Reading | Values of the L-function are compared with direct sums on the mesh. |

The knowledge base in [kb](kb/) contains 114 systems that have passed through all six stages: 4 Ising magnets, 63
electron systems and 47 screened charges, all on planar nets. They carry 128 distinct L-functions with a label in
the LMFDB. The results in 3D, 4D and 5D were obtained with separate scripts and with the agent runs in
[mining](mining/).

## Terminology

| Term | Meaning |
|---|---|
| Step factor | The number X by which a wave is multiplied for one step along a direction of the mesh. The equation contains u = X + 1/X. |
| Equation of a system | For a free field on a mesh of n directions, u₁ + … + uₙ = M with M = 2n + m², where m is the mass. |
| Numbers per prime | The counts of solutions modulo p, p², p³, … determine a fixed set of numbers for each prime, and a_p is their sum. |
| L-function | The product over all primes formed from those numbers. A label such as 15.a or 6.4.a.a identifies its entry in the LMFDB. |
| Bad primes, conductor | The primes at which the equation degenerates modulo p, and the integer formed from them. |
| Family, special value | The equation together with its parameter, and a value of the parameter at which the equation degenerates. |
| Card | One piece of an L-function that does not decompose further, recorded with its count, size, bad primes and group. |

## Repository Layout

| Folder | Contents |
|---|---|
| [kb](kb/) | The knowledge base: systems by area of physics ([INDEX.md](kb/INDEX.md)) and by L-function ([LFUNCTIONS.md](kb/LFUNCTIONS.md)), and the counting techniques ([COUNTING.md](kb/COUNTING.md)). |
| [route](route/) | The code for the six stages, which writes the knowledge base. |
| [mining](mining/) | One folder for each agent run, and the list of pieces found to date ([CARDS.md](mining/CARDS.md)). |
| [experiments/mesh_lfunction](experiments/mesh_lfunction/) | Scripts ([index](experiments/mesh_lfunction/INDEX.md)), measured results ([NOTES.md](experiments/mesh_lfunction/NOTES.md)), and the approaches that failed ([TRIED.md](experiments/mesh_lfunction/TRIED.md)). |
| [docs](docs/) | The plan of the search ([SEARCH.md](docs/SEARCH.md)), the detailed tables ([RESULTS.md](docs/RESULTS.md)), and the article [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf) with an [interactive figure](docs/lfunction/waves.html). |
| [archive](archive/) | Earlier work: hardware from algebras, integer rotors, a learning-cell chip, and two [earlier threads](archive/docs/lfunction_threads.md) of the L-function work. |

```sh
pip install -r requirements.txt       # numpy, scipy, mpmath, sympy, cypari, psycopg2-binary, numba
python3 -m route fetch                # download the RCSR files into data/rcsr (not kept in git)
python3 -m route build                # run every system through the six stages and rewrite kb/ (about 3 minutes)
python3 -m route check                # rebuild in a scratch folder and report every entry that differs
```

## Citation and Licence

The article is [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf), DOI
[10.5281/zenodo.24902116](https://doi.org/10.5281/zenodo.24902116). It describes the method. The citation is in
[CITATION.cff](CITATION.cff). The licence is MIT, in [LICENSE](LICENSE).
