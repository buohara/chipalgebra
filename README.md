# lfunctions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902116.svg)](https://doi.org/10.5281/zenodo.24902116)

This repository studies L-functions as descriptions of physical systems. Zeta functions and L-functions are known
to be the partition functions of several model systems, and the phases of those systems are read from the
variable s. The goal of this project is to use numerical exploration of physical systems to find and classify
L-functions, in order to assist materials research. Earlier work on hardware from algebras, on whole-number rotors
and on a learning-cell chip is kept in [archive](archive/).

| Folder | Contents |
|---|---|
| [kb](kb/) | the knowledge base: systems by physics area ([INDEX.md](kb/INDEX.md)) and by L-function ([LFUNCTIONS.md](kb/LFUNCTIONS.md)), and the counting techniques ([COUNTING.md](kb/COUNTING.md)) |
| [route](route/) | the code that takes a system from its cells to its L-function and writes the knowledge base |
| [docs/lfunction](docs/lfunction/) | the article [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf) and working notes |
| [experiments/mesh_lfunction](experiments/mesh_lfunction/) | scripts ([index](experiments/mesh_lfunction/INDEX.md)), measured results ([NOTES.md](experiments/mesh_lfunction/NOTES.md)), and what was tried and failed ([TRIED.md](experiments/mesh_lfunction/TRIED.md)) |
| [archive](archive/) | earlier work: hardware from algebras, whole-number rotors, a learning-cell chip |

## L-Functions of Physical Systems

Article: [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf) · DOI [10.5281/zenodo.24902116](https://doi.org/10.5281/zenodo.24902116) · citation: [CITATION.cff](CITATION.cff) · scripts: [experiments/mesh_lfunction](experiments/mesh_lfunction/) ([index](experiments/mesh_lfunction/INDEX.md)) · interactive picture: [waves.html](docs/lfunction/waves.html) (opens in a browser)

**Background.** A statistical model has a partition function, which is the sum over its states of
e^(−energy/temperature). The model changes phase where that function blows up or vanishes. For some model systems
the partition function is a zeta function or an L-function, and s is the inverse temperature.

| System | Partition function | Phase change |
|---|---|---|
| states are the whole numbers n, with energy log n; equivalently a gas with one kind of particle for each prime (Bost and Connes) | ζ(s) | at s = 1 |
| a chain of spins with energies taken from whole numbers (Knauf) | ζ(s − 1)/ζ(s) | at s = 2 |

The free energies of several plane models (dimers, spanning trees, the Ising magnet at some temperatures) are
values of L-functions. Kapustin and Witten derived the geometric form of the Langlands programme from
electric-magnetic duality in a four-dimensional gauge theory. Ben-Zvi, Sakellaridis and Venkatesh carry that
picture over to number theory, where L-functions are treated as partition functions. That last step is
conjecture, and this project takes it as a working guide. A search on 18 December 2026 did not find L-functions
used to classify materials or their phases.

**The goal.** The goal of this project is to use numerical exploration of physical systems to find and classify
L-functions, in order to assist materials research. Systems are worked through one at a time. For each system the
L-function is found, and what each value of s reads is recorded. A value of s can read a phase boundary, a free
energy, a loop value or a family of exact solutions.

**The conjecture.** The project is guided by one conjecture. The L-functions of physical systems form a table
that does for physical systems what the periodic table does for the elements and what the standard model does for
the particles, and the phase diagram of each system is read from its L-functions.

The periodic table and the standard model are the tables that chemistry and materials research use today, and
they describe ordinary matter. The conjecture is also a question about what lies beyond them. The same table can
be extended to other regimes of matter and energy, which here are plasmas, nuclear matter, the electroweak and
strong fields, and invented theories on the 5D mesh. The question is whether it shows structures there that
neither known table contains, and whether those structures are useful for a general chemistry: one set of rules
for which structures form and which phases they have, in any regime.

The reason to expect such a table is that all three are tables of representations. The periodic table sorts the
elements by the representations of rotation symmetry, which are the shells. The standard model sorts the
particles by the representations of its gauge groups. An L-function belongs to a representation as well: its
degree is the dimension of the representation, and its group is the image.

A row of the table is one system. It holds the degree, the group, and a strip along the system's parameter that
shows the transitions and the L-function between them. The strip for the electron on the square net is the
following.

```
energy E:    1      2      3      4      5      6       7       10
           15.a   24.a   21.a   edge   15.a   120.b   231.a   840.d (rank 1)
           └── inside the band ──┘      └────── outside the band ──────┘
```

The entry of the table is the family, which is the equation with its parameter. The L-function at a single value
of the parameter depends on the arithmetic of that value. The square net has conductor 15 at energy 5 and
conductor 450,590,150,010 at energy 5.001, and the metal is the same at both. The degree, the size of the numbers,
the group and the transitions are the same along the whole family. The search therefore counts at about ten values
of the parameter for each model. A longer scan is run only to test a rule on many cases or to look for zeros at
the centre.

The conjecture has parts. Each part is measured, or seen once, or open.

| Part | Statement | State on 18 December 2026 |
|---|---|---|
| degree | The degree is how many numbers each prime gives. For the free field it is the dimension of the mesh. A cell with more vertices raises it, and gauge turns are expected to raise it. | Measured for the free field on meshes of 2 to 5 dimensions. A plane curve of genus g gives 2g numbers, so the nets with curves of genus 3 to 11 are expected to have degree 6 to 22. That is not counted yet. |
| transitions | A transition of the system is a value of the parameter where its equation degenerates. | Measured for band edges, saddle energies, touching bands and the Ising critical temperatures. All of these were known before. |
| conductor | The primes of the conductor are the primes at which the parameter meets a transition. | Measured at all 108 curves of the two shared families, and at 117 of the 132 curves that belong to one net. |
| fingerprint | Two systems with the same L-function share their exact quantities up to simple fractions, and a duality appears as equal L-functions. | Measured: 15 L-functions occur in more than one area, and the dual temperatures of the triangular and honeycomb Ising magnets carry equal L-functions. |
| values | The values at s = 1 and s = 2 are the density of states, the Green function and the free energy. | Measured in the two shared families. The free energy fails at fractional parameters, and all three fail for the 15 curves that belong to one net. |
| rank | A zero at s = 1 goes with exact waves whose step factors are fractions. | Seen for the plane with mass. |
| group | The group of the L-function is the symmetry of the system, and in 4D the gauge group appears in it. | Open. The first test is the count for a field in an SU(2) background. |
| prediction | A row predicts a transition or a property that had not been computed or measured. | Not done. This is the test of the conjecture. |

The conductor part can be checked by hand. The electron on the square net has transitions at E = −4, 0 and 4. At
E = 5 the distances to them are 9, 5 and 1. The primes in those distances are 3 and 5, and the conductor is 15.

A part that fails for some system is a result, and it is recorded with the system.

**The table so far.** The rows are ordered by the dimension of the mesh and then by degree, which together play
the part of the period. Within a row the systems are grouped by the family of their equation. A cell marked open
has not been measured. Six agents mined the 3D crystals, the free and gauge fields in 4D and the 5D mesh on
18 December 2026. Their findings are in [mining](mining/) and are not yet folded into this table or into the
parts above.

| Mesh | Degree | Family | Systems | Transitions | Group |
|---|---|---|---|---|---|
| plane | 2 | square: X + 1/X + Y + 1/Y = t | electron on the square and Lieb nets and on the square net in a magnetic field; screened charge on the square and Lieb nets; Ising magnet on the square and Lieb nets | t = −4, 0, 4 | SU(2) at all 38 curves |
| plane | 2 | triangular: X + 1/X + Y + 1/Y + XY + 1/(XY) = t | electron on the triangular, honeycomb (graphene) and kagome nets and on four RCSR nets; screened charge on five nets; Ising magnet on the triangular and honeycomb nets | t = −3, −2, 6 | SU(2) at 68 curves; a smaller group, from extra symmetry, at t = 0 and t = −6 |
| plane | 2 | 15 curves of genus 1, each from one net | electron and screened charge on nine RCSR nets | different for each net | SU(2) at 129 curves; the smaller group at 3 |
| plane | 6 to 22, expected from the genus | 78 curves of genus 3 to 11, each from one net | electron and screened charge on RCSR nets | open | open |
| 3D | 3 | free field: u₁ + u₂ + u₃ = M | simple cubic net | M = ±6, ±2 | open |
| spacetime | 4 | free field: u₁ + u₂ + u₃ + u₄ = M | photon, W, Z and Higgs about the vacuum | M = 0, ±4, ±8 | open |
| spacetime | open | fields with U(1), SU(2) and SU(3) turns on edges | QED, electroweak, strong | open | open |
| 5D mesh of the conformal algebra | 5 | free field: u₁ + … + u₅ = M | made-up theories | M = ±10, ±6, ±2 | open |

The strip of each plane system, with the L-function between its transitions, is in [kb/INDEX.md](kb/INDEX.md).

**The search for elements.** This section says how the table is to be searched for and built. It is a starting
point and not a set of rules. A better way to attach an L-function to a model, a better card or a better ordering
replaces what is written here.

The aim, in the user's words (18 December 2026): "let's find L-functions for physical systems (I'm especially
thinking nuclear in 4D, possibly 5D CGA), try to identify new 'elements'. I'm guessing symmetry breaking by energy
level splits regions. The normal periodic table is room temperature standard QM. Maybe really cold is like another
region for superconductors with a different periodic table. Then really high energies get into exotic things like
plasmas and gravity."

The task, in the user's words (18 December 2026): "find L function and s patterns with the toolbox of Frobenius,
Galois, characteristic equations, differential operator stencils from GA/GC, etc. along the energy ladder. Take a
crack at gravity, 5D CGA if they want."

The objective, in the user's words (18 December 2026): "the idea is to use system symmetries and the
Langlands/Galois/Frobenius etc toolbox to discover a generalized periodic table." An agent names the symmetry
group of its system and labels each piece of an L-function by how it transforms under that group. A piece with no
counterpart among the pieces already found is a candidate new element.

The tools below are called the L-function toolbox. Agents use any of it, and they are free to go outside it.

| Tool | What it does here |
|---|---|
| stencils of differential operators, from geometric algebra and geometric calculus | They place the field and the operator on the cells of the mesh and give the model's whole-number equation. |
| Langlands | It matches an L-function that comes from counting with one that comes from a function with many symmetries, such as a modular form. A label such as 6.4.a.a names such a function. |
| Frobenius | The solutions are counted modulo p and over larger fields. The counts give the numbers at each prime. |
| characteristic equations | Each prime has one equation whose roots are its numbers. Its degree, its sizes and its bad primes go on the card. |
| Galois groups | They give the symmetry of the solutions: how an L-function splits into pieces, and the group of each piece. |
| counting techniques | [kb/COUNTING.md](kb/COUNTING.md) lists the ways to count without plain enumeration. |
| the LMFDB | It is the catalogue against which every piece is looked up. |
| direct sums on the mesh | They give the physical quantities that are compared with the values at whole-number s. |

A pattern in s is a regularity in how these L-functions behave along s as the rung changes: the values at whole
numbers, the zeros at the centre, the sign of the mirror symmetry, and where the strip lies.

Gravity and theories on the 5D mesh of the conformal algebra are open to any agent that wants to try them. No
setup is prescribed for either.

*Building blocks.* An L-function is a sum over levels n, and it is also a product with one factor for each prime.
Hydrogen is the plainest case. Shell n holds 2n² electrons, which gives 2, 8, 18, 32, and the series of these
numbers is

```
2/1^s + 8/2^s + 18/3^s + 32/4^s + …  =  2 ζ(s − 2)  =  2 × product over primes of 1/(1 − p²/p^s)
```

Shell 6 has 36 orbitals, which is the product of the 4 and the 9 of shells 2 and 3. Inside one L-function the
primes are the building blocks, and a level that is a product of primes is built from them.

Between L-functions there is a second kind of building block. The L-function of a system splits into pieces that
do not split further, and the same pieces recur in different systems. These pieces are the candidate elements of
the table, and a system is a compound with a formula. The photon on the 4D mesh is one copy of a modular form
(6.4.a.a), three copies of an elliptic curve (24.a) and plain powers of p. The formula was checked at p = 5, 7, 11
and 13.

```
count modulo p = p³ − 4p² + 3p − 7 − a_p(form) − 3p a_p(curve)
p = 7:           343 − 196 + 21 − 7 + 16 − 0 = 177
```

The curve 24.a also occurs in the electron on the square net at E = 2.

*The variable s.* The level n enters with the weight n^(−s), so s works as an inverse temperature for the levels.
It is not the temperature of the model, which is the parameter along the strip of each row. The last column is
measured on the square net at E = 5.

| s | What happens | True value, and the product over the primes below 10 |
|---|---|---|
| large | Only the lowest levels count, and each prime's factor stands alone. This is the cold side. | s = 3: 0.8381 and 0.8407 |
| the edge of the strip | The number of levels grows as fast as their weight falls. | s = 1.5: 0.5229 and 0.5629 |
| the critical strip | The value exists only for all primes together. The zeros and the mirror symmetry of s live here. | s = 1: 0.3502 and 0.4102; the primes below 1000 give 0.2980 and the product does not settle |

*Three ways to attach an L-function to a model.*

| Way | What supplies the numbers | When it works |
|---|---|---|
| by states | the number of states at level n | when the level counts multiply |
| by equation | the solutions of the model's whole-number equation modulo each prime | when the model reduces to such an equation; this is the route of the knowledge base |
| by value | an exact quantity recognised as the L-function at a whole number | as a check that ties the other two to something measured |

A particle on a square with periodic edges shows the first way. Its levels are E = m² + n². Level 5 has 8 states,
level 13 has 8, and level 65 = 5 × 13 has 16. Levels 3, 7 and 21 have none. Divided by 4 the counts multiply, and
the series of counts is 4 ζ(s) L(s), where L gives +1 to primes of the form 4k + 1 and −1 to primes of the form
4k + 3. In suitable units the partition function at temperature T and at 1/T differ by the factor T, and that is
the mirror symmetry of this L-function. The second way meets the first here: the circle x² + y² = 1 has p − 1 or
p + 1 points modulo p by the same rule on primes.

*The energy ladder.* Physics already has a table on several rungs of the energy scale. The guess is that these
tables are instances of one format, that the dividers between rungs are places where a symmetry breaks or a
binding gives way, and that the same format finds elements on the rungs that have no table.

| Rung | Elements | The table physics has | Its labels |
|---|---|---|---|
| very cold | pairs and collective excitations: superconductors, superfluids, quantum Hall states | ten symmetry classes of electron phases, with a pattern that repeats in the dimension; Hall states labelled by fractions | which symmetries survive, the dimension, a fraction |
| room temperature | atoms | the periodic table, with shells of 2, 8, 18, 32 | n, l, m and spin |
| hot | ions and free electrons: plasmas | none | |
| nuclear | nuclei | the chart of nuclei, with closed shells at 2, 8, 20, 28, 50, 82, 126 | shell, spin, isospin |
| hadronic | protons, neutrons, mesons | families of 8 and 10, which predicted a missing particle | representations of SU(3) |
| electroweak | quarks, leptons, W, Z, Higgs | the standard model | representations of the gauge groups |
| beyond | unknown; gravity | none | |

Two rungs can be written in the format by hand. The atom gives 2 ζ(s − 2). The simplest nuclear shell model, a
particle in an oscillator well, has shells of 2, 6, 12, 20 states. That is n(n + 1) = n² + n, so its series is
ζ(s − 2) + ζ(s − 1), and the two rungs share the piece ζ(s − 2). The filled shells give the closed-shell numbers
2, 8, 20. Real nuclei continue with 28, 50, 82, 126 because spin and orbit are coupled, and that is not in this
simple series.

*The method.* It is the method by which the periodic table was found.

| Step | What is done |
|---|---|
| 1. Calibrate | The tables that physics already has are written in the format, as the atom and the oscillator are above. |
| 2. Collect | Systems are run on every rung of the ladder with the L-function toolbox. Nuclear physics on the 4D mesh comes first, and gravity and the 5D mesh are open to agents that want them. |
| 3. Split | Each L-function is broken into pieces that do not break further. |
| 4. Card | Each piece gets a card with a few numbers on it. |
| 5. Sort | The cards are laid out in different orders until a repeat or a regular step shows. |
| 6. Predict | A gap in the layout names an element not yet seen, and a system that contains it is searched for. |
| 7. Combine | Each system is written as a formula in the elements, and the rules of combination are read from systems built out of others. |

The card holds the following. The roles in the last column are guesses.

| On the card | Plain meaning | Role |
|---|---|---|
| size | how large its numbers are at each prime | the row |
| count | how many numbers each prime gives | the place in the row |
| bad primes | the primes where it misbehaves | where it can occur |
| symmetry label | how it transforms under the symmetry of the system | how many times it enters a compound |
| centre | whether it has a zero at the centre of the strip, and its sign | its character in the collective regime |
| rung and way | the rung of the ladder it was found on, and how it was attached | what changes across a divider |

The LMFDB is a catalogue of possible elements, sorted by the same numbers. The search runs from systems to the
catalogue and from the catalogue to systems.

**The cards so far (18 December 2026).** [mining/CARDS.md](mining/CARDS.md) holds one card for every piece
found so far. It is written by `mining/cards.py` from the knowledge base and from the rows of the six mining
folders, and the mining rows are not yet reviewed. The deck has 416 cards. 171 have a label in the LMFDB and 245 do
not.

A card is a list of numbers over the primes, and a system is a place where the list occurs. The smallest case can
be checked by hand. The equation x² = −1 has 1 + χ(p) solutions modulo p, where χ(p) is +1 when p leaves
remainder 1 on division by 4 and −1 when it leaves 3. The circle x² + y² = 1 has p − χ(p) solutions. Both counts
contain the one list χ, so the card of χ names both equations. In the same way the card 24.a occurs once in the
electron on the square net at energy 2, where the count is p − 3 − a, and three times in the photon on the 4D
mesh, where the count is p³ − 4p² + 3p − 7 − b − 3p·a with b the number of the card 6.4.a.a (4 of 4 primes for
each formula).

The layout by size and count has these filled boxes. Each entry is the number of cards.

| Size | 2 numbers | 3 | 4 | 5 | 6 | 10 | 12 |
|---|---|---|---|---|---|---|---|
| √p (plane nets) | 223 | | 6 | | 2 | | |
| p (3D crystals) | 4 | 94 | | | | | |
| p^(3/2) (4D fields) | 4 | | 51 | | 2 | 3 | 1 |
| p² (5D field) | | | 3 | 13 | | | |

The conductor of a card is one whole number built from its bad primes, each raised to a power that says how
badly the card misbehaves there. For χ it is 4, because the list repeats with period 4. For 24.a it is
24 = 2³ × 3, and for 15.a it is 15 = 3 × 5. It is the first number of a label, and the catalogue is sorted by it.
It measures how heavy a card is.

Four regularities were measured on the deck.

| Regularity | Measured |
|---|---|
| Light cards are common. | A two-number card with conductor below 100 occurs in 2.78 systems on average (23 cards). The average is 1.54 between 100 and 1000 (35 cards), 1.25 between 1000 and 10000 (48 cards), and 1.00 above 500000 (56 cards). |
| Only the smallest cards are shared between rungs. | 20 of the 223 two-number cards of size √p are on more than one rung, and 0 of the 193 other cards. Eight of the 20 link a crystal to a 4D system. A 4D system contains plane cards because its equation restricted to two directions is a plane equation. |
| About half of the cards have a zero at the centre, on both rungs where the centre is recorded. | 83 of 169 plane curves and 21 of 49 free 4D fields. The centre is not recorded for the 94 cards of the 3D crystals or the 13 of the 5D field. |
| The primes 3 and 5 are bad on every card of the 4D and 5D free fields. | 49 of 49 and 13 of 13. The bad primes divide M(M² − 16)(M² − 64), and the five factors M, M ± 4, M ± 8 cover every remainder modulo 3 and modulo 5. The 5D factors M ± 2, M ± 6, M ± 10 do the same. |

The deck points to five directions for the search.

1. The catalogue has 92 curves with conductor below 100, and the deck holds 23 of them. The 69 without a system
   include 11.a, the lightest of all, and 37.a, the lightest with a zero at the centre. Each is a gap in the sense
   of Mendeleev: a card that exists and has no system yet. The cards in the deck come from nets built on squares,
   triangles and hexagons. A guess is that nets with faces of five or seven sides hold some of the missing ones.
2. A whole-number mass on the hypercubic mesh never gives a card that is good at 3 and at 5. Masses that are
   fractions, and meshes with other steps, reach the rest of the catalogue.
3. The empty boxes of the layout name systems to count: plane nets whose curves have genus three or more (six or
   more numbers of size √p), 3D nets with larger cells (four or more numbers of size p), and the electron with
   flux in both planes (16 numbers expected).
4. The centre is still to be found for the cards of the 3D crystals and of the 5D field.
5. No large card has been seen in two different 4D theories. The pieces of the SU(2) and SU(3) backgrounds were
   counted at few masses, and comparing them with the free field along the mass is the first test of a shared
   ingredient between forces.

**Two directions (19 December 2026).** The round of 18 December and the deck led to two ideas. The measured numbers
for both are in [NOTES.md](experiments/mesh_lfunction/NOTES.md), in the sections dated 19 December.

*Closed forms for the lattice constants.* Every first-order correction for a massless field on the 4D mesh is a
combination of three averages over the four angles of a wave. Here k_i² = 2 − u_i, and k² is their sum.

```
Z0 = ⟨ 1/k² ⟩                                      = 0.154933…
Z1 = ¼ ⟨ k1² k2² / k² ⟩                            = 0.107781…
⟨ 1/(k² + m²)² ⟩ = (−ln m² − γ + F0) / 16π²        F0 = 4.369225…   as m → 0
```

Papers quote the three as decimals. The first is a value of a card: Z0 = 3 L(6.4.a.a, 2)/π², to 46 digits. Z1 and
F0 matched no combination of the values of that card inside its strip, in 9 searches. Z1 is made of averages of
a logarithm, 12 Z1 = 1 − 2⟨ln k²⟩ + ¼⟨k² ln k²⟩. The first of these averages is now a closed form, found to
60 digits: ⟨ln k²⟩ = 12 L'(6.4.a.a, 0) + (14/3) ζ(3)/π², where L' is the slope of the card at s = 0. It is the growth
rate of the number of spanning trees of the 4D mesh. The second average, Z1 and F0 matched nothing in 4 further
searches each ([lattice_constants.py](experiments/mesh_lfunction/lattice_constants.py),
[lattice_slopes.py](experiments/mesh_lfunction/lattice_slopes.py)).

A later test the same day settled both, to 70 digits ([partner_test.py](experiments/mesh_lfunction/partner_test.py)).
The earlier searches for F0 had left Euler's constant γ out of their lists, and the definition of F0 carries it.

```
F0 = γ + 4 ln 2 + (2π²/3) Z0 = γ + 4 ln 2 + 2 L(6.4.a.a, 2)
P1 (12 Z1 − 3 + 4/π²) − Z0 (1536 P1″ − 16 P1 − 4) = −1/π²
```

F0 is therefore not independent of Z0, and the three constants reduce to two. In the second line P1 is the twin of
Z0, which is the same integral with one direction taken along the decaying solution, and P1″ is its second rate of
change in M. The twin is the other value of the card, P1 = (5/4) L(6.4.a.a, 1). Z1 is a partner number of the card,
in the sense in which the integral E is the partner of the period K on a curve: it has no closed form alone, and
one product relation fixes it from L(1), L(2), π and one new number. These are numerical identities and not proofs.
The formula for F0 was not found in three searches of the literature.

*The mass gap in the language of the cards.* The equation of a field on the mesh of n directions is
u₁ + … + uₙ = M with M = 2n + m². The table states the mass gap of a gauge field in these terms. The last row but
one is a guess, and the rest is measured or done by hand.

| Statement | In the language of the cards | State |
|---|---|---|
| The field is massless. | M = 2n. The constant wave, with every step factor equal to 1, solves the equation, and the card has lost numbers. | measured for n = 3, 4, 5, 6, 8 |
| A step is a trace. | An element of SU(2) with eigenvalues X and 1/X has trace u = X + 1/X. For SU(3), tr U + tr U⁻¹ is the equation of the triangular net. | by hand |
| The special values are the special elements. | The triangular family has the special values 6, −3 and −2. They are the values at U = 1, at the two other elements of the centre, and at the three elements with eigenvalues 1, −1, −1. | by hand |
| m = 0 needs a continuous family of elements that commute with all others. | The constant wave changes a face by g₁g₂g₁⁻¹g₂⁻¹. On the circle every element commutes with every other. In SU(3) only three isolated elements do. | by hand |
| Nothing holds a gauge field of SU(2) or SU(3) at M = 2n. | A card that has lost numbers needs a symmetry that keeps M at the special value. | a guess, not tested |
| A gap survives refinement for one copy of the group. | The first level of a circle of N points falls to 0 as N grows. The first level of the mesh with group PSL(2, Z/N) stays above 0.16 at 12 of 12 values of N up to 53. | measured ([group_gap.py](experiments/mesh_lfunction/group_gap.py)); a lower bound for every N is a known theorem, whose proof uses the size 2√p of a card |

The frame for this search is a table whose rows are groups. Each pair of a group and a representation gives a
stencil, which is the trace of the representation written in the eigenvalues, and with it a net and a family of
cards. SU(2) gives the mesh of this project and SU(3) gives the triangular net. Three steps are open: the same
first level for SL(3, Z/N), two copies of a group joined by a face, and a gauge field on the 4D mesh.

**The route and the knowledge base.** Each system goes through six stages, and the result is an entry in
[kb](kb/). The entries are written by `python3 -m route build` and are not edited by hand.

| Stage | What happens |
|---|---|
| 1. Cells | The lattice is taken as vertices, edges and faces, from a dataset where one exists. |
| 2. Equation | The field and the operator are placed on the cells. Step factors X, Y turn this into one whole-number equation with a parameter (energy, temperature or screening length). |
| 3. Family | The equation is a curve for each value of the parameter. The values where the curve degenerates are found. |
| 4. Frobenius | Solutions are counted modulo p and compared with the curve's number a_p at each prime. |
| 5. Identify | The curve is looked up in the LMFDB, the public database of L-functions. |
| 6. Read | Direct sums on the mesh are compared with the curve's periods and L-values. |

The systems are classified by physics area. The table gives the state of the knowledge base on 18 December 2026.

| Area | System | Entries | L-functions with an LMFDB label |
|---|---|---|---|
| QED | none yet: taken on the 4D mesh only | 0 | 0 |
| Electroweak | none yet: taken on the 4D mesh only | 0 | 0 |
| Strong | none yet | 0 | 0 |
| Nuclear | none yet | 0 | 0 |
| Ising models | the Ising magnet on the square, triangular, honeycomb and Lieb nets | 4 | 15 |
| Semiconductor | an electron hopping on a plane net: five built-in nets, the square net in a magnetic field, and 57 nets from the RCSR database | 63 | 74 |
| Plasmas | a screened charge on a plane net: five built-in nets and 42 RCSR nets | 47 | 56 |

The route handles two step factors so far, which is a plane mesh. The 4D results further down this page were
made before the route existed and are not entries yet.

Two equations serve 21 of the 114 systems. The other 93 equations each belong to one net, and 15 of those are
curves of genus one, which is the case the later stages handle.

```
square family        X + 1/X + Y + 1/Y = t                       special values t = -4, 0, 4
triangular family    X + 1/X + Y + 1/Y + X Y + 1/(X Y) = t       special values t = -3, -2, 6
```

| System | Family | Map |
|---|---|---|
| electron on the square net | square | t = E |
| electron on the honeycomb net (graphene) | triangular | t = E² − 3 |
| electron on the kagome net | triangular | t = E² − 2E − 2, and a flat band at E = −2 |
| electron on the square net with half a unit of flux per face | square | t = E² − 4 |
| screened charge on the square net | square | t = K + 4, with K the inverse square of the screening length |
| Ising magnet on the square net | square | t = (v² + 1)² / (v (1 − v²)), with v = tanh(J/kT) |

The special values are the band edges and saddle energies of the electron, the point E = 0 where the two bands of
graphene touch, and the critical temperature of the magnet. The magnet reaches t = 4 exactly at v = √2 − 1, and
the same calculation gives 2 − √3 on the triangular net and 1/√3 on the honeycomb net. These three values are
the known ones.

The build computed the curve at 240 parameter values, which gave 200 different curves. The measured results are
the following.

| Check or reading | Result |
|---|---|
| direct count of solutions modulo p against a_p, primes below 100 | agrees at all 202 values where the points at infinity could be counted; at the other 38 those points were not counted independently |
| LMFDB label | found at 179 values, which carry 128 different L-functions; at the other 61 the conductor is above the database's range |
| one L-function in more than one physics area | 15 cases |
| energy inside a band: density of states | a simple fraction times (real period)/4π², at all 17 curves of the two shared families |
| energy outside the band: Green function at the origin | a simple fraction times (imaginary period)/2π, at all 79 curves |
| energy outside the band: free energy | a simple fraction times L′(0), at all 54 whole-number t, and at none of the 25 fractional t |

One curve can be followed by hand. The electron on the square net at E = 5 has the curve 15.a6 of the LMFDB. The
average of 1/(5 − X − 1/X − Y − 1/Y) over the waves is 0.254049840024, which is the curve's imaginary period
divided by 2π. The average of the logarithm is 1.50798260228, which is 6 L′(0). The same L-function, 15.a,
belongs to the screened charge on the square net at K = 1 and to the electron in a magnetic field of half a unit
of flux per face at E = ±3. [kb/README.md](kb/README.md) describes the entries.

**The line, by hand** ([line_gas.py](experiments/mesh_lfunction/line_gas.py)). The wire's equation
V(k+1) = 3V(k) − V(k−1) keeps Q = a² − 3ab + b² for neighbouring values a, b.

| On the mesh | In the gas |
|---|---|
| a whole-number solution that crosses zero, such as …, −1, 2, 7, 19, … (shifts counted once) | a state |
| its Q (here 11) | energy = log Q |
| the solutions of x + 1/x = 3 modulo p | the kinds of particle at p |
| s | inverse temperature |
| Σ over states of 1/Q^s = ζ(s) L(s) | partition function |

```
p = 11:  x = 5, 9     two kinds of particle, energy log 11      states with Q = 11: 2     Q = 121: 3
p = 7:   none         one kind, energy 2 log 7                  states with Q = 7:  0     Q = 49:  1
p = 5:   x = 4        one kind, energy log 5                    states with Q = 5:  1     Q = 25:  1
```

The number of states with energy up to E is 0.4304 e^E. A direct count gives 431 states with Q up to 1000,
against 430.4. The sum is therefore finite for s > 1 and infinite at s = 1, so the gas has a hottest temperature.
The constant 0.4304 is mass/√5, where the wire's mass is log 2.618 = 0.9624.

**Results so far.** The table shows what each value of s has read.

| Model | s | What it reads |
|---|---|---|
| line | 1 | the edge of the gas; the constant there is mass/√5 |
| plane, field with mass | 2 | free energy |
| plane, field with mass | 1, where the L-function vanishes | exact waves with fraction step factors; one such wave generates more ([plane_families.py](experiments/mesh_lfunction/plane_families.py)) |
| plane, Ising magnet | 2 | free energy |
| 4D, field without mass | 2 and 4 | one-loop value; growth of spanning trees |

So far only the line has been read as a gas. For the other models the states have not been identified.

**Method.** The exploration is numerical. A system is put on a mesh, where its equation has whole-number
coefficients, and its quantities are computed by direct sums. One way to find the L-function is to count the
solutions of the equation modulo each prime. Under refinement of the mesh by a prime p, with remainders kept, the
equation survives, so the counts at all primes build an L-function. The L-function is then tested against the
direct sums.

```
physical system  ->  equation on a mesh  ->  direct sums and counts modulo primes  ->  L-function  ->  phases and values at each s
```

**The equations.** On the mesh, ∇ = ∇∧ + ∇· acts on cells of every dimension. ∇∧ (interior sum): a k-cell
to the (k+1)-cells around it. ∇· (boundary sum): a k-cell to the (k−1)-cells on its boundary. Each grade of a field
sits on cells of that dimension; the equation holds on every cell it reaches. Step factors yᵢ turn it into one
polynomial, counted modulo p (d = dimension, a = step, (ma)² a whole number).

```
continuous equation  ->  sum over mesh cells (whole-number coefficients)  ->  polynomial in step factors yᵢ  ->  count solutions mod p
```

| Model | Continuous | Cells | Sum on the mesh | Whole-number equation |
|---|---|---|---|---|
| field without mass | ∇·∇∧φ = 0 | φ: vertices; ∇∧φ: edges | Σ over edges e at n of [φ(end of e) − φ(n)] = 0 | Σᵢ (yᵢ + 1/yᵢ) = 2d |
| field with mass m | ∇·∇∧φ = m²φ | same | Σ over edges e at n of [φ(end of e) − φ(n)] = (ma)² φ(n) | Σᵢ (yᵢ + 1/yᵢ) = 2d + (ma)² |
| charged field, magnetic field | (∇ − ieA)²φ = m²φ | φ: vertices; A: rotors R on edges | Σ over edges e at n of [R_e φ(end of e) − φ(n)] = (ma)² φ(n) | small matrix in the yᵢ |
| Ising magnet | energy −J Σ s s′ | spins: vertices; coupling: edges | Σ over spins of Π over edges e^(K s s′) | reduces to a free field |
| electron | ∇ψ = mψT, T = γ₀γ₁γ₂ | ψ: vertices, faces, 4-volumes; ∇ψ: edges, 3-volumes | Σᵢ γᵢ [ψ(n + ½eᵢ) − ψ(n − ½eᵢ)] = m ψ(n) T | Σ σᵢ(uᵢ − 2) = −m², uᵢ = yᵢ² + 1/yᵢ² |

Worked example (M = 12, mass from counts): [mass note](docs/lfunction/mass_note.pdf).

Every result below is checked against an independent value. Results: [NOTES.md](experiments/mesh_lfunction/NOTES.md);
tried and failed: [TRIED.md](experiments/mesh_lfunction/TRIED.md); status: [STATUS.md](experiments/mesh_lfunction/STATUS.md).

### Status at a Glance

Each row is a physical system; each column is a step of the chain. ✓ worked · ½ partly · ✗ didn't · ○ not tried.

```
                          on the   one whole-   counts      L-function   physical
                          mesh     number eq.   obey law    type         value
2D  free field             ✓          ✓            ✓          deg 1        ✓
2D  massive field          ✓          ✓            ✓          deg 2        ✓
2D  magnetic field         ✓          ✓            ✓          deg 2        ✓
2D  Ising magnet           ✓          ✓            ✓          deg 2        ✓
4D  free field             ✓          ✓            ✓          deg 2        ✓
4D  massive field (free)   ✓          ✓            ✓          deg 4        ½
4D  electron, massive      ✓          ✓            ½          2+4+?        ○
4D  field in magnetic f.   ✓          ✓            ✗          ?            ○
4D  electron + QED         ○          ○            ○                       ○
4D  electroweak            ○          ○            ○                       ○
4D  interacting QED        ○          ○            ○                       ○
```

Every system goes as far as an equation on the mesh. 2D and 4D without mass go all the way to a physical value;
4D with mass: masses with symmetry sign + give a value (a cross-product of two loop integrals); sign − open. QED and electroweak are not reached.

### 2D (the Plane)

| Model | Quantity | L-function → result | Compared against |
|---|---|---|---|
| field without mass | growth of spanning trees | (4/π) L(2) = 1.1662 | classical (Catalan's constant) |
| field with mass | free energy | elliptic curve: (45/2π²) L(2) = 1.5080 | direct sum on the mesh |
| Ising magnet | free energy | same kind of curve: log 2 + (45/4π²) L(2) = 1.4471 | Onsager's exact solution |
| charged field in a magnetic field | free energy, masses 0, 1, 2 | elliptic curves: (rational) × L(2)/π² | direct sum, 15 digits |
| single loop (tadpole) | loop value | twisted curve, L(1) | direct sum (one factor fitted) |

### 4D (Spacetime)

| Model | Quantity | L-function → result | Compared against |
|---|---|---|---|
| field without mass | one-loop tadpole Z0 | modular form f: (3/π²) L(f, 2) = 0.154933390 | known to 400 digits, no closed form known ([Capitani](https://arxiv.org/abs/hep-lat/0211036)) |
| field without mass | growth of spanning trees | (162/π⁴) L(f, 4) + (14/3π²) ζ(3) = 1.99971 | direct sum |
| random walk | chance of never returning | 1 − π²/(24 L(f, 2)) = 0.1932 | known value |
| free massive field, M = 32 (symmetry sign +) | cross-product of two loop integrals | degree 4: −(π²/32) × cross-product = L(2), 114 digits. An instance of Deligne's conjecture (known phenomenon); this family's identity not found in the literature | direct sum |
| free massive field, M = 18, 21 (sign −) | loop integrals | degree 4; **no value yet** | direct sum |
| one-loop bubble | loop value | no L-function yet; mesh sum approaches the standard value | [LoopTools](https://arxiv.org/abs/hep-ph/9807565) |
| field without mass, one time direction | closed loop of one line, real part | modular form g of level 12: (3/π²) L(g, 2) = 0.284035743 | direct integral, 24 digits |
| plain mass equation, m² = 1, one time direction | counts of solutions | four numbers per prime at good primes; factors at 2 and 5 not found, **no L-function yet** | counts over p³ |
| two-loop diagram from plain equations | counts of solutions | modulo p: the diagram cut off at p steps. Cut into slices at fixed photon wave: along an axis each slice is a plane curve plus a 3D part with four numbers per prime | two counting routes; slices add up to the whole |
| electron (Dirac, Hestenes form) | counts of solutions | partly: some pieces are elliptic curves, two pieces unknown | — |

**Electron and electromagnetism in 4D (open).** Where each piece sits on the mesh
([note with pictures](docs/lfunction/hestenes_mesh.pdf)):

| Piece | Mesh cells |
|---|---|
| electron wave ψ | vertices, faces, 4-volumes |
| the equation | edges, 3-volumes |
| electromagnetic potential A | edges: one turn per edge, used at every step along it |
| mass | ψ times T = γ0γ1γ2, the 3-volume of time and the spin plane |

With these placements the free electron gives the relation of energy, momentum and mass.

**Mass as the limit of a ratio (line case checked).** On the wire with constant c = 3, the voltages along the
line are 0, 1, 3, 8, 21, 55, 144, …, and their ratios converge:

```
3/1   8/3    21/8   55/21  144/55
3.0   2.667  2.625  2.619  2.618  →  x = 2.618 (the golden ratio squared)
```

The mass is log x = 0.9624, the rate at which a disturbance dies off per step: the limit of a ratio of whole
numbers produced by the constraint. Refining the mesh changes the constant (renormalization):

| mesh | constant that gives the same physical mass |
|---|---|
| steps N times coarser | x^N + x^−N = 3, 7, 18, 47, 123 for N = 1…5 |
| steps 2 times finer | √5 = 2.236 (no longer a whole number) |

Modulo a prime p, the constant on the mesh p times coarser is the original one again (p = 5: 123 = 24·5 + 3;
p = 7: 843 = 120·7 + 3; Fermat's trick), so under prime refinement the mass is a fixed point modulo p. Going finer
needs roots of x, and only special masses stay whole numbers. Open: the same for the 4D mass term, for charge
(edge rotor R → R^N), and for renormalization in other theories.

**A two-loop count (13 December, open).** A diagram with two loops, an electron loop with one photon across it,
was counted modulo primes with each line on the plain mass equation. Modulo p the count equals the diagram with
every line cut off at p steps. Cut into slices at a fixed photon wave, the count along an axis follows one rule
for the whole family, with four numbers per prime, and the three equations have exact solutions in fractions.
The details are in [NOTES.md](experiments/mesh_lfunction/NOTES.md). The scripts are
[two_loop_count.py](experiments/mesh_lfunction/two_loop_count.py),
[one_line_counts.py](experiments/mesh_lfunction/one_line_counts.py),
[two_loop_split.py](experiments/mesh_lfunction/two_loop_split.py),
[two_loop_slices.py](experiments/mesh_lfunction/two_loop_slices.py),
[slice_family.py](experiments/mesh_lfunction/slice_family.py) and
[consistency.py](experiments/mesh_lfunction/consistency.py). An earlier attempt, which read QED as an Euler
product with the geometry inside s, was set aside the same day ([TRIED.md](experiments/mesh_lfunction/TRIED.md)).

**From curves to higher dimensions** ([free_ladder.py](experiments/mesh_lfunction/free_ladder.py)). On a plane
mesh the equation has two step factors and is a curve. On a mesh of n dimensions it has n step factors. The free
field with mass has the equation u₁ + … + uₙ = M with uᵢ = Xᵢ + 1/Xᵢ, and the count over fields of p, p², p³, …
elements shows how many numbers each prime gives.

| Mesh | Shape of the equation | Numbers per prime | Size of each | Cases that pass |
|---|---|---|---|---|
| 2D, the plane | curve | 2 | √p | 74 of 74 |
| 3D | surface | 3 | p | 48 of 48 |
| 4D, spacetime | threefold | 4 | p√p | 16 of 16 |
| 5D, the mesh of the conformal algebra | fourfold | 5 | p² | 6 of 6 |

A case is one prime and one mass. It passes when the n numbers solve one equation with whole coefficients, all
have the stated size, and predict the next count. No case passes with n − 1 numbers.

**Next.**

The two directions of 19 December come first. The closed forms for Z0, Z1 and F0 are settled as far as the card
6.4.a.a goes, and the mass gap in the language of the cards is next.

1. The search for elements continues from the cards with the five directions listed under "The cards so far" and
   with the calibration of the known tables. Nuclear physics on the 4D mesh and theories on the 5D mesh come first
   among new systems.
2. The route is to be extended from two step factors to four, so that 4D QED, the electroweak theory and the
   strong force can have entries. The earlier 4D counts (photon, W, Z, Higgs, a field in an SU(2) background, a
   charged field with half a unit of flux) are the first systems to bring in. No SU(3) field is on the mesh yet.
3. Made-up theories on the 5D mesh of the conformal algebra can use the same extension.
4. Seventy-eight equations of the RCSR nets are curves of genus three or more. Their characteristic equations
   have degree six or more at each prime and are not counted yet.
5. The nets are not yet linked to materials. JARVIS-WTB and the OPTIMADE providers hold hopping models and
   structures that can be matched to each net.
6. The plane models have not been read as partition functions. Their states, their energy and their phases in s
   are still to be found.
7. Several questions are open in 4D: the curve behind a slice's four numbers, the whole L-function of one slice,
   a direct sum of the three-line diagram, the electron with ψ even in a fixed A, and what turns the two numbers
   per prime into physical values.

## License

MIT. See [LICENSE](LICENSE).
