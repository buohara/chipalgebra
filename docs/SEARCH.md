# The Search for a Table of L-Functions

This page holds the plan of the search: the axes of the table, the pieces of L-functions as candidate elements,
the ways to attach an L-function to a system, the places to look, and the open directions. It is a starting point
and not a set of rules. The measured results are in the [README](../README.md) and in
[NOTES.md](../experiments/mesh_lfunction/NOTES.md), and every piece found so far is in
[mining/CARDS.md](../mining/CARDS.md).

## The Aim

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

## The Axes of the Table

The table is ordered by the geometry of a system and by its group. This order replaced an order by energy scale
on 19 December 2026, because every regularity measured so far is geometric. The system is
u₁ + … + uₙ = M with uᵢ = Xᵢ + 1/Xᵢ, on a mesh of n directions.

| Geometry | What it fixes on the card | Measured |
|---|---|---|
| the dimension n | n numbers per prime, each of size p^((n-1)/2) | n = 2 to 9; for n = 7 and 9 predicted first, then 87 of 87 and 73 of 73 |
| n odd or even | the group is orthogonal for odd n and symplectic for even n | 3D, 5D, 7D, 9D against 2D, 4D, 8D; one number is ±p^((n−1)/2) in 87 of 87 cases in 7D and 73 of 73 in 9D |
| the same parity | a zero at the centre occurs only for even n | 2D: 83 of 169 with a zero. 4D: sign − at 20 of 49. 5D: sign + and no zero at 32 of 32. 3D is not determined. |
| the corners, where every X_i = ±1 | the special values M = 2(n − 2k); the number of corners at each is the number of basis k-vectors, C(n, k) | every n |
| the distance from M to those values | the bad primes are the primes dividing M − 2(n − 2k) | 94 of 94 in 3D, 38 of 38 in 4D; a number is lost at 56 of 56 such primes in 7D and 70 of 70 in 9D, and at none of the others |
| the symmetry group of a corner, of order j! (n − j)! for j directions at −1 | the class of the rotor numbers at that special value, up to squares | 3D, 5D; 82 of 82 in 7D; 68 of 68 in 9D |
| M at the top corner, M = 2n | the card has n − 1 numbers for odd n and n − 2 for even n, and its bad primes are exactly the primes up to n | n = 3, 4, 5, 6, 8: 5 of 5, with conductors 24, 6, 120, 1440, 10080. For n = 7 and 9: n − 1 numbers at 7 of 7 primes from 11 to 31, and not at 3, 5, 7. For odd n the product of the numbers has the sign ((−1)^((n−1)/2) n! / p): 28 of 28 for n = 3, 5, 7, 9. |
| a curved mesh with a symmetry group | a level in a number field of degree d gives 2d numbers per prime | d = 1, 2 (178 of 178 counts), 3 (27 of 27) |
| a pair of particles, 2n directions | the piece with 2n − 2k active directions enters C(2n, k) − C(2n, k−1) times | n = 4: 1, 7, 20, 28, 14; 1240 of 1240 counts |

The rows of the table are groups. A group and one of its representations give a stencil, which is the trace of the
representation written in the eigenvalues, and with it a net and a family of L-functions. An element of SU(2) with
eigenvalues X and 1/X has the trace u = X + 1/X, which is the step of the meshes of this project. For SU(3) the
trace of U plus the trace of its inverse is the equation of the triangular net. The special values of a family are
the values at the special elements of its group.

The entry of the table is a family, which is an equation with its parameter. The L-function at one value of the
parameter depends on the arithmetic of that value. The square net has conductor 15 at energy 5 and conductor
450,590,150,010 at energy 5.001, and the physics is the same at both. The search therefore counts at about ten
values of the parameter for each family.

A row of the table is one system. It holds the degree, the group, and a strip along the system's parameter that
shows the transitions and the L-function between them. The strip for the electron on the square net is the
following.

```
energy E:    1      2      3      4      5      6       7       10
           15.a   24.a   21.a   edge   15.a   120.b   231.a   840.d (rank 1)
           └── inside the band ──┘      └────── outside the band ──────┘
```

## The Energy Scales: Where Systems Are Looked For

The energy scales of physics are the list of places where systems are looked for. They are not an axis of the
table. A scale is a label of how a system is read, and one equation can be read at several scales. The equation of
the square net is an electron at room temperature and a screened charge in a plasma. The deck records the scale of
each reading in its column "rung", and its count of 34 pieces on more than one rung includes such double readings.

Physics already has a table on several rungs of the energy scale. The guess is that these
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

The ordinary periodic table has no counted row yet. It enters only through the series 2 ζ(s − 2), written by hand.

## Building Blocks

An L-function is a sum over levels n, and it is also a product with one factor for each prime.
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

## The Variable s

The level n enters with the weight n^(−s), so s works as an inverse temperature for the levels.
It is not the temperature of the model, which is the parameter along the strip of each row. The last column is
measured on the square net at E = 5.

| s | What happens | True value, and the product over the primes below 10 |
|---|---|---|
| large | Only the lowest levels count, and each prime's factor stands alone. This is the cold side. | s = 3: 0.8381 and 0.8407 |
| the edge of the strip | The number of levels grows as fast as their weight falls. | s = 1.5: 0.5229 and 0.5629 |
| the critical strip | The value exists only for all primes together. The zeros and the mirror symmetry of s live here. | s = 1: 0.3502 and 0.4102; the primes below 1000 give 0.2980 and the product does not settle |

## Three Ways to Attach an L-Function to a Model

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

## The Toolbox

The tools below are called the L-function toolbox. Agents use any of it, and they are free to go outside it.

| Tool | What it does here |
|---|---|
| stencils of differential operators, from geometric algebra and geometric calculus | They place the field and the operator on the cells of the mesh and give the model's whole-number equation. |
| Langlands | It matches an L-function that comes from counting with one that comes from a function with many symmetries, such as a modular form. A label such as 6.4.a.a names such a function. |
| Frobenius | The solutions are counted modulo p and over larger fields. The counts give the numbers at each prime. |
| characteristic equations | Each prime has one equation whose roots are its numbers. Its degree, its sizes and its bad primes go on the card. |
| Galois groups | They give the symmetry of the solutions: how an L-function splits into pieces, and the group of each piece. |
| counting techniques | [kb/COUNTING.md](../kb/COUNTING.md) lists the ways to count without plain enumeration. |
| the LMFDB | It is the catalogue against which every piece is looked up. |
| direct sums on the mesh | They give the physical quantities that are compared with the values at whole-number s. |

A pattern in s is a regularity in how these L-functions behave along s as the rung changes: the values at whole
numbers, the zeros at the centre, the sign of the mirror symmetry, and where the strip lies.

Gravity and theories on the 5D mesh of the conformal algebra are open to any agent that wants to try them. No
setup is prescribed for either.

## The Method

It is the method by which the periodic table was found.

| Step | What is done | State |
|---|---|---|
| 1. Calibrate | The tables that physics already has are written in the format. | two by hand, the atom and the oscillator well |
| 2. Collect | Systems are run at every energy scale with the toolbox. | the plane nets of the knowledge base and nine mining folders |
| 3. Split | Each L-function is broken into pieces that do not break further. | done for every system counted |
| 4. Card | Each piece gets a card with a few numbers on it. | 663 cards |
| 5. Sort | The cards are laid out in different orders until a regularity shows. | the order by geometry shows the regularities of the table above |
| 6. Predict | A gap in the layout names a piece not yet seen, and a system that contains it is searched for. | the rows of the meshes of 7 and 9 directions were predicted and then counted (143 of 143 cases each) |
| 7. Combine | Each system is written as a formula in its pieces. | the photon on the 4D mesh, and a pair of particles |

## The Card

A card is one piece of an L-function that does not split further.

| On the card | Plain meaning | What fixes it |
|---|---|---|
| count | how many numbers each prime gives | the dimension n of the mesh; 2d on a curved mesh with a level in a number field of degree d |
| size | how large its numbers are at each prime | the dimension: p^((n−1)/2) |
| bad primes, conductor | the primes where it misbehaves | the distances from the parameter to the special values |
| group | how its numbers are spread over the primes | orthogonal for odd n, symplectic for even n |
| centre | whether it has a zero at the centre of the strip, and its sign | a zero occurs only for even n |
| symmetry label | how it transforms under the symmetry of the system | it gives the number of times the piece enters a compound |
| scale and way | the energy scale at which the system was read, and how the L-function was attached | they are labels of the reading |

For a free field the count and the size both follow from the dimension. A layout of the cards by size and by
count is therefore one axis and not two.

A card is a list of numbers over the primes, and a system is a place where the list occurs. The smallest case can
be checked by hand. The equation x² = −1 has 1 + χ(p) solutions modulo p, where χ(p) is +1 when p leaves
remainder 1 on division by 4 and −1 when it leaves 3. The circle x² + y² = 1 has p − χ(p) solutions. Both counts
contain the one list χ, so the card of χ names both equations. In the same way the card 24.a occurs once in the
electron on the square net at energy 2, where the count is p − 3 − a, and three times in the photon on the 4D
mesh, where the count is p³ − 4p² + 3p − 7 − b − 3p·a with b the number of the card 6.4.a.a (4 of 4 primes for
each formula).

The conductor of a card is one whole number built from its bad primes, each raised to a power that says how
badly the card misbehaves there. For χ it is 4, because the list repeats with period 4. For 24.a it is
24 = 2³ × 3, and for 15.a it is 15 = 3 × 5. It is the first number of a label, and the catalogue is sorted by it.
It measures how heavy a card is.

The deck holds 663 cards, 233 with a label in the LMFDB and 430 without. The LMFDB is a catalogue of possible
pieces, sorted by the same numbers. The search runs from systems to the catalogue and from the catalogue to
systems.

## Directions

The directions were ranked on 19 December 2026. Promise and novelty are estimates. The literature was searched for
the formula for F0 only.

| # | Direction | Promise | Novelty | Cost |
|---|---|---|---|---|
| 1 | A rule for the value of s and the rational factors, which names the constant Z1 | High. One unnamed number, the second derivative P1″, stands between the product relation and a closed form. | High | Thought and fitting |
| 2 | SU(3) on the 4D mesh as a sum over closed surfaces, each an L-function of Q(√−3) | High, with longer odds. The mass gap becomes a statement about one number field. | High. The case of a loop is classical, and the assembly on the 4D mesh in this form is not. | One script for SU(2); a method by characters for SU(3) |
| 3 | The bridge test: the average of 1/(8 − Σ tr Uᵢ) over four elements of SU(2) against 1, Z0, Z1 and 1/π². Done on 19 December 2026: the relation holds at 100 digits, and so do the cases of two and three elements (3 of 3, [group_average.py](../experiments/mesh_lfunction/group_average.py)). | Medium. It joins the constants to the group. | Medium | Minutes |
| 4 | A proof of the formula for F0 | Certain. 70 digits become a theorem. | The formula is the novelty, and the proof secures it. | Writing |
| 5 | The quark card on the 4D mesh, then the constants with quarks | Medium. More formulas of the same kind. | Medium | One or two agent runs |
| 6 | The rotor numbers of the odd meshes | Unknown | Unknown | Minutes for 3 directions |
| 7 | More free meshes, more energies, names for the 430 unnamed cards | Spent. The row of the free field is a rule, and the LMFDB has no tables for most of the unnamed sizes. | Low | Not planned |

Directions 1 and 4 together make a complete account of the constants of the 4D mesh. Direction 2 is the most
original of the seven. Direction 3 was run first. Its result is that group elements which do not share an edge produce no new constants, so the new numbers of direction 2
can enter only where faces share edges.

### Further Open Items in the Deck

1. The catalogue has 92 curves with conductor below 100, and the deck holds 27 of them. The 65 without a system
   include 11.a, the lightest of all, and 37.a, the lightest with a zero at the centre. Each is a card that exists
   and has no system yet. A guess is that nets with faces of five or seven sides hold some of them.
2. A whole-number mass on the hypercubic mesh never gives a card that is good at 3 and at 5, because the bad
   primes divide M(M² − 16)(M² − 64) in 4D and the five factors cover every remainder modulo 3 and modulo 5.
   Masses that are fractions, and meshes with other steps, reach the rest of the catalogue.
3. The rows of the meshes of 7 and 9 directions were predicted and then counted, and each holds in 143 of 143
   cases. The row of an odd mesh now has one form, written in
   [NOTES.md](../experiments/mesh_lfunction/NOTES.md). The rotor numbers are the open part: 2^((n−1)/2) numbers
   behind the n numbers of an odd mesh, which are candidates for cards of their own.
4. Three kinds of system are not counted: plane nets whose curves have genus three or more (78 equations of the
   RCSR nets), 3D nets with larger cells, and the electron with flux in both planes.
5. The centre is not determined for the 94 cards of the 3D crystals.
6. The pieces of the SU(2) and SU(3) backgrounds were counted at few masses. Comparing them with the free field
   along the mass is the first test of a shared ingredient between forces.
7. The ordinary periodic table is to be given a counted row, so that the known table calibrates the new one.

## The Mass Gap in the Language of the Cards

The equation of a field on the mesh of n directions is
u₁ + … + uₙ = M with M = 2n + m². The table states the mass gap of a gauge field in these terms. The last row but
one is a guess, and the rest is measured or done by hand.

| Statement | In the language of the cards | State |
|---|---|---|
| The field is massless. | M = 2n. The constant wave, with every step factor equal to 1, solves the equation, and the card has lost numbers. | measured for n = 3, 4, 5, 6, 8 |
| A step is a trace. | An element of SU(2) with eigenvalues X and 1/X has trace u = X + 1/X. For SU(3), tr U + tr U⁻¹ is the equation of the triangular net. The elements of SL(3, Z/p) with tr U + tr U⁻¹ = M number p⁷ − 2p⁵ − 3p⁴ + 4p³ + p³ T(M), with T(M) the count of the triangular net. | measured: 26 of 26 cases ([su3_face.py](../experiments/mesh_lfunction/su3_face.py)) |
| The states of the group form a lattice. | The states of the gluon field of SU(3) on a loop are the points (x, y), x, y ≥ 1, of the lattice of the triangular net, with energy (x² + xy + y²)/3 − 1. The lowest have norms 3 and 7, and the gap on a loop is 4/3. Sums over the states are L-functions of Q(√−3). | measured term by term: 3000 of 3000 and 100 of 100 |
| The quotients of the group organise the counts. | The count at one cubic is a sum over the three characters of the permutations of the eigenvalues. The centre of 3 elements is the prime 3: it divides the norm exactly on the states where the centre acts trivially. | measured: 26 of 26 and 3000 of 3000 |
| The special values are the special elements. | The triangular family has the special values 6, −3 and −2. They are the values at U = 1, at the two other elements of the centre, and at the three elements with eigenvalues 1, −1, −1. | by hand |
| m = 0 needs a continuous family of elements that commute with all others. | The constant wave changes a face by g₁g₂g₁⁻¹g₂⁻¹. On the circle every element commutes with every other. In SU(3) only three isolated elements do. | by hand |
| Nothing holds a gauge field of SU(2) or SU(3) at M = 2n. | A card that has lost numbers needs a symmetry that keeps M at the special value. | a guess, not tested |
| A gap survives refinement for one copy of the group. | The first level of a circle of N points falls to 0 as N grows. The first level of the mesh with group PSL(2, Z/N) stays above 0.16 at 12 of 12 values of N up to 53. | measured ([group_gap.py](../experiments/mesh_lfunction/group_gap.py)); a lower bound for every N is a known theorem, whose proof uses the size 2√p of a card |

Three steps are open: the same
first level for SL(3, Z/N), two copies of a group joined by a face, and a gauge field on the 4D mesh. The last is
direction 2 of the ranked list: the field on the 4D mesh is a sum over closed surfaces of faces, a surface in the
shape of a torus contributes ζ(s) L(χ₋₃, s) − ζ(2s), and one in the shape of a sphere contributes
(ζ(s − 3) L(χ₋₃, s − 3) − L(3.7.b.a, s))/54. The assignment of the sums to surfaces was done by hand, and the count
with shared edges has not been made.

## Closed Forms for the Constants of the 4D Mesh

The constants Z0, Z1 and F0 of the massless field on the 4D mesh are read from the card 6.4.a.a. The formulas are
in the [README](../README.md), and the measurements are in the sections of
[NOTES.md](../experiments/mesh_lfunction/NOTES.md) dated 19 December 2026. A proof of the formula for F0 is the next
target, and the constants of the mesh with quarks are the next candidates.
