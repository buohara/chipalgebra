# The cards

Generated on 2026-12-19 by `python3 mining/cards.py`. This page is not edited by hand.

A card is one row for one piece of an L-function, in the way a box of the periodic table holds the numbers of
one element. A piece is an L-function that was not split further. The cards are copied from the knowledge base
and from the `row.json` of each mining folder. The mining rows have not been reviewed.

| On the card | Meaning |
|---|---|
| count | how many numbers each prime gives |
| size | how large those numbers are at the prime p |
| bad primes | the primes where the piece misbehaves |
| group | how the numbers are spread over the primes; CM marks a curve with extra symmetry |
| centre | whether the L-function has a zero at the centre of its strip, and its sign where it was found |
| rung | the rung of the energy ladder where the piece was seen |
| seen in | the systems that contain it; ×n is the number of times it enters one system |

Most pieces were attached by equation, and the nuclear rows also attach by value. The same list is in
[cards.json](cards.json) with every value
of the parameter. An agent that finds a piece compares it with this list, and a piece with no counterpart
here is a candidate new element.

## The deck in numbers

| Size | Count | Cards | With a label in the LMFDB | Without |
|---|---|---|---|---|
| 1 | 2 | 32 | 6 | 26 |
| √p | 2 | 242 | 181 | 61 |
| √p | 4 | 144 | 30 | 114 |
| √p | 6 | 36 | 4 | 32 |
| p | 2 | 6 | 6 | 0 |
| p | 3 | 94 | 0 | 94 |
| p^(3/2) | 2 | 4 | 4 | 0 |
| p^(3/2) | 4 | 51 | 0 | 51 |
| p^(3/2) | 6 | 2 | 0 | 2 |
| p^(3/2) | 10 | 3 | 0 | 3 |
| p^(3/2) | 12 | 1 | 0 | 1 |
| p^(3/2) | 16 expected | 1 | 0 | 1 |
| p² | 4 | 3 | 0 | 3 |
| p² | 5 | 28 | 0 | 28 |
| p^(5/2) | 2 | 2 | 2 | 0 |
| p^(5/2) | 4 | 1 | 0 | 1 |
| p^(5/2) | 6 | 1 | 0 | 1 |
| p^(7/2) | 4 | 1 | 0 | 1 |
| p^(7/2) | 6 | 1 | 0 | 1 |
| p^(7/2) | 8 | 1 | 0 | 1 |
| not determined | 6 | 3 | 0 | 3 |
| not determined | at most 19 | 2 | 0 | 2 |
| not determined | at most 25 | 1 | 0 | 1 |
| not determined | at most 22 | 1 | 0 | 1 |
| not determined | at most 29 | 1 | 0 | 1 |
| not determined | at most 24 | 1 | 0 | 1 |
| all | | 663 | 233 | 430 |

| Rung | Cards seen there |
|---|---|
| gravity | 238 |
| room temperature | 225 |
| hot | 92 |
| electroweak | 84 |
| 5D mesh | 36 |
| hadronic | 19 |
| nuclear | 16 |
| very cold | 0 |

## Pieces seen on more than one rung

34 of the 663 pieces were seen on two or more rungs.

| Piece | Count | Size | Bad primes | Group | Centre | Rung | Seen in |
|---|---|---|---|---|---|---|---|
| 15.a | 2 | √p | 3, 5 | SU(2) | no zero | electroweak, gravity, hadronic, hot, room temperature | plasmas/square; semiconductor/dha (3 values); semiconductor/fes (3 values); semiconductor/lieb (2 values); and 7 more |
| 24.a | 2 | √p | 2, 3 | SU(2) | no zero | electroweak, gravity, hot, nuclear, room temperature | plasmas/square; semiconductor/square (2 values); electroweak vacuum, photon ×3; SU(2) background, block B ×5; and 4 more |
| 48.a | 2 | √p | 2, 3 | SU(2) | no zero | electroweak, gravity, hot, room temperature | plasmas/square; semiconductor/lieb (2 values); semiconductor/square-half-flux (2 values); SU(2) background, block A ×3; and 5 more |
| 1155.e | 2 | √p | 3, 5, 7, 11 | SU(2) | zero, rank 1 | gravity, hot, room temperature | plasmas/lieb; plasmas/square; semiconductor/dha (2 values); semiconductor/fes (2 values); and 3 more |
| 120.b | 2 | √p | 2, 3, 5 | SU(2) | no zero | gravity, hot, room temperature | plasmas/square; semiconductor/square (2 values); curved mesh (dodecahedron) × square net ×5 (3 values); curved mesh (cube) × square net ×3 (3 values); and 1 more |
| 195.a | 2 | √p | 3, 5, 13 | SU(2) | no zero | gravity, hadronic, hot | plasmas/square; SU(3) background, one plane; curved mesh (dodecahedron) × square net ×5 (5 values); curved mesh (cube) × square net ×3 (5 values); and 1 more |
| 240.c | 2 | √p | 2, 3, 5 | SU(2) | no zero | gravity, hot, room temperature | plasmas/lieb; semiconductor/dha (2 values); semiconductor/fes (2 values); curved mesh (Klein's surface) × square net ×7 |
| 40.a | 2 | √p | 2, 5 |  | no zero, sign + | electroweak, gravity, room temperature | 3D net bcu; SU(2) background, block B ×3; curved mesh ({10,3}) × square net |
| 30.a | 2 | √p | 2, 3, 5 | SU(2) | no zero | hot, room temperature | plasmas/honeycomb; plasmas/kagome; plasmas/triangular; semiconductor/hnb; and 3 more |
| 90.c | 2 | √p | 2, 3, 5 | SU(2) | no zero | hot, room temperature | ising/honeycomb; ising/triangular; plasmas/honeycomb; plasmas/kagome; and 3 more |
| 210.b | 2 | √p | 2, 3, 5, 7 | SU(2) | no zero | hot, room temperature | ising/honeycomb; ising/triangular; plasmas/honeycomb; plasmas/kagome; and 3 more |
| 96.a | 2 | √p | 2, 3 | SU(2) | no zero | electroweak, room temperature | semiconductor/sdb; semiconductor/tdy; SU(2) background, block A ×3; SU(2) background, block B ×3 |
| 231.a | 2 | √p | 3, 7, 11 | SU(2) | no zero | gravity, hot | plasmas/square; curved mesh (dodecahedron) × square net ×5 (4 values); curved mesh (cube) × square net ×3 (3 values); curved mesh (Klein's surface) × square net ×7 (3 values) |
| 630.f | 2 | √p | 2, 3, 5, 7 | SU(2) | no zero | hot, room temperature | plasmas/honeycomb; plasmas/kagome; semiconductor/honeycomb (2 values); semiconductor/kagome |
| 840.d | 2 | √p | 2, 3, 5, 7 | SU(2) | zero, rank 1 | gravity, hot | plasmas/square; curved mesh (dodecahedron) × square net ×5 (6 values); curved mesh (cube) × square net ×3 (6 values); curved mesh (Klein's surface) × square net ×7 (4 values) |
| 1848.g | 2 | √p | 2, 3, 7, 11 |  |  | electroweak, gravity | electroweak vacuum, W ×3; curved mesh (dodecahedron) × square net ×5; curved mesh (cube) × square net (2 values); curved mesh (Klein's surface) × square net ×7 |
| 4641.b | 2 | √p | 3, 7, 13, 17 |  |  | electroweak, gravity | QED electron, magnetic flux; curved mesh (dodecahedron) × square net ×5 (2 values); curved mesh (cube) × square net (2 values); curved mesh (Klein's surface) × square net ×7 (2 values) |
| 42.a | 2 | √p | 2, 3, 7 | SU(2) | no zero | electroweak, room temperature | semiconductor/lieb (2 values); semiconductor/square-half-flux (2 values); electroweak vacuum, Higgs ×3 |
| 210.d | 2 | √p | 2, 3, 5, 7 | SU(2) | no zero | hot, room temperature | plasmas/honeycomb; plasmas/kagome; semiconductor/kagome |
| 1785.e | 2 | √p | 3, 5, 7, 17 | SU(2) | zero, rank 1 | electroweak, room temperature | semiconductor/lieb (2 values); semiconductor/square-half-flux (2 values); electroweak vacuum, Z ×3 |
| 3255.c | 2 | √p | 3, 5, 7, 31 | SU(2) | zero, rank 1 | hot, room temperature | plasmas/lieb; semiconductor/dha; semiconductor/fes (2 values) |
| 6.4.a.a | 2 | p^(3/2) | 2, 3 |  | no zero, sign + | electroweak, nuclear | electroweak vacuum, photon; QED free electron; two particles with a contact attraction |
| 12.4.a.a | 2 | p^(3/2) | 2, 3 |  |  | electroweak, nuclear | electroweak vacuum; QED free electron; two particles with a contact attraction |
| 32.a | 2 | √p | 2 | CM | no zero, sign + | electroweak, gravity | SU(2) background, block A ×8; curved mesh ({8,3}) × square net |
| 34.a | 2 | √p | 2, 17 | SU(2) | no zero | hot, room temperature | plasmas/triangular; semiconductor/kgd (2 values) |
| 72.a | 2 | √p | 2, 3 | SU(2) | no zero | gravity, room temperature | semiconductor/bex (2 values); curved mesh ({12,3}) × square net |
| 220.a | 2 | √p | 2, 5, 11 | SU(2) | zero, rank 1 | hot, room temperature | plasmas/triangular; semiconductor/mtc (2 values) |
| 624.i | 2 | √p | 2, 3, 13 | SU(2) | no zero | gravity, hot | plasmas/cpa; curved mesh ({8,3}) × square net |
| 2640.g | 2 | √p | 2, 3, 5, 11 | SU(2) | zero, rank 1 | hot, room temperature | plasmas/lieb; semiconductor/dha |
| 8.3.d.a | 2 | p | 2 |  |  | nuclear, room temperature | free field on the 3D mesh; two particles with a contact attraction |
| 16.3.c.a | 2 | p | 2 |  |  | electroweak, nuclear | QED electron, electric flux; two particles with a contact attraction |
| 24.3.h.a | 2 | p | 2, 3 |  |  | 5D mesh, nuclear | 5D cells with the null direction; two particles with a contact attraction |
| 8.4.a.a | 2 | p^(3/2) | 2 |  |  | electroweak, nuclear | electroweak vacuum; two particles with a contact attraction |
| free 4D field at M = 2 | 4 | p^(3/2) | 2, 3, 5 | USp(4) | no zero, sign + | electroweak, nuclear | electroweak vacuum; two free particles on the 4D mesh ×20 |

## Pieces seen in more than one system on one rung

21 further pieces were seen in two or more systems of the same rung.

| Piece | Count | Size | Bad primes | Group | Centre | Rung | Seen in |
|---|---|---|---|---|---|---|---|
| 14.a | 2 | √p | 2, 7 | SU(2) | no zero | room temperature | semiconductor/kgd (4 values); semiconductor/mtc (2 values); semiconductor/triangular (2 values) |
| 21.a | 2 | √p | 3, 7 | SU(2) | no zero | room temperature | semiconductor/lieb (2 values); semiconductor/square-half-flux (2 values); semiconductor/square (2 values) |
| 36.a | 2 | √p | 2, 3 | CM | no zero | room temperature | semiconductor/triangular (2 values); 3D net pcu; 3D net bcu (2 values) |
| 663.a | 2 | √p | 3, 13, 17 |  |  | gravity | curved mesh (dodecahedron) × square net ×5 (4 values); curved mesh (cube) × square net ×3 (5 values); curved mesh (Klein's surface) × square net ×7 (3 values) |
| 840.f | 2 | √p | 2, 3, 5, 7 |  |  | gravity | curved mesh (dodecahedron) × square net ×5 (4 values); curved mesh (cube) × square net ×3 (5 values); curved mesh (Klein's surface) × square net ×7 (3 values) |
| 3135.e | 2 | √p | 3, 5, 11, 19 |  |  | gravity | curved mesh (dodecahedron) × square net ×5 (3 values); curved mesh (cube) × square net ×3 (3 values); curved mesh (Klein's surface) × square net ×7 (3 values) |
| 20.a | 2 | √p | 2, 5 | SU(2) | no zero | room temperature | semiconductor/triangular (2 values); 3D net fcu |
| 90.a | 2 | √p | 2, 3, 5 | SU(2) | no zero | room temperature | semiconductor/hnb; semiconductor/triangular |
| 288.d | 2 | √p | 2, 3 | CM | no zero | room temperature | semiconductor/bex (2 values); semiconductor/cpb |
| 576.h | 2 | √p | 2, 3 | SU(2) | no zero | room temperature | semiconductor/cpb; semiconductor/sdb |
| 910.a | 2 | √p | 2, 5, 7, 13 | SU(2) | zero, rank 1 | hot | plasmas/kgd; plasmas/triangular |
| 2310.h | 2 | √p | 2, 3, 5, 7, 11 | SU(2) | zero, rank 1 | hot | plasmas/honeycomb; plasmas/kagome |
| 2310.l | 2 | √p | 2, 3, 5, 7, 11 | SU(2) | no zero | hot | plasmas/honeycomb; plasmas/kagome |
| 6630.v | 2 | √p | 2, 3, 5, 13, 17 | SU(2) | zero, rank 1 | room temperature | ising/honeycomb; ising/triangular |
| 8190.bx | 2 | √p | 2, 3, 5, 7, 13 | SU(2) | no zero | room temperature | ising/honeycomb; ising/triangular |
| 30030.bt | 2 | √p | 2, 3, 5, 7, 11, 13 | SU(2) | zero, rank 1 | room temperature | ising/honeycomb; ising/triangular |
| 30030.p | 2 | √p | 2, 3, 5, 7, 11, 13 | SU(2) | zero, rank 1 | hot | plasmas/honeycomb; plasmas/kagome |
| 82110.bs | 2 | √p | 2, 3, 5, 7, 17, 23 | SU(2) | zero, rank 1 | room temperature | ising/lieb; ising/square (2 values) |
| 125970.w | 2 | √p | 2, 3, 5, 13, 17, 19 | SU(2) | no zero | room temperature | ising/honeycomb; ising/triangular |
| 266910.ck | 2 | √p | 2, 3, 5, 7, 31, 41 | SU(2) | zero, rank 1 | room temperature | ising/lieb; ising/square |
| free 4D field at M = 5 | 4 | p^(3/2) | 3, 5, 13 | USp(4) | no zero, sign + | electroweak | electroweak vacuum; QED free electron |

## Every card

The cards are sorted by size, then count, then conductor.

### Size 1

| Piece | Count | Size | Bad primes | Group | Centre | Rung | Seen in |
|---|---|---|---|---|---|---|---|
| 80.1.h.a | 2 | 1 | 2, 5 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = -2 | 2 | 1 | 2, 5 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = -8 | 2 | 1 | 2, 5 |  |  | gravity | curved mesh (600-cell) × time |
| 475.1.c.a | 2 | 1 | 5, 19 |  |  | gravity | curved mesh (600-cell) × time |
| 720.1.j.a | 2 | 1 | 2, 3, 5 |  |  | gravity | curved mesh (600-cell) × time |
| 880.1.i.a | 2 | 1 | 2, 5, 11 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = 6 | 2 | 1 | 5, 11, 19 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = -9 | 2 | 1 | 5, 11, 19 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = 0 | 2 | 1 | 2, 5, 19 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = -3 | 2 | 1 | 5, 61 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = -5 | 2 | 1 | 5, 11, 29 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = -5 | 2 | 1 | 3, 5, 41 |  |  | gravity | curved mesh (600-cell) × time |
| 2475.1.b.a | 2 | 1 | 3, 5, 11 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = -3 | 2 | 1 | 5, 19, 29 |  |  | gravity | curved mesh (600-cell) × time |
| 3600.1.e.a | 2 | 1 | 2, 3, 5 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = -6 | 2 | 1 | 2, 5, 11 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = 2 | 2 | 1 | 2, 5, 11 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = -7 | 2 | 1 | 3, 5, 29 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = -8 | 2 | 1 | 2, 3, 5, 11 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = -9 | 2 | 1 | 5, 41 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = 1 | 2 | 1 | 3, 5, 11, 19 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = -1 | 2 | 1 | 5, 29, 101 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = 2 | 2 | 1 | 2, 3, 5, 31 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = 0 | 2 | 1 | 2, 5, 11, 31 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = 3 | 2 | 1 | 5, 11, 151 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = 1 | 2 | 1 | 5, 61, 149 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = 4 | 2 | 1 | 2, 3, 5, 19 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = 3 | 2 | 1 | 5, 41, 101 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = 5 | 2 | 1 | 3, 5, 11, 211 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = 4 | 2 | 1 | 2, 5, 31, 59 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = 6 | 2 | 1 | 2, 5, 31, 61 |  |  | gravity | curved mesh (600-cell) × time |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = 5 | 2 | 1 | 5, 149, 269 |  |  | gravity | curved mesh (600-cell) × time |

### Size √p

| Piece | Count | Size | Bad primes | Group | Centre | Rung | Seen in |
|---|---|---|---|---|---|---|---|
| 14.a | 2 | √p | 2, 7 | SU(2) | no zero | room temperature | semiconductor/kgd (4 values); semiconductor/mtc (2 values); semiconductor/triangular (2 values) |
| 15.a | 2 | √p | 3, 5 | SU(2) | no zero | electroweak, gravity, hadronic, hot, room temperature | plasmas/square; semiconductor/dha (3 values); semiconductor/fes (3 values); semiconductor/lieb (2 values); and 7 more |
| 17.a | 2 | √p | 17 |  |  | room temperature | 3D net bcu |
| 20.a | 2 | √p | 2, 5 | SU(2) | no zero | room temperature | semiconductor/triangular (2 values); 3D net fcu |
| 21.a | 2 | √p | 3, 7 | SU(2) | no zero | room temperature | semiconductor/lieb (2 values); semiconductor/square-half-flux (2 values); semiconductor/square (2 values) |
| 24.a | 2 | √p | 2, 3 | SU(2) | no zero | electroweak, gravity, hot, nuclear, room temperature | plasmas/square; semiconductor/square (2 values); electroweak vacuum, photon ×3; SU(2) background, block B ×5; and 4 more |
| 30.a | 2 | √p | 2, 3, 5 | SU(2) | no zero | hot, room temperature | plasmas/honeycomb; plasmas/kagome; plasmas/triangular; semiconductor/hnb; and 3 more |
| 32.a | 2 | √p | 2 | CM | no zero, sign + | electroweak, gravity | SU(2) background, block A ×8; curved mesh ({8,3}) × square net |
| 34.a | 2 | √p | 2, 17 | SU(2) | no zero | hot, room temperature | plasmas/triangular; semiconductor/kgd (2 values) |
| 36.a | 2 | √p | 2, 3 | CM | no zero | room temperature | semiconductor/triangular (2 values); 3D net pcu; 3D net bcu (2 values) |
| 39.a | 2 | √p | 3, 13 |  | no zero, sign + | gravity | curved mesh ({13,3}) × square net |
| 40.a | 2 | √p | 2, 5 |  | no zero, sign + | electroweak, gravity, room temperature | 3D net bcu; SU(2) background, block B ×3; curved mesh ({10,3}) × square net |
| 42.a | 2 | √p | 2, 3, 7 | SU(2) | no zero | electroweak, room temperature | semiconductor/lieb (2 values); semiconductor/square-half-flux (2 values); electroweak vacuum, Higgs ×3 |
| 48.a | 2 | √p | 2, 3 | SU(2) | no zero | electroweak, gravity, hot, room temperature | plasmas/square; semiconductor/lieb (2 values); semiconductor/square-half-flux (2 values); SU(2) background, block A ×3; and 5 more |
| 49.a | 2 | √p | 7 | CM |  | room temperature | 3D net bcu |
| 55.a | 2 | √p | 5, 11 |  | no zero, sign + | gravity | curved mesh (dodecahedron) × square net |
| 56.a | 2 | √p | 2, 7 |  | no zero, sign + | gravity | curved mesh (Klein's surface) × square net |
| 63.a | 2 | √p | 3, 7 | SU(2) | no zero | room temperature | semiconductor/bew |
| 64.a | 2 | √p | 2 |  | no zero, sign + | gravity | curved mesh ({8,3}) × square net |
| 66.a | 2 | √p | 2, 3, 11 | SU(2) | no zero | room temperature | semiconductor/triangular |
| 72.a | 2 | √p | 2, 3 | SU(2) | no zero | gravity, room temperature | semiconductor/bex (2 values); curved mesh ({12,3}) × square net |
| 75.b | 2 | √p | 3, 5 | SU(2) | no zero | room temperature | semiconductor/bew |
| 84.b | 2 | √p | 2, 3, 7 | SU(2) | no zero | room temperature | semiconductor/triangular |
| 90.a | 2 | √p | 2, 3, 5 | SU(2) | no zero | room temperature | semiconductor/hnb; semiconductor/triangular |
| 90.b | 2 | √p | 2, 3, 5 | SU(2) | no zero | room temperature | semiconductor/hnb |
| 90.c | 2 | √p | 2, 3, 5 | SU(2) | no zero | hot, room temperature | ising/honeycomb; ising/triangular; plasmas/honeycomb; plasmas/kagome; and 3 more |
| 96.a | 2 | √p | 2, 3 | SU(2) | no zero | electroweak, room temperature | semiconductor/sdb; semiconductor/tdy; SU(2) background, block A ×3; SU(2) background, block B ×3 |
| 105.a | 2 | √p | 3, 5, 7 | SU(2) | no zero | room temperature | semiconductor/bew (2 values) |
| 117.a | 2 | √p | 3, 13 |  | zero of order 1, sign − | gravity | curved mesh ({8,3}) × square net |
| 120.b | 2 | √p | 2, 3, 5 | SU(2) | no zero | gravity, hot, room temperature | plasmas/square; semiconductor/square (2 values); curved mesh (dodecahedron) × square net ×5 (3 values); curved mesh (cube) × square net ×3 (3 values); and 1 more |
| 126.b | 2 | √p | 2, 3, 7 | SU(2) | no zero | room temperature | semiconductor/kgd (2 values) |
| 135.a | 2 | √p | 3, 5 |  | zero of order 1 | hadronic | SU(3) background, one plane ×2 |
| 135.b | 2 | √p | 3, 5 |  | no zero | hadronic | SU(3) background, one plane ×2 |
| 147.a | 2 | √p | 3, 7 |  | no zero, sign + | gravity | curved mesh (Klein's surface) × square net |
| 156.b | 2 | √p | 2, 3, 13 | SU(2) | no zero | hot | plasmas/triangular |
| 192.d | 2 | √p | 2, 3 | SU(2) | no zero | room temperature | semiconductor/bew |
| 195.a | 2 | √p | 3, 5, 13 | SU(2) | no zero | gravity, hadronic, hot | plasmas/square; SU(3) background, one plane; curved mesh (dodecahedron) × square net ×5 (5 values); curved mesh (cube) × square net ×3 (5 values); and 1 more |
| 195.d | 2 | √p | 3, 5, 13 |  | no zero | hadronic | SU(3) background, one plane ×2 |
| 198.b | 2 | √p | 2, 3, 11 | SU(2) | no zero | hot | plasmas/triangular |
| 200.c | 2 | √p | 2, 5 |  | no zero, sign + | gravity | curved mesh ({10,3}) × square net |
| 210.b | 2 | √p | 2, 3, 5, 7 | SU(2) | no zero | hot, room temperature | ising/honeycomb; ising/triangular; plasmas/honeycomb; plasmas/kagome; and 3 more |
| 210.d | 2 | √p | 2, 3, 5, 7 | SU(2) | no zero | hot, room temperature | plasmas/honeycomb; plasmas/kagome; semiconductor/kagome |
| 210.e | 2 | √p | 2, 3, 5, 7 | SU(2) | no zero | room temperature | ising/square (2 values) |
| 220.a | 2 | √p | 2, 5, 11 | SU(2) | zero, rank 1 | hot, room temperature | plasmas/triangular; semiconductor/mtc (2 values) |
| 231.a | 2 | √p | 3, 7, 11 | SU(2) | no zero | gravity, hot | plasmas/square; curved mesh (dodecahedron) × square net ×5 (4 values); curved mesh (cube) × square net ×3 (3 values); curved mesh (Klein's surface) × square net ×7 (3 values) |
| 240.a | 2 | √p | 2, 3, 5 | SU(2) | zero, rank 1 | room temperature | semiconductor/sdb |
| 240.c | 2 | √p | 2, 3, 5 | SU(2) | no zero | gravity, hot, room temperature | plasmas/lieb; semiconductor/dha (2 values); semiconductor/fes (2 values); curved mesh (Klein's surface) × square net ×7 |
| 240.d | 2 | √p | 2, 3, 5 |  |  | electroweak | SU(2) background, block B ×3 |
| 275.a | 2 | √p | 5, 11 |  | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net |
| 288.d | 2 | √p | 2, 3 | CM | no zero | room temperature | semiconductor/bex (2 values); semiconductor/cpb |
| 300.a | 2 | √p | 2, 3, 5 |  |  | room temperature | 3D net bcu |
| 306.a | 2 | √p | 2, 3, 17 | SU(2) | zero, rank 1 | room temperature | semiconductor/kgd (2 values) |
| 336.a | 2 | √p | 2, 3, 7 |  | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net |
| 360.e | 2 | √p | 2, 3, 5 |  | no zero, sign + | gravity | curved mesh ({12,3}) × square net |
| 448.d | 2 | √p | 2, 7 |  | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net |
| 468.c | 2 | √p | 2, 3, 13 | SU(2) | no zero | hot | plasmas/kgd |
| 507.a | 2 | √p | 3, 13 |  | zero of order 1, sign − | gravity | curved mesh ({13,3}) × square net |
| 576.h | 2 | √p | 2, 3 | SU(2) | no zero | room temperature | semiconductor/cpb; semiconductor/sdb |
| 585.a | 2 | √p | 3, 5, 13 |  | zero of order 1 | hadronic | SU(3) background, one plane ×2 |
| 605.b | 2 | √p | 5, 11 |  | zero of order 1, sign − | gravity | curved mesh ({11,3}) × square net |
| 624.i | 2 | √p | 2, 3, 13 | SU(2) | no zero | gravity, hot | plasmas/cpa; curved mesh ({8,3}) × square net |
| 630.b | 2 | √p | 2, 3, 5, 7 | SU(2) | zero, rank 1 | room temperature | semiconductor/tdy |
| 630.f | 2 | √p | 2, 3, 5, 7 | SU(2) | no zero | hot, room temperature | plasmas/honeycomb; plasmas/kagome; semiconductor/honeycomb (2 values); semiconductor/kagome |
| 663.a | 2 | √p | 3, 13, 17 |  |  | gravity | curved mesh (dodecahedron) × square net ×5 (4 values); curved mesh (cube) × square net ×3 (5 values); curved mesh (Klein's surface) × square net ×7 (3 values) |
| 672.b | 2 | √p | 2, 3, 7 | SU(2) | zero, rank 1 | hot | plasmas/bex |
| 768.2.c.a | 2 | √p | 2, 3 |  |  | electroweak | QED electron, magnetic flux |
| 768.g | 2 | √p | 2, 3 |  |  | room temperature | 3D net bcu |
| 840.d | 2 | √p | 2, 3, 5, 7 | SU(2) | zero, rank 1 | gravity, hot | plasmas/square; curved mesh (dodecahedron) × square net ×5 (6 values); curved mesh (cube) × square net ×3 (6 values); curved mesh (Klein's surface) × square net ×7 (4 values) |
| 840.f | 2 | √p | 2, 3, 5, 7 |  |  | gravity | curved mesh (dodecahedron) × square net ×5 (4 values); curved mesh (cube) × square net ×3 (5 values); curved mesh (Klein's surface) × square net ×7 (3 values) |
| 867.a | 2 | √p | 3, 17 |  |  | room temperature | 3D net bcu |
| 880.h | 2 | √p | 2, 5, 11 |  | no zero, sign + | gravity | curved mesh ({11,3}) × square net |
| 910.a | 2 | √p | 2, 5, 7, 13 | SU(2) | zero, rank 1 | hot | plasmas/kgd; plasmas/triangular |
| 910.g | 2 | √p | 2, 5, 7, 13 | SU(2) | no zero | hot | plasmas/kgd |
| 960.j | 2 | √p | 2, 3, 5 | SU(2) | zero, rank 1 | hot | plasmas/cpb |
| 960.n | 2 | √p | 2, 3, 5 |  | no zero, sign + | gravity | curved mesh ({12,3}) × square net |
| 1008.e | 2 | √p | 2, 3, 7 | SU(2) | zero, rank 1 | room temperature | semiconductor/mte (2 values) |
| 1155.e | 2 | √p | 3, 5, 7, 11 | SU(2) | zero, rank 1 | gravity, hot, room temperature | plasmas/lieb; plasmas/square; semiconductor/dha (2 values); semiconductor/fes (2 values); and 3 more |
| 1170.g | 2 | √p | 2, 3, 5, 13 | SU(2) | no zero | room temperature | semiconductor/mtc (2 values) |
| 1176.b | 2 | √p | 2, 3, 7 |  |  | room temperature | 3D net bcu |
| 1200.r | 2 | √p | 2, 3, 5 | SU(2) | no zero | room temperature | semiconductor/sdb |
| 1260.d | 2 | √p | 2, 3, 5, 7 | SU(2) | zero, rank 1 | hot | plasmas/triangular |
| 1320.f | 2 | √p | 2, 3, 5, 11 |  | zero of order 1 | hadronic | SU(3) background, one plane |
| 1344.r | 2 | √p | 2, 3, 7 | SU(2) | no zero | room temperature | semiconductor/bew |
| 1575.d | 2 | √p | 3, 5, 7 |  |  | room temperature | 3D net bcu |
| 1610.b | 2 | √p | 2, 5, 7, 23 | SU(2) | no zero | room temperature | semiconductor/kgd (2 values) |
| 1680.s | 2 | √p | 2, 3, 5, 7 | SU(2) | no zero | hot | plasmas/sdb |
| 1785.e | 2 | √p | 3, 5, 7, 17 | SU(2) | zero, rank 1 | electroweak, room temperature | semiconductor/lieb (2 values); semiconductor/square-half-flux (2 values); electroweak vacuum, Z ×3 |
| 1800.d | 2 | √p | 2, 3, 5 |  |  | room temperature | 3D net bcu |
| 1848.g | 2 | √p | 2, 3, 7, 11 |  |  | electroweak, gravity | electroweak vacuum, W ×3; curved mesh (dodecahedron) × square net ×5; curved mesh (cube) × square net (2 values); curved mesh (Klein's surface) × square net ×7 |
| 1872.d | 2 | √p | 2, 3, 13 |  | zero, rank 1 | electroweak | SU(2) background, block A |
| 2090.c | 2 | √p | 2, 5, 11, 19 | SU(2) | no zero | hot | plasmas/kgd |
| 2310.h | 2 | √p | 2, 3, 5, 7, 11 | SU(2) | zero, rank 1 | hot | plasmas/honeycomb; plasmas/kagome |
| 2310.l | 2 | √p | 2, 3, 5, 7, 11 | SU(2) | no zero | hot | plasmas/honeycomb; plasmas/kagome |
| 2394.h | 2 | √p | 2, 3, 7, 19 | SU(2) | zero, rank 1 | room temperature | semiconductor/mte (2 values) |
| 2400.q | 2 | √p | 2, 3, 5 | SU(2) | no zero | room temperature | semiconductor/sdb |
| 2640.g | 2 | √p | 2, 3, 5, 11 | SU(2) | zero, rank 1 | hot, room temperature | plasmas/lieb; semiconductor/dha |
| 3135.e | 2 | √p | 3, 5, 11, 19 |  |  | gravity | curved mesh (dodecahedron) × square net ×5 (3 values); curved mesh (cube) × square net ×3 (3 values); curved mesh (Klein's surface) × square net ×7 (3 values) |
| 3255.c | 2 | √p | 3, 5, 7, 31 | SU(2) | zero, rank 1 | hot, room temperature | plasmas/lieb; semiconductor/dha; semiconductor/fes (2 values) |
| 3360.y | 2 | √p | 2, 3, 5, 7 | SU(2) | no zero | room temperature | semiconductor/bew |
| 3570.p | 2 | √p | 2, 3, 5, 7, 17 | SU(2) | no zero | room temperature | semiconductor/hnb |
| 3570.w | 2 | √p | 2, 3, 5, 7, 17 | SU(2) | no zero | room temperature | semiconductor/hca (2 values) |
| 3600.t | 2 | √p | 2, 3, 5 | SU(2) | no zero | room temperature | semiconductor/bex (2 values) |
| 4368.b | 2 | √p | 2, 3, 7, 13 | SU(2) | no zero | hot | plasmas/mte |
| 4400.c | 2 | √p | 2, 5, 11 |  | zero, rank 2 | electroweak | SU(2) background, block B |
| 4560.n | 2 | √p | 2, 3, 5, 19 | SU(2) | zero, rank 1 | hot | plasmas/lieb |
| 4641.b | 2 | √p | 3, 7, 13, 17 |  |  | electroweak, gravity | QED electron, magnetic flux; curved mesh (dodecahedron) × square net ×5 (2 values); curved mesh (cube) × square net (2 values); curved mesh (Klein's surface) × square net ×7 (2 values) |
| 4770.h | 2 | √p | 2, 3, 5, 53 | SU(2) | zero, rank 1 | hot | plasmas/kgd |
| 4800.co | 2 | √p | 2, 3, 5 | SU(2) | no zero | room temperature | semiconductor/cpb |
| 5040.bf | 2 | √p | 2, 3, 5, 7 | SU(2) | no zero | room temperature | semiconductor/cpa (2 values) |
| 5152.e | 2 | √p | 2, 7, 23 |  |  | electroweak | SU(2) background, block A |
| 5355.d | 2 | √p | 3, 5, 7, 17 | SU(2) | zero, rank 1 | hot | plasmas/bex |
| 5355.p | 2 | √p | 3, 5, 7, 17 | SU(2) | zero, rank 1 | room temperature | semiconductor/bew |
| 5472.g | 2 | √p | 2, 3, 19 |  |  | electroweak | SU(2) background, block B |
| 5610.o | 2 | √p | 2, 3, 5, 11, 17 | SU(2) | zero, rank 1 | room temperature | semiconductor/hnb |
| 6270.f | 2 | √p | 2, 3, 5, 11, 19 | SU(2) | no zero | hot | plasmas/cpa |
| 6555.b | 2 | √p | 3, 5, 19, 23 |  |  | gravity | curved mesh (Klein's surface) × square net ×7 |
| 6630.v | 2 | √p | 2, 3, 5, 13, 17 | SU(2) | zero, rank 1 | room temperature | ising/honeycomb; ising/triangular |
| 6930.p | 2 | √p | 2, 3, 5, 7, 11 | SU(2) | zero, rank 1 | room temperature | semiconductor/hnb |
| 7605.b | 2 | √p | 3, 5, 13 |  |  | room temperature | 3D net bcu |
| 8160.n | 2 | √p | 2, 3, 5, 17 | SU(2) | no zero | room temperature | semiconductor/sdb |
| 8190.bx | 2 | √p | 2, 3, 5, 7, 13 | SU(2) | no zero | room temperature | ising/honeycomb; ising/triangular |
| 8190.h | 2 | √p | 2, 3, 5, 7, 13 | SU(2) | no zero | room temperature | semiconductor/hca (2 values) |
| 8398.c | 2 | √p | 2, 13, 17, 19 | SU(2) | no zero | room temperature | semiconductor/mtc (2 values) |
| 8820.m | 2 | √p | 2, 3, 5, 7 |  |  | room temperature | 3D net bcu |
| 9075.c | 2 | √p | 3, 5, 11 |  |  | room temperature | 3D net bcu |
| 11550.bt | 2 | √p | 2, 3, 5, 7, 11 | SU(2) | zero, rank 1 | room temperature | semiconductor/mte (2 values) |
| 11550.bw | 2 | √p | 2, 3, 5, 7, 11 | SU(2) | zero, rank 1 | room temperature | semiconductor/cpa (2 values) |
| 11880.c | 2 | √p | 2, 3, 5, 11 |  | zero of order 1 | hadronic | SU(3) background, one plane ×2 |
| 11880.o | 2 | √p | 2, 3, 5, 11 |  | zero of order 1 | hadronic | SU(3) background, one plane ×2 |
| 12495.m | 2 | √p | 3, 5, 7, 17 | SU(2) | zero, rank 1 | room temperature | semiconductor/bew |
| 16275.x | 2 | √p | 3, 5, 7, 31 | SU(2) | no zero | hot | plasmas/cpb |
| 18018.q | 2 | √p | 2, 3, 7, 11, 13 | SU(2) | zero, rank 1 | room temperature | semiconductor/tdy |
| 19530.l | 2 | √p | 2, 3, 5, 7, 31 | SU(2) | no zero | room temperature | semiconductor/hnb |
| 19800.x | 2 | √p | 2, 3, 5, 11 | SU(2) | no zero | hot | plasmas/cpb |
| 20160.dh | 2 | √p | 2, 3, 5, 7 | SU(2) | zero, rank 1 | hot | plasmas/bex |
| 20691.n | 2 | √p | 3, 11, 19 |  |  | room temperature | 3D net bcu |
| 21525.i | 2 | √p | 3, 5, 7, 41 | SU(2) | zero, rank 2 | hot | plasmas/bex |
| 22080.bt | 2 | √p | 2, 3, 5, 23 | SU(2) | zero, rank 1 | hot | plasmas/bex |
| 22230.bn | 2 | √p | 2, 3, 5, 13, 19 | SU(2) | no zero | hot | plasmas/cpa |
| 22848.f | 2 | √p | 2, 3, 7, 17 | SU(2) | zero, rank 1 | room temperature | semiconductor/mte (2 values) |
| 24255.bn | 2 | √p | 3, 5, 7, 11 | SU(2) | no zero | hot | plasmas/cpb |
| 26775.bc | 2 | √p | 3, 5, 7, 17 | SU(2) | zero, rank 1 | hot | plasmas/sdb |
| 30030.bt | 2 | √p | 2, 3, 5, 7, 11, 13 | SU(2) | zero, rank 1 | room temperature | ising/honeycomb; ising/triangular |
| 30030.p | 2 | √p | 2, 3, 5, 7, 11, 13 | SU(2) | zero, rank 1 | hot | plasmas/honeycomb; plasmas/kagome |
| 30940.b | 2 | √p | 2, 5, 7, 13, 17 | SU(2) | zero, rank 1 | hot | plasmas/kgd |
| 33110.b | 2 | √p | 2, 5, 7, 11, 43 | SU(2) | zero, rank 1 | hot | plasmas/kgd |
| 35739.d | 2 | √p | 3, 11, 19 |  |  | room temperature | 3D net bcu |
| 39600.ev | 2 | √p | 2, 3, 5, 11 | SU(2) | no zero | room temperature | semiconductor/sdb |
| 46410.ck | 2 | √p | 2, 3, 5, 7, 13, 17 | SU(2) | no zero | room temperature | ising/square (2 values) |
| 48720.r | 2 | √p | 2, 3, 5, 7, 29 | SU(2) | zero, rank 1 | hot | plasmas/lieb |
| 50400.ef | 2 | √p | 2, 3, 5, 7 | SU(2) | no zero | hot | plasmas/sdb |
| 54720.ec | 2 | √p | 2, 3, 5, 19 | SU(2) | no zero | hot | plasmas/cpb |
| 60984.bg | 2 | √p | 2, 3, 7, 11 |  |  | room temperature | 3D net bcu |
| 62790.bu | 2 | √p | 2, 3, 5, 7, 13, 23 | SU(2) | no zero | room temperature | ising/triangular |
| 68145.a | 2 | √p | 3, 5, 7, 11, 59 | SU(2) | zero, rank 1 | hot | plasmas/lieb |
| 70560.e | 2 | √p | 2, 3, 5, 7 | SU(2) | zero, rank 2 | room temperature | semiconductor/sdb |
| 73920.bd | 2 | √p | 2, 3, 5, 7, 11 | SU(2) | zero, rank 1 | room temperature | semiconductor/tdy |
| 79200.ci | 2 | √p | 2, 3, 5, 11 | SU(2) | no zero | room temperature | semiconductor/bex (2 values) |
| 82110.bs | 2 | √p | 2, 3, 5, 7, 17, 23 | SU(2) | zero, rank 1 | room temperature | ising/lieb; ising/square (2 values) |
| 89040.cf | 2 | √p | 2, 3, 5, 7, 53 | SU(2) | zero, rank 1 | hot | plasmas/cpa |
| 99330.bg | 2 | √p | 2, 3, 5, 7, 11, 43 | SU(2) | zero, rank 1 | room temperature | ising/honeycomb |
| 99484.d | 2 | √p | 2, 7, 11, 17, 19 | SU(2) | no zero | hot | plasmas/kgd |
| 100800.lo | 2 | √p | 2, 3, 5, 7 | SU(2) | zero, rank 2 | room temperature | semiconductor/tdy |
| 101400.d | 2 | √p | 2, 3, 5, 13 |  |  | room temperature | 3D net bcu |
| 110670.cm | 2 | √p | 2, 3, 5, 7, 17, 31 | SU(2) | no zero | room temperature | ising/square |
| 117600.t | 2 | √p | 2, 3, 5, 7 | SU(2) | no zero | room temperature | semiconductor/sdb |
| 118560.p | 2 | √p | 2, 3, 5, 13, 19 | SU(2) | no zero | hot | plasmas/cpa |
| 125970.w | 2 | √p | 2, 3, 5, 13, 17, 19 | SU(2) | no zero | room temperature | ising/honeycomb; ising/triangular |
| 143325.cc | 2 | √p | 3, 5, 7, 13 |  |  | room temperature | 3D net bcu |
| 155610.fe | 2 | √p | 2, 3, 5, 7, 13, 19 | SU(2) | zero, rank 1 | room temperature | semiconductor/hca |
| 179520.cb | 2 | √p | 2, 3, 5, 11, 17 | SU(2) | zero, rank 1 | room temperature | semiconductor/cpa (2 values) |
| 235200.cj | 2 | √p | 2, 3, 5, 7 | SU(2) | zero, rank 1 | room temperature | semiconductor/sdb |
| 235620.g | 2 | √p | 2, 3, 5, 7, 11, 17 | SU(2) | zero, rank 1 | room temperature | semiconductor/tdy |
| 249690.cj | 2 | √p | 2, 3, 5, 7, 29, 41 | SU(2) | zero, rank 1 | room temperature | ising/square |
| 253890.cb | 2 | √p | 2, 3, 5, 7, 13, 31 | SU(2) | zero, rank 1 | room temperature | semiconductor/hnb |
| 266910.ck | 2 | √p | 2, 3, 5, 7, 31, 41 | SU(2) | zero, rank 1 | room temperature | ising/lieb; ising/square |
| 285285.o | 2 | √p | 3, 5, 7, 11, 13, 19 | SU(2) | no zero | hot | plasmas/lieb |
| 327470.a | 2 | √p | 2, 5, 11, 13, 229 | SU(2) | zero, rank 1 | room temperature | semiconductor/mtc (2 values) |
| 335790.dy | 2 | √p | 2, 3, 5, 7, 13, 41 | SU(2) | zero, rank 1 | room temperature | ising/triangular |
| 339339.d | 2 | √p | 3, 7, 11, 13, 113 | SU(2) | zero, rank 2 | hot | plasmas/bex |
| 388815.q | 2 | √p | 3, 5, 7, 23 |  |  | room temperature | 3D net bcu |
| curve of conductor 571200 (bex-screening at t = 8) | 2 | √p | 2, 3, 5, 7, 17 | SU(2) | zero, rank 1 | hot | plasmas/bex |
| curve of conductor 590205 (bex-screening at t = 5) | 2 | √p | 3, 5, 7, 11, 73 | SU(2) | zero, rank 1 | hot | plasmas/bex |
| curve of conductor 670026 (cpa-screening at t = 6) | 2 | √p | 2, 3, 7, 43, 53 | SU(2) | no zero | hot | plasmas/cpa |
| curve of conductor 852600 (cpb-screening at t = 8) | 2 | √p | 2, 3, 5, 7, 29 | SU(2) | no zero | hot | plasmas/cpb |
| curve of conductor 928200 (cpa-screening at t = 4) | 2 | √p | 2, 3, 5, 7, 13, 17 | SU(2) | zero, rank 1 | hot | plasmas/cpa |
| curve of conductor 1185600 (cpb-hopping at t = -5) | 2 | √p | 2, 3, 5, 13, 19 | SU(2) | zero, rank 1 | room temperature | semiconductor/cpb |
| curve of conductor 1272810 (triangular at t = 661/90) | 2 | √p | 2, 3, 5, 7, 11, 19, 29 | SU(2) | zero, rank 1 | room temperature | ising/triangular |
| curve of conductor 1310400 (cpb-hopping at t = -4) | 2 | √p | 2, 3, 5, 7, 13 | SU(2) | zero, rank 2 | room temperature | semiconductor/cpb |
| curve of conductor 1713600 (sdb-screening at t = 8) | 2 | √p | 2, 3, 5, 7, 17 | SU(2) | zero, rank 1 | hot | plasmas/sdb |
| curve of conductor 1724310 (mte-hopping at t = 5) | 2 | √p | 2, 3, 5, 7, 17, 23 | SU(2) | zero, rank 2 | room temperature | semiconductor/mte |
| curve of conductor 1724310 (mte-hopping at t = -5) | 2 | √p | 2, 3, 5, 7, 17, 23 | SU(2) | zero, rank 2 | room temperature | semiconductor/mte |
| curve of conductor 2065170 (triangular at t = 1393/144) | 2 | √p | 2, 3, 5, 23, 41, 73 | SU(2) | zero, rank 1 | room temperature | ising/honeycomb |
| curve of conductor 2929290 (triangular at t = 673/84) | 2 | √p | 2, 3, 5, 7, 13, 29, 37 | SU(2) | zero, rank 1 | room temperature | ising/honeycomb |
| curve of conductor 3100630 (triangular at t = 998/13) | 2 | √p | 2, 5, 13, 17, 23, 61 | SU(2) | no zero | hot | plasmas/mtc |
| curve of conductor 3684240 (cpa-screening at t = 5) | 2 | √p | 2, 3, 5, 7, 17, 43 | SU(2) | zero, rank 1 | hot | plasmas/cpa |
| curve of conductor 3708705 (cpb-screening at t = 7) | 2 | √p | 3, 5, 7, 11, 13, 19 | SU(2) | zero, rank 1 | hot | plasmas/cpb |
| curve of conductor 5247165 (cpb-screening at t = 5) | 2 | √p | 3, 5, 7, 11, 59 | SU(2) | no zero | hot | plasmas/cpb |
| curve of conductor 5409600 (sdb-screening at t = 6) | 2 | √p | 2, 3, 5, 7, 23 | SU(2) | zero, rank 1 | hot | plasmas/sdb |
| curve of conductor 8145984 (mte-screening at t = 8) | 2 | √p | 2, 3, 7, 11, 19, 29 | SU(2) | no zero | hot | plasmas/mte |
| curve of conductor 9172800 (cpb-hopping at t = 5) | 2 | √p | 2, 3, 5, 7, 13 | SU(2) | zero, rank 1 | room temperature | semiconductor/cpb |
| curve of conductor 14634620 (triangular at t = 274/17) | 2 | √p | 2, 5, 7, 11, 13, 17, 43 | SU(2) | zero, rank 1 | hot | plasmas/mtc |
| curve of conductor 16493400 (bex-hopping at t = 6) | 2 | √p | 2, 3, 5, 7, 11, 17 | SU(2) | zero, rank 1 | room temperature | semiconductor/bex |
| curve of conductor 16493400 (bex-hopping at t = -6) | 2 | √p | 2, 3, 5, 7, 11, 17 | SU(2) | zero, rank 1 | room temperature | semiconductor/bex |
| curve of conductor 18231675 (sdb-screening at t = 3) | 2 | √p | 3, 5, 7, 11, 41 | SU(2) | no zero | hot | plasmas/sdb |
| curve of conductor 26974332 (triangular at t = 978/37) | 2 | √p | 2, 3, 7, 11, 37, 263 | SU(2) | no zero | room temperature | semiconductor/mtc (2 values) |
| curve of conductor 27646710 (mte-screening at t = 2) | 2 | √p | 2, 3, 5, 7, 13, 19, 41 | SU(2) | no zero | hot | plasmas/mte |
| curve of conductor 34587630 (cpa-hopping at t = 5) | 2 | √p | 2, 3, 5, 7, 11, 23, 31 | SU(2) | no zero | room temperature | semiconductor/cpa |
| curve of conductor 34587630 (cpa-hopping at t = -5) | 2 | √p | 2, 3, 5, 7, 11, 23, 31 | SU(2) | no zero | room temperature | semiconductor/cpa |
| curve of conductor 36278970 (square at t = 9409/2340) | 2 | √p | 2, 3, 5, 7, 13, 97, 137 | SU(2) | zero, rank 1 | room temperature | ising/lieb |
| curve of conductor 87141600 (cpb-hopping at t = 6) | 2 | √p | 2, 3, 5, 7, 13, 19 | SU(2) | zero, rank 2 | room temperature | semiconductor/cpb |
| curve of conductor 87141600 (cpb-hopping at t = -6) | 2 | √p | 2, 3, 5, 7, 13, 19 | SU(2) | zero, rank 1 | room temperature | semiconductor/cpb |
| curve of conductor 99744645 (sdb-screening at t = 5) | 2 | √p | 3, 5, 7, 11, 13, 73 | SU(2) | zero, rank 2 | hot | plasmas/sdb |
| curve of conductor 151762050 (tdy-hopping at t = 5) | 2 | √p | 2, 3, 5, 11, 23, 31, 43 | SU(2) |  | room temperature | semiconductor/tdy |
| curve of conductor 152700834 (mte-screening at t = 3) | 2 | √p | 2, 3, 11, 13, 17, 19, 29 | SU(2) |  | hot | plasmas/mte |
| curve of conductor 216770400 (tdy-hopping at t = 6) | 2 | √p | 2, 3, 5, 7, 11, 17, 23 | SU(2) |  | room temperature | semiconductor/tdy |
| curve of conductor 231381150 (tdy-hopping at t = -5) | 2 | √p | 2, 3, 5, 7, 11, 13, 23, 67 | SU(2) |  | room temperature | semiconductor/tdy |
| curve of conductor 279954675 (sdb-screening at t = 7) | 2 | √p | 3, 5, 7, 11, 13, 113 | SU(2) |  | hot | plasmas/sdb |
| curve of conductor 284289096 (mte-screening at t = 4) | 2 | √p | 2, 3, 7, 13, 17, 19, 31 | SU(2) |  | hot | plasmas/mte |
| curve of conductor 604549660 (triangular at t = 368/13) | 2 | √p | 2, 5, 11, 13, 29, 37, 197 | SU(2) |  | hot | plasmas/mtc |
| curve of conductor 1024980660 (triangular at t = 1572/37) | 2 | √p | 2, 3, 5, 11, 17, 37, 823 | SU(2) |  | hot | plasmas/mtc |
| curve of conductor 1434572880 (mte-screening at t = 5) | 2 | √p | 2, 3, 5, 13, 17, 37, 43 | SU(2) |  | hot | plasmas/mte |
| curve of conductor 3702615630 (square at t = 113569/25200) | 2 | √p | 2, 3, 5, 7, 113, 337, 463 | SU(2) |  | room temperature | ising/lieb |
| curve of conductor 3842976620 (triangular at t = 1466/25) | 2 | √p | 2, 5, 7, 23, 47, 67, 379 | SU(2) |  | hot | plasmas/mtc |
| curve of conductor 4205320770 (square at t = 124609/30600) | 2 | √p | 2, 3, 5, 7, 17, 47, 71, 353 | SU(2) |  | room temperature | ising/lieb |
| curve of conductor 4230101190 (mte-screening at t = 7) | 2 | √p | 2, 3, 5, 7, 53, 71, 101 | SU(2) |  | hot | plasmas/mte |
| curve of conductor 7042260414 (mte-screening at t = 6) | 2 | √p | 2, 3, 7, 29, 43, 53, 59 | SU(2) |  | hot | plasmas/mte |
| curve of conductor 8388611070 (square at t = 66049/4080) | 2 | √p | 2, 3, 5, 7, 17, 41, 223, 257 | SU(2) |  | room temperature | ising/lieb |
| curve of conductor 9317311960 (tdy-screening at t = 1) | 2 | √p | 2, 5, 11, 19, 23, 47, 1031 | SU(2) |  | hot | plasmas/tdy |
| curve of conductor 11806488330 (square at t = 97969/3900) | 2 | √p | 2, 3, 5, 7, 13, 41, 313, 337 | SU(2) |  | room temperature | ising/lieb |
| curve of conductor 31309731180 (triangular at t = 3972/41) | 2 | √p | 2, 3, 5, 7, 13, 23, 41, 2027 | SU(2) |  | hot | plasmas/mtc |
| curve of conductor 423167400744 (tdy-screening at t = 2) | 2 | √p | 2, 3, 11, 29, 61, 89, 10181 | SU(2) |  | hot | plasmas/tdy |
| curve of conductor 545975055570 (square at t = 776161/147600) | 2 | √p | 2, 3, 5, 7, 41, 167, 431, 881 | SU(2) |  | room temperature | ising/lieb |
| curve of conductor 628102050730 (triangular at t = 8726/61) | 2 | √p | 2, 5, 7, 11, 19, 59, 61, 79, 151 | SU(2) |  | hot | plasmas/mtc |
| curve of conductor 1291656850890 (square at t = 410881/60900) | 2 | √p | 2, 3, 5, 7, 29, 409, 641, 809 | SU(2) |  | room temperature | ising/lieb |
| curve of conductor 1664141302824 (tdy-screening at t = 3) | 2 | √p | 2, 3, 7, 11, 13, 17, 23, 29, 41, 149 | SU(2) |  | hot | plasmas/tdy |
| curve of conductor 8090739660120 (tdy-screening at t = 5) | 2 | √p | 2, 3, 5, 13, 17, 59, 67, 71, 1087 | SU(2) |  | hot | plasmas/tdy |
| curve of conductor 12466724927800 (tdy-screening at t = 4) | 2 | √p | 2, 5, 11, 13, 23, 61, 97, 3203 | SU(2) |  | hot | plasmas/tdy |
| curve of conductor 173453310936220 (triangular at t = 12016/101) | 2 | √p | 2, 5, 7, 41, 97, 101, 127, 149, 163 | SU(2) |  | hot | plasmas/mtc |
| curve of conductor 1761706673500848 (tdy-screening at t = 8) | 2 | √p | 2, 3, 47, 103, 131, 193, 227, 1321 | SU(2) |  | hot | plasmas/tdy |
| curve of conductor 2807018673351960 (tdy-screening at t = 6) | 2 | √p | 2, 3, 5, 47, 89, 97, 467, 123449 | SU(2) |  | hot | plasmas/tdy |
| curve of conductor 10150411869840088 (tdy-screening at t = 7) | 2 | √p | 2, 7, 11, 17, 37, 59, 83, 109, 2887 | SU(2) |  | hot | plasmas/tdy |
| 2.2.5.1-31.1-a | 4 | √p | 5, 31 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×4 (6 values) |
| 2.2.5.1-145.1-b | 4 | √p | 5, 29 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×5 (4 values) |
| 2.2.17.1-16.4-a | 4 | √p | 2, 17 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×7 (2 values) |
| 2.2.17.1-17.1-a | 4 | √p | 17 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×7 (2 values) |
| 2.2.5.1-205.1-b | 4 | √p | 5, 41 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×5 (4 values) |
| 2.2.5.1-209.1-c | 4 | √p | 5, 11, 19 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×5 (4 values) |
| 2.2.5.1-320.1-b | 4 | √p | 2, 5 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×4 (6 values) |
| 2.2.8.1-136.1-b | 4 | √p | 2, 17 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×8 (4 values) |
| 2.2.8.1-161.2-a | 4 | √p | 2, 7, 23 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×8 (4 values) |
| 2.2.5.1-605.1-a | 4 | √p | 5, 11 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×5 (3 values) |
| 2.2.5.1-605.1-c | 4 | √p | 5, 11 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×4 (3 values) |
| 2.2.5.1-704.1-e | 4 | √p | 2, 5, 11 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×4 (6 values) |
| 18225.c.54675.1 | 4 | √p | 3, 5 | SU(2) × SU(2) |  | hadronic | SU(3) background, one plane ×2 |
| 2.2.8.1-329.2-a | 4 | √p | 2, 7, 47 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×8 (4 values) |
| 2.2.8.1-392.1-b | 4 | √p | 2, 7 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×8 (2 values) |
| 2.2.17.1-104.5-a | 4 | √p | 2, 13, 17 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×7 (2 values) |
| 2.2.17.1-104.6-c | 4 | √p | 2, 13, 17 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×7 (2 values) |
| 2.2.5.1-1349.1-a | 4 | √p | 5, 19, 71 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×5 (3 values) |
| 2.2.17.1-152.6-b | 4 | √p | 2, 17, 19 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×7 (2 values) |
| SU(3) background, plane check at E = 3: genus-2 piece | 4 | √p |  |  |  | hadronic | SU(3) background, one plane ×2 |
| 2.2.28.1-63.1-a | 4 | √p | 2, 3, 7 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| 2.2.28.1-72.1-a | 4 | √p | 2, 3, 7 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×8 (2 values) |
| 2.2.17.1-208.8-c | 4 | √p | 2, 13, 17 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×7 (2 values) |
| 2.2.8.1-952.2-a | 4 | √p | 2, 7, 17 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×8 (4 values) |
| 2.2.5.1-2581.1-a | 4 | √p | 5, 29, 89 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×5 (3 values) |
| 2.2.5.1-2945.2-b | 4 | √p | 5, 19, 31 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×4 (5 values) |
| 2.2.5.1-3245.1-a | 4 | √p | 5, 11, 59 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×4 (6 values) |
| 2.2.8.1-1736.2-d | 4 | √p | 2, 7, 31 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×8 (4 values) |
| 2.2.8.1-1817.1-b | 4 | √p | 2, 23, 79 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×8 (4 values) |
| curve over Q(√5) of conductor norm 6080 (dodecahedron faces, shells T1 and T2, c = 0) | 4 | √p | 2, 5, 19 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 6080 (dodecahedron faces, shells T1 and T2, c = -10) | 4 | √p | 2, 5, 19 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 6080 (dodecahedron spin 2, shell G, c = 0) | 4 | √p | 2, 5, 19 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×4 |
| curve over Q(√5) of conductor norm 6080 (dodecahedron spin 2, shell G, c = -10) | 4 | √p | 2, 5, 19 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×4 |
| curve over Q(√5) of conductor norm 6080 (dodecahedron vertices, shells T1 and T2, c = 2) | 4 | √p | 2, 5, 19 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 6080 (dodecahedron vertices, shells T1 and T2, c = -8) | 4 | √p | 2, 5, 19 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| SU(3) background, plane check at E = 4: genus-2 piece | 4 | √p |  |  |  | hadronic | SU(3) background, one plane ×2 |
| 2.2.28.1-261.1-c | 4 | √p | 2, 3, 7, 29 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×8 (2 values) |
| 2.2.28.1-504.1-j | 4 | √p | 2, 3, 7 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×8 (2 values) |
| curve over Q(√17) of conductor norm 1534 (Klein vertices, shells 7 and 7, c = 8) | 4 | √p | 2, 13, 17, 59 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×7 |
| curve over Q(√5) of conductor norm 20416 (dodecahedron faces, shells T1 and T2, c = 2) | 4 | √p | 2, 5, 11, 29 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 20416 (dodecahedron faces, shells T1 and T2, c = -12) | 4 | √p | 2, 5, 11, 29 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 20416 (dodecahedron spin 2, shell G, c = 2) | 4 | √p | 2, 5, 11, 29 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×4 |
| curve over Q(√5) of conductor norm 20416 (dodecahedron vertices, shells T1 and T2, c = 4) | 4 | √p | 2, 5, 11, 29 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 20416 (dodecahedron vertices, shells T1 and T2, c = -10) | 4 | √p | 2, 5, 11, 29 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 22345 (dodecahedron spin 2, shell H, c = 3) | 4 | √p | 5, 41, 109 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×5 |
| curve over Q(√5) of conductor norm 22345 (dodecahedron spin 2, shell H, c = -10) | 4 | √p | 5, 41, 109 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×5 |
| curve over Q(√5) of conductor norm 22345 (dodecahedron spin 2, shell T2, c = -1) | 4 | √p | 5, 41, 109 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√7) of conductor norm 1197 (Klein faces, shells 8 and 8, c = -3) | 4 | √p | 2, 3, 7, 19 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√7) of conductor norm 1197 (Klein faces, shells 8 and 8, c = -11) | 4 | √p | 2, 3, 7, 19 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√17) of conductor norm 4472 (Klein vertices, shells 7 and 7, c = 2) | 4 | √p | 2, 13, 17, 43 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×7 |
| curve over Q(√17) of conductor norm 4472 (Klein vertices, shells 7 and 7, c = -9) | 4 | √p | 2, 13, 17, 43 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×7 |
| curve over Q(√17) of conductor norm 5168 (Klein vertices, shells 7 and 7, c = 5) | 4 | √p | 2, 17, 19 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×7 |
| curve over Q(√17) of conductor norm 5168 (Klein vertices, shells 7 and 7, c = -12) | 4 | √p | 2, 17, 19 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×7 |
| curve over Q(√5) of conductor norm 79255 (dodecahedron spin 2, shell H, c = 4) | 4 | √p | 5, 11, 131 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×5 |
| curve over Q(√5) of conductor norm 79255 (dodecahedron spin 2, shell T2, c = 0) | 4 | √p | 5, 11, 131 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√7) of conductor norm 2664 (Klein faces, shells 8 and 8, c = 2) | 4 | √p | 2, 3, 7, 37 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√7) of conductor norm 2664 (Klein faces, shells 8 and 8, c = -2) | 4 | √p | 2, 3, 7, 37 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√7) of conductor norm 2664 (Klein faces, shells 8 and 8, c = -12) | 4 | √p | 2, 3, 7, 37 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√5) of conductor norm 90211 (dodecahedron faces, shells T1 and T2, c = 3) | 4 | √p | 5, 11, 59, 139 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 90211 (dodecahedron spin 2, shell G, c = 3) | 4 | √p | 5, 11, 59, 139 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×4 |
| curve over Q(√5) of conductor norm 90211 (dodecahedron vertices, shells T1 and T2, c = 5) | 4 | √p | 5, 11, 59, 139 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 90211 (dodecahedron vertices, shells T1 and T2, c = -11) | 4 | √p | 5, 11, 59, 139 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√17) of conductor norm 8056 (Klein vertices, shells 7 and 7, c = 3) | 4 | √p | 2, 17, 19, 53 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×7 |
| curve over Q(√17) of conductor norm 8056 (Klein vertices, shells 7 and 7, c = -10) | 4 | √p | 2, 17, 19, 53 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×7 |
| curve over Q(√2) of conductor norm 39151 (Klein vertices, shells 6 and 6, c = 4) | 4 | √p | 2, 7, 17, 47 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×6 |
| curve over Q(√2) of conductor norm 39151 (Klein vertices, shells 6 and 6, c = -10) | 4 | √p | 2, 7, 17, 47 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×6 |
| curve over Q(√2) of conductor norm 39151 (Klein vertices, shells 8 and 8, c = 5) | 4 | √p | 2, 7, 17, 47 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√2) of conductor norm 39151 (Klein vertices, shells 8 and 8, c = -9) | 4 | √p | 2, 7, 17, 47 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√5) of conductor norm 209095 (dodecahedron spin 2, shell H, c = 5) | 4 | √p | 5, 19, 31, 71 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×5 |
| curve over Q(√5) of conductor norm 209095 (dodecahedron spin 2, shell T2, c = 1) | 4 | √p | 5, 19, 31, 71 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√2) of conductor norm 92344 (Klein vertices, shells 6 and 6, c = 7) | 4 | √p | 2, 7, 17, 97 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×6 |
| curve over Q(√2) of conductor norm 92344 (Klein vertices, shells 8 and 8, c = 8) | 4 | √p | 2, 7, 17, 97 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√2) of conductor norm 92344 (Klein vertices, shells 8 and 8, c = -12) | 4 | √p | 2, 7, 17, 97 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√5) of conductor norm 249280 (dodecahedron faces, shells T1 and T2, c = 4) | 4 | √p | 2, 5, 19, 41 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 249280 (dodecahedron spin 2, shell G, c = 4) | 4 | √p | 2, 5, 19, 41 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×4 |
| curve over Q(√5) of conductor norm 249280 (dodecahedron vertices, shells T1 and T2, c = 6) | 4 | √p | 2, 5, 19, 41 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 249280 (dodecahedron vertices, shells T1 and T2, c = -12) | 4 | √p | 2, 5, 19, 41 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√7) of conductor norm 8091 (Klein faces, shells 8 and 8, c = -1) | 4 | √p | 2, 3, 7, 29, 31 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√7) of conductor norm 9576 (Klein faces, shells 8 and 8, c = 0) | 4 | √p | 2, 3, 7, 19 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√2) of conductor norm 123256 (Klein vertices, shells 6 and 6, c = 5) | 4 | √p | 2, 7, 31, 71 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×6 |
| curve over Q(√2) of conductor norm 123256 (Klein vertices, shells 6 and 6, c = -11) | 4 | √p | 2, 7, 31, 71 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×6 |
| curve over Q(√2) of conductor norm 123256 (Klein vertices, shells 8 and 8, c = 6) | 4 | √p | 2, 7, 31, 71 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√2) of conductor norm 123256 (Klein vertices, shells 8 and 8, c = -10) | 4 | √p | 2, 7, 31, 71 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√5) of conductor norm 467161 (dodecahedron spin 2, shell H, c = 6) | 4 | √p | 5, 29, 89, 181 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×5 |
| curve over Q(√5) of conductor norm 467161 (dodecahedron spin 2, shell T2, c = 2) | 4 | √p | 5, 29, 89, 181 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√17) of conductor norm 44368 (Klein vertices, shells 7 and 7, c = 12) | 4 | √p | 2, 17, 47, 59 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (Klein's surface) × square net ×7 |
| curve over Q(√5) of conductor norm 562495 (dodecahedron faces, shells T1 and T2, c = 5) | 4 | √p | 5, 19, 31, 191 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 562495 (dodecahedron spin 2, shell G, c = 5) | 4 | √p | 5, 19, 31, 191 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×4 |
| curve over Q(√5) of conductor norm 562495 (dodecahedron vertices, shells T1 and T2, c = 7) | 4 | √p | 5, 19, 31, 191 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√7) of conductor norm 23427 (Klein faces, shells 8 and 8, c = 1) | 4 | √p | 2, 3, 7, 19, 137 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√2) of conductor norm 303439 (Klein vertices, shells 6 and 6, c = 6) | 4 | √p | 2, 23, 79, 167 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×6 |
| curve over Q(√2) of conductor norm 303439 (Klein vertices, shells 6 and 6, c = -12) | 4 | √p | 2, 23, 79, 167 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×6 |
| curve over Q(√2) of conductor norm 303439 (Klein vertices, shells 8 and 8, c = 7) | 4 | √p | 2, 23, 79, 167 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√2) of conductor norm 303439 (Klein vertices, shells 8 and 8, c = -11) | 4 | √p | 2, 23, 79, 167 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√5) of conductor norm 934021 (dodecahedron spin 2, shell H, c = 7) | 4 | √p | 5, 11, 19, 41, 109 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×5 |
| curve over Q(√5) of conductor norm 934021 (dodecahedron spin 2, shell T2, c = 3) | 4 | √p | 5, 11, 19, 41, 109 | SU(2) × SU(2) with the swap | no zero, sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 1122880 (dodecahedron faces, shells T1 and T2, c = 6) | 4 | √p | 2, 5, 11, 29 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 1122880 (dodecahedron spin 2, shell G, c = 6) | 4 | √p | 2, 5, 11, 29 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (dodecahedron) × square net ×4 |
| curve over Q(√5) of conductor norm 1122880 (dodecahedron vertices, shells T1 and T2, c = 8) | 4 | √p | 2, 5, 11, 29 | SU(2) × SU(2) with the swap | zero of order 1, sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 1721995 (dodecahedron spin 2, shell H, c = 8) | 4 | √p | 5, 11, 131, 239 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (dodecahedron) × square net ×5 |
| curve over Q(√5) of conductor norm 1721995 (dodecahedron spin 2, shell T2, c = 4) | 4 | √p | 5, 11, 131, 239 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√7) of conductor norm 56637 (Klein faces, shells 8 and 8, c = 3) | 4 | √p | 2, 3, 7, 29, 31 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√17) of conductor norm 173128 (Klein vertices, shells 7 and 7, c = 9) | 4 | √p | 2, 17, 19, 67 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (Klein's surface) × square net ×7 |
| curve over Q(√5) of conductor norm 2058451 (dodecahedron faces, shells T1 and T2, c = 7) | 4 | √p | 5, 59, 139, 251 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 2058451 (dodecahedron spin 2, shell G, c = 7) | 4 | √p | 5, 59, 139, 251 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (dodecahedron) × square net ×4 |
| curve over Q(√5) of conductor norm 2058451 (dodecahedron vertices, shells T1 and T2, c = 9) | 4 | √p | 5, 59, 139, 251 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√2) of conductor norm 874552 (Klein vertices, shells 6 and 6, c = 11) | 4 | √p | 2, 7, 23, 97 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×6 |
| curve over Q(√2) of conductor norm 874552 (Klein vertices, shells 8 and 8, c = 12) | 4 | √p | 2, 7, 23, 97 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√5) of conductor norm 2982355 (dodecahedron spin 2, shell T2, c = 5) | 4 | √p | 5, 31, 71, 271 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√2) of conductor norm 1247239 (Klein vertices, shells 6 and 6, c = 8) | 4 | √p | 2, 7, 17, 47, 223 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×6 |
| curve over Q(√2) of conductor norm 1247239 (Klein vertices, shells 8 and 8, c = 9) | 4 | √p | 2, 7, 17, 47, 223 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√5) of conductor norm 3539776 (dodecahedron faces, shells T1 and T2, c = 8) | 4 | √p | 2, 5, 19, 41, 71 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 3539776 (dodecahedron spin 2, shell G, c = 8) | 4 | √p | 2, 5, 19, 41, 71 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (dodecahedron) × square net ×4 |
| curve over Q(√5) of conductor norm 3539776 (dodecahedron vertices, shells T1 and T2, c = 10) | 4 | √p | 2, 5, 19, 41, 71 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√7) of conductor norm 125208 (Klein faces, shells 8 and 8, c = 6) | 4 | √p | 2, 3, 7, 37, 47 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√17) of conductor norm 398008 (Klein vertices, shells 7 and 7, c = 6) | 4 | √p | 2, 13, 17, 43, 89 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×7 |
| curve over Q(√5) of conductor norm 4913245 (dodecahedron spin 2, shell T2, c = 6) | 4 | √p | 5, 61, 89, 181 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√2) of conductor norm 2236216 (Klein vertices, shells 6 and 6, c = 9) | 4 | √p | 2, 31, 71, 127 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×6 |
| curve over Q(√2) of conductor norm 2236216 (Klein vertices, shells 8 and 8, c = 10) | 4 | √p | 2, 31, 71, 127 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√5) of conductor norm 5788255 (dodecahedron faces, shells T1 and T2, c = 9) | 4 | √p | 5, 11, 19, 29, 191 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 5788255 (dodecahedron vertices, shells T1 and T2, c = 11) | 4 | √p | 5, 11, 19, 29, 191 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√17) of conductor norm 567736 (Klein vertices, shells 7 and 7, c = 11) | 4 | √p | 2, 13, 17, 53, 103 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×7 |
| curve over Q(√5) of conductor norm 7768321 (dodecahedron spin 2, shell T2, c = 7) | 4 | √p | 5, 11, 19, 31, 109 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 9085120 (dodecahedron faces, shells T1 and T2, c = 10) | 4 | √p | 2, 5, 11, 29, 89 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 9085120 (dodecahedron vertices, shells T1 and T2, c = 12) | 4 | √p | 2, 5, 11, 29, 89 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√17) of conductor norm 829768 (Klein vertices, shells 7 and 7, c = 7) | 4 | √p | 2, 17, 19, 53, 103 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×7 |
| curve over Q(√2) of conductor norm 3786391 (Klein vertices, shells 6 and 6, c = 10) | 4 | √p | 2, 7, 41, 79, 167 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×6 |
| curve over Q(√2) of conductor norm 3786391 (Klein vertices, shells 8 and 8, c = 11) | 4 | √p | 2, 7, 41, 79, 167 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√5) of conductor norm 11866111 (dodecahedron spin 2, shell T2, c = 8) | 4 | √p | 5, 131, 239, 379 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√5) of conductor norm 13781155 (dodecahedron faces, shells T1 and T2, c = 11) | 4 | √p | 5, 79, 139, 251 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√7) of conductor norm 619101 (Klein faces, shells 8 and 8, c = 7) | 4 | √p | 2, 3, 7, 31, 317 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√5) of conductor norm 20307136 (dodecahedron faces, shells T1 and T2, c = 12) | 4 | √p | 2, 5, 41, 71, 109 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (dodecahedron) × square net ×3 |
| curve over Q(√7) of conductor norm 734328 (Klein faces, shells 8 and 8, c = 10) | 4 | √p | 2, 3, 7, 31, 47 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√2) of conductor norm 9526783 (Klein vertices, shells 6 and 6, c = 12) | 4 | √p | 2, 7, 17, 223, 359 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×6 |
| curve over Q(√7) of conductor norm 1043784 (Klein faces, shells 8 and 8, c = 4) | 4 | √p | 2, 3, 7, 19, 109 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√7) of conductor norm 1058463 (Klein faces, shells 8 and 8, c = 11) | 4 | √p | 2, 3, 7, 53, 317 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√17) of conductor norm 4623016 (Klein vertices, shells 7 and 7, c = 10) | 4 | √p | 2, 17, 43, 89, 151 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×7 |
| curve over Q(√7) of conductor norm 1944441 (Klein faces, shells 8 and 8, c = 5) | 4 | √p | 2, 3, 7, 19, 83, 137 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√7) of conductor norm 8797608 (Klein faces, shells 8 and 8, c = 8) | 4 | √p | 2, 3, 7, 19, 59, 109 | SU(2) × SU(2) with the swap | sign + | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√7) of conductor norm 13406409 (Klein faces, shells 8 and 8, c = 9) | 4 | √p | 2, 3, 7, 83, 131, 137 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| curve over Q(√7) of conductor norm 13427928 (Klein faces, shells 8 and 8, c = 12) | 4 | √p | 2, 3, 7, 29, 59, 109 | SU(2) × SU(2) with the swap | sign − | gravity | curved mesh (Klein's surface) × square net ×8 |
| SU(3) background, plane check at E = 1: genus-2 piece, twisted by −3 | 4 | √p |  |  |  | hadronic | SU(3) background, one plane ×2 |
| SU(3) background, plane check at E = 3: genus-2 piece, twisted by −3 | 4 | √p |  |  |  | hadronic | SU(3) background, one plane ×2 |
| SU(3) background, plane check at E = 4: genus-2 piece, twisted by −3 | 4 | √p |  |  |  | hadronic | SU(3) background, one plane ×2 |
| 3.3.49.1-791.1-f | 6 | √p | 7, 113 |  | sign + | gravity | curved mesh (Klein's surface) × square net ×3 |
| 3.3.49.1-889.1-a | 6 | √p | 7, 127 |  | sign + | gravity | curved mesh (Klein's surface) × square net ×3 |
| 3.3.49.1-1763.2-a | 6 | √p | 7, 41, 43 |  | sign − | gravity | curved mesh (Klein's surface) × square net ×3 |
| curve over the cubic field of discriminant 49 of conductor norm 3731 (Klein, spin 1 and its conjugates, c = -4) | 6 | √p | 7, 13, 41 |  | sign − | gravity | curved mesh (Klein's surface) × square net ×3 |
| curve over the cubic field of discriminant 49 of conductor norm 4901 (Klein, spin 1 and its conjugates, c = -5) | 6 | √p | 7, 13, 29 |  | sign + | gravity | curved mesh (Klein's surface) × square net ×3 |
| curve over the cubic field of discriminant 49 of conductor norm 9073 (Klein, spin 1 and its conjugates, c = -2) | 6 | √p | 7, 43, 211 |  | sign − | gravity | curved mesh (Klein's surface) × square net ×3 |
| 3.3.564.1-153.1-d | 6 | √p | 2, 3, 17, 47 |  | sign − | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 49 of conductor norm 48503 (Klein, spin 1 and its conjugates, c = 0) | 6 | √p | 7, 13, 41 |  | sign − | gravity | curved mesh (Klein's surface) × square net ×3 |
| curve over the cubic field of discriminant 49 of conductor norm 86897 (Klein, spin 1 and its conjugates, c = 1) | 6 | √p | 7, 113, 769 |  | sign − | gravity | curved mesh (Klein's surface) × square net ×3 |
| curve over the cubic field of discriminant 564 of conductor norm 657 (N = 9, vertices, three conjugate shells, c = -5) | 6 | √p | 2, 3, 47, 73 |  | sign + | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 564 of conductor norm 936 (N = 9, vertices, three conjugate shells, c = -2) | 6 | √p | 2, 3, 13, 47 |  | sign − | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 49 of conductor norm 131573 (Klein, spin 1 and its conjugates, c = -1) | 6 | √p | 7, 13, 29, 349 |  | sign + | gravity | curved mesh (Klein's surface) × square net ×3 |
| curve over the cubic field of discriminant 49 of conductor norm 133783 (Klein, spin 1 and its conjugates, c = -8) | 6 | √p | 7, 13, 41, 251 |  | sign − | gravity | curved mesh (Klein's surface) × square net ×3 |
| curve over the cubic field of discriminant 49 of conductor norm 160433 (Klein, spin 1 and its conjugates, c = 4) | 6 | √p | 7, 13, 41, 43 |  | sign − | gravity | curved mesh (Klein's surface) × square net ×3 |
| curve over the cubic field of discriminant 49 of conductor norm 224293 (Klein, spin 1 and its conjugates, c = 2) | 6 | √p | 7, 211, 1063 |  | sign + | gravity | curved mesh (Klein's surface) × square net ×3 |
| curve over the cubic field of discriminant 564 of conductor norm 4248 (N = 9, vertices, three conjugate shells, c = -6) | 6 | √p | 2, 3, 47, 59 |  | sign − | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 564 of conductor norm 4392 (N = 9, vertices, three conjugate shells, c = -4) | 6 | √p | 2, 3, 47, 61 |  | sign + | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 564 of conductor norm 5301 (N = 9, vertices, three conjugate shells, c = -3) | 6 | √p | 2, 3, 19, 31, 47 |  | sign + | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 49 of conductor norm 921011 (Klein, spin 1 and its conjugates, c = 3) | 6 | √p | 7, 13, 29, 349 |  | sign + | gravity | curved mesh (Klein's surface) × square net ×3 |
| curve over the cubic field of discriminant 564 of conductor norm 9432 (N = 9, vertices, three conjugate shells, c = 0) | 6 | √p | 2, 3, 47, 131 |  | sign − | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 564 of conductor norm 38223 (N = 9, vertices, three conjugate shells, c = 1) | 6 | √p | 2, 3, 31, 47, 137 |  | sign − | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 564 of conductor norm 91143 (N = 9, vertices, three conjugate shells, c = -7) | 6 | √p | 2, 3, 13, 19, 41, 47 |  | sign − | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 564 of conductor norm 94536 (N = 9, vertices, three conjugate shells, c = 2) | 6 | √p | 2, 3, 13, 47, 101 |  | sign − | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 564 of conductor norm 130509 (N = 9, vertices, three conjugate shells, c = 3) | 6 | √p | 2, 3, 17, 47, 853 |  | sign + | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 564 of conductor norm 557784 (N = 9, vertices, three conjugate shells, c = -8) | 6 | √p | 2, 3, 47, 61, 127 |  | sign − | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 49 of conductor norm 100408139 (Klein, spin 1 and its conjugates, c = 8) | 6 | √p | 7, 13, 41, 43, 337 |  | sign + | gravity | curved mesh (Klein's surface) × square net ×3 |
| curve over the cubic field of discriminant 49 of conductor norm 204468641 (Klein, spin 1 and its conjugates, c = 5) | 6 | √p | 7, 13, 113, 181, 769 |  | sign − | gravity | curved mesh (Klein's surface) × square net ×3 |
| curve over the cubic field of discriminant 564 of conductor norm 1820376 (N = 9, vertices, three conjugate shells, c = 4) | 6 | √p | 2, 3, 47, 131, 193 |  | sign + | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 49 of conductor norm 255970211 (Klein, spin 1 and its conjugates, c = 7) | 6 | √p | 7, 29, 349, 3613 |  | sign − | gravity | curved mesh (Klein's surface) × square net ×3 |
| SU(2) background, block A: genus-3 curve C_M twisted by -3 | 6 | √p |  |  |  | electroweak | SU(2) background, block A ×3 |
| SU(3) background, vertex block at M = 0: a2 plus | 6 | √p | 2, 3, 5, 11 | symplectic |  | hadronic | SU(3) background, vertex block ×4 |
| curve over the cubic field of discriminant 49 of conductor norm 659197127 (Klein, spin 1 and its conjugates, c = 6) | 6 | √p | 7, 211, 1063, 2939 |  | sign + | gravity | curved mesh (Klein's surface) × square net ×3 |
| curve over the cubic field of discriminant 564 of conductor norm 19455507 (N = 9, vertices, three conjugate shells, c = 5) | 6 | √p | 2, 3, 31, 47, 137, 509 |  | sign + | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 564 of conductor norm 34587144 (N = 9, vertices, three conjugate shells, c = 8) | 6 | √p | 2, 3, 19, 47, 131, 193 |  | sign + | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 564 of conductor norm 92928888 (N = 9, vertices, three conjugate shells, c = 6) | 6 | √p | 2, 3, 13, 47, 101, 983 |  | sign − | gravity | curved mesh ({9,3}) × square net ×12 |
| curve over the cubic field of discriminant 564 of conductor norm 107930943 (N = 9, vertices, three conjugate shells, c = 7) | 6 | √p | 2, 3, 17, 47, 827, 853 |  | sign − | gravity | curved mesh ({9,3}) × square net ×12 |

### Size p

| Piece | Count | Size | Bad primes | Group | Centre | Rung | Seen in |
|---|---|---|---|---|---|---|---|
| 8.3.d.a | 2 | p | 2 |  |  | nuclear, room temperature | free field on the 3D mesh; two particles with a contact attraction |
| 12.3.c.a | 2 | p | 2, 3 |  |  | nuclear | two particles with a contact attraction |
| 15.3.d.b | 2 | p | 3, 5 |  |  | 5D mesh | free field on the 5D mesh |
| 16.3.c.a | 2 | p | 2 |  |  | electroweak, nuclear | QED electron, electric flux; two particles with a contact attraction |
| 24.3.h.a | 2 | p | 2, 3 |  |  | 5D mesh, nuclear | 5D cells with the null direction; two particles with a contact attraction |
| 60.3.b.a | 2 | p | 2, 3, 5 |  |  | 5D mesh | free field on the 5D mesh |
| 3D net fcu at t = 1 | 3 | p | 2, 5, 11 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 2 | 3 | p | 2, 3, 5 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 3 | 3 | p | 2, 3, 7 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 4 | 3 | p | 2 | two pieces |  | room temperature | 3D net fcu |
| 3D net fcu at t = 5 | 3 | p | 2, 3, 5, 7 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 6 | 3 | p | 2, 3, 5 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 7 | 3 | p | 2, 5, 7, 11 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 8 | 3 | p | 2, 3 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 9 | 3 | p | 2, 3, 13 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 10 | 3 | p | 2, 5, 7 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 11 | 3 | p | 2, 3, 5, 11 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 13 | 3 | p | 2, 13, 17 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 14 | 3 | p | 2, 3, 7 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 15 | 3 | p | 2, 3, 5, 19 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 17 | 3 | p | 2, 3, 5, 7, 17 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 18 | 3 | p | 2, 3, 11 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 19 | 3 | p | 2, 7, 19, 23 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 20 | 3 | p | 2, 3, 5 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 21 | 3 | p | 2, 3, 5, 7 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 22 | 3 | p | 2, 5, 11, 13 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 23 | 3 | p | 2, 3, 11, 23 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 24 | 3 | p | 2, 3, 7 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 25 | 3 | p | 2, 13, 29 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 26 | 3 | p | 2, 3, 5, 7, 13 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 27 | 3 | p | 2, 3, 5, 31 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 28 | 3 | p | 2, 7 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 29 | 3 | p | 2, 3, 11, 17, 29 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 30 | 3 | p | 2, 3, 5, 17 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 31 | 3 | p | 2, 5, 7, 19, 31 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 32 | 3 | p | 2, 3, 5 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 33 | 3 | p | 2, 3, 7, 11, 37 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 34 | 3 | p | 2, 11, 17, 19 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 35 | 3 | p | 2, 3, 5, 7, 13, 23 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 36 | 3 | p | 2, 3, 5 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = 37 | 3 | p | 2, 37, 41 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = -1 | 3 | p | 2, 3, 13 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = -2 | 3 | p | 2, 7 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = -3 | 3 | p | 2, 3, 5 | two pieces |  | room temperature | 3D net fcu |
| 3D net fcu at t = -5 | 3 | p | 2, 5, 17 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = -6 | 3 | p | 2, 3 | two pieces |  | room temperature | 3D net fcu |
| 3D net fcu at t = -7 | 3 | p | 2, 3, 7, 19 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = -8 | 3 | p | 2, 5 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = -9 | 3 | p | 2, 3, 5, 7 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = -10 | 3 | p | 2, 3, 5, 11 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = -11 | 3 | p | 2, 7, 11, 23 | O(3) |  | room temperature | 3D net fcu |
| 3D net fcu at t = -12 | 3 | p | 2, 3 | two pieces |  | room temperature | 3D net fcu |
| 3D net fcu at t = -13 | 3 | p | 2, 3, 13 | O(3) |  | room temperature | 3D net fcu |
| 3D net pcu at t = 1 | 3 | p | 2, 3, 5, 7 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 3 | 3 | p | 2, 3, 5 | two pieces |  | room temperature | 3D net pcu |
| 3D net pcu at t = 4 | 3 | p | 2, 3, 5 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 5 | 3 | p | 2, 3, 7, 11 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 7 | 3 | p | 2, 5, 13 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 8 | 3 | p | 2, 3, 5, 7 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 9 | 3 | p | 2, 3, 5, 7, 11 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 10 | 3 | p | 2, 3 | two pieces |  | room temperature | 3D net pcu |
| 3D net pcu at t = 11 | 3 | p | 2, 5, 13, 17 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 12 | 3 | p | 2, 3, 5, 7 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 13 | 3 | p | 2, 3, 5, 7, 11, 19 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 14 | 3 | p | 2, 3, 5 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 15 | 3 | p | 2, 3, 7, 13, 17 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 16 | 3 | p | 2, 5, 7, 11 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 17 | 3 | p | 2, 3, 5, 11, 19, 23 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 18 | 3 | p | 2, 3, 5 | two pieces |  | room temperature | 3D net pcu |
| 3D net pcu at t = 19 | 3 | p | 2, 3, 7, 13, 17 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 20 | 3 | p | 2, 7, 11, 13 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 21 | 3 | p | 2, 3, 5, 19, 23 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 22 | 3 | p | 2, 3, 5, 7 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 23 | 3 | p | 2, 3, 7, 17, 29 | O(3) |  | room temperature | 3D net pcu |
| 3D net pcu at t = 24 | 3 | p | 2, 3, 5, 11, 13 | O(3) |  | room temperature | 3D net pcu |
| symmetric square of 17.a | 3 | p | 17 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 20.a | 3 | p | 5 | O(3) |  | room temperature | 3D net fcu |
| symmetric square of 36.a | 3 | p |  | two pieces |  | room temperature | 3D net pcu |
| symmetric square of 36.a, twisted by chi_D with D = 12 | 3 | p | 2, 3 | two pieces |  | room temperature | 3D net bcu |
| symmetric square of 36.a, twisted by chi_D with D = -3 | 3 | p | 2, 3 | two pieces |  | room temperature | 3D net bcu |
| symmetric square of 40.a | 3 | p | 2, 5 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 49.a, twisted by chi_D with D = -7 | 3 | p | 7 | two pieces |  | room temperature | 3D net bcu |
| symmetric square of 300.a, twisted by chi_D with D = 5 | 3 | p | 2, 3, 5 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 768.g, twisted by chi_D with D = 8 | 3 | p | 2, 3 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 867.a, twisted by chi_D with D = 17 | 3 | p | 3, 17 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 1176.b, twisted by chi_D with D = -7 | 3 | p | 2, 3, 7 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 1575.d, twisted by chi_D with D = -15 | 3 | p | 3, 5, 7 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 1800.d, twisted by chi_D with D = -15 | 3 | p | 2, 3, 5 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 7605.b, twisted by chi_D with D = -39 | 3 | p | 3, 5, 13 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 8820.m, twisted by chi_D with D = 21 | 3 | p | 2, 3, 5, 7 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 9075.c, twisted by chi_D with D = -55 | 3 | p | 3, 5, 11 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 20691.n, twisted by chi_D with D = 33 | 3 | p | 3, 11, 19 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 35739.d, twisted by chi_D with D = 57 | 3 | p | 3, 11, 19 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 60984.bg, twisted by chi_D with D = 33 | 3 | p | 2, 3, 7, 11 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 101400.d, twisted by chi_D with D = 65 | 3 | p | 2, 3, 5, 13 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 143325.cc, twisted by chi_D with D = 105 | 3 | p | 3, 5, 7, 13 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of 388815.q, twisted by chi_D with D = 161 | 3 | p | 3, 5, 7, 23 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of the curve with j = 25625808/121, twisted by chi_D with D = 105 | 3 | p | 2, 3, 5, 7, 11 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of the curve with j = 76765625/441, twisted by chi_D with D = 377 | 3 | p | 3, 7, 13, 29 | O(3) |  | room temperature | 3D net bcu |
| symmetric square of the curve with j = 135005697/529, twisted by chi_D with D = 465 | 3 | p | 3, 5, 23, 31 | O(3) |  | room temperature | 3D net bcu |

### Size p^(3/2)

| Piece | Count | Size | Bad primes | Group | Centre | Rung | Seen in |
|---|---|---|---|---|---|---|---|
| 6.4.a.a | 2 | p^(3/2) | 2, 3 |  | no zero, sign + | electroweak, nuclear | electroweak vacuum, photon; QED free electron; two particles with a contact attraction |
| 8.4.a.a | 2 | p^(3/2) | 2 |  |  | electroweak, nuclear | electroweak vacuum; two particles with a contact attraction |
| 12.4.a.a | 2 | p^(3/2) | 2, 3 |  |  | electroweak, nuclear | electroweak vacuum; QED free electron; two particles with a contact attraction |
| 96.4.a.b | 2 | p^(3/2) | 2, 3 |  | zero of order 1, sign − | electroweak | SU(2) background, block A |
| free 4D field at M = 1 | 4 | p^(3/2) | 3, 5, 7 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 24 | 4 | p^(3/2) | 2, 3, 5, 7 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 5 | 4 | p^(3/2) | 3, 5, 13 | USp(4) | no zero, sign + | electroweak | electroweak vacuum; QED free electron |
| free 4D field at M = 16 | 4 | p^(3/2) | 2, 3, 5 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 12 | 4 | p^(3/2) | 2, 3, 5 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 3 | 4 | p^(3/2) | 3, 5, 7, 11 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 2 | 4 | p^(3/2) | 2, 3, 5 | USp(4) | no zero, sign + | electroweak, nuclear | electroweak vacuum; two free particles on the 4D mesh ×20 |
| free 4D field at M = 40 | 4 | p^(3/2) | 2, 3, 5, 11 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 9 | 4 | p^(3/2) | 3, 5, 13, 17 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 6 | 4 | p^(3/2) | 2, 3, 5, 7 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 7 | 4 | p^(3/2) | 3, 5, 7, 11 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 32 | 4 | p^(3/2) | 2, 3, 5, 7 | USp(4) | no zero, sign + | electroweak | electroweak vacuum, Higgs |
| free 4D field at M = 10 | 4 | p^(3/2) | 2, 3, 5, 7 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 56 | 4 | p^(3/2) | 2, 3, 5, 7, 13 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 72 | 4 | p^(3/2) | 2, 3, 5, 17, 19 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 20 | 4 | p^(3/2) | 2, 3, 5, 7 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 28 | 4 | p^(3/2) | 2, 3, 5, 7 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 11 | 4 | p^(3/2) | 3, 5, 7, 11, 19 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 13 | 4 | p^(3/2) | 3, 5, 7, 13, 17 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 17 | 4 | p^(3/2) | 3, 5, 7, 13, 17 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 36 | 4 | p^(3/2) | 2, 3, 5, 7, 11 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 14 | 4 | p^(3/2) | 2, 3, 5, 7, 11 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 19 | 4 | p^(3/2) | 3, 5, 11, 19, 23 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 48 | 4 | p^(3/2) | 2, 3, 5, 7, 11, 13 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 44 | 4 | p^(3/2) | 2, 3, 5, 11, 13 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 18 | 4 | p^(3/2) | 2, 3, 5, 7, 11, 13 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum, W |
| free 4D field at M = 15 | 4 | p^(3/2) | 3, 5, 7, 11, 19, 23 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 23 | 4 | p^(3/2) | 3, 5, 19, 23, 31 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 21 | 4 | p^(3/2) | 3, 5, 7, 13, 17, 29 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum, Z |
| free 4D field at M = 80 | 4 | p^(3/2) | 2, 3, 5, 7, 11, 19 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 27 | 4 | p^(3/2) | 3, 5, 7, 19, 23, 31 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 22 | 4 | p^(3/2) | 2, 3, 5, 7, 11, 13 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 60 | 4 | p^(3/2) | 2, 3, 5, 7, 13, 17 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 25 | 4 | p^(3/2) | 3, 5, 7, 11, 17, 29 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 52 | 4 | p^(3/2) | 2, 3, 5, 7, 11, 13 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 31 | 4 | p^(3/2) | 3, 5, 7, 13, 23, 31 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 26 | 4 | p^(3/2) | 2, 3, 5, 11, 13, 17 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 29 | 4 | p^(3/2) | 3, 5, 7, 11, 29, 37 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 46 | 4 | p^(3/2) | 2, 3, 5, 7, 19, 23 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 41 | 4 | p^(3/2) | 3, 5, 7, 11, 37, 41 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 35 | 4 | p^(3/2) | 3, 5, 7, 13, 31, 43 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 33 | 4 | p^(3/2) | 3, 5, 11, 29, 37, 41 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 45 | 4 | p^(3/2) | 3, 5, 7, 37, 41, 53 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 37 | 4 | p^(3/2) | 3, 5, 11, 29, 37, 41 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 30 | 4 | p^(3/2) | 2, 3, 5, 11, 13, 17, 19 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 42 | 4 | p^(3/2) | 2, 3, 5, 7, 17, 19, 23 | USp(4) | no zero, sign + | electroweak | electroweak vacuum |
| free 4D field at M = 34 | 4 | p^(3/2) | 2, 3, 5, 7, 13, 17, 19 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 38 | 4 | p^(3/2) | 2, 3, 5, 7, 17, 19, 23 | USp(4) | zero of order 1, sign − | electroweak | electroweak vacuum |
| free 4D field at M = 39 | 4 | p^(3/2) | 3, 5, 7, 13, 31, 43, 47 | USp(4) | zero of order 2, sign + | electroweak | electroweak vacuum |
| 5D cells with the null direction, branch (ii) at M = 6 | 4 | p^(3/2) |  |  |  | 5D mesh | 5D cells with the null direction |
| SU(2) background, block B: W | 4 | p^(3/2) |  |  |  | electroweak | SU(2) background, block B |
| 5D cells with the null direction, branch (ii) at M = 0 | 6 | p^(3/2) |  |  |  | 5D mesh | 5D cells with the null direction |
| SU(3) background, vertex block at M = 0: a0 plus | 6 | p^(3/2) | 2, 3, 5, 11 | symplectic |  | hadronic | SU(3) background, vertex block |
| SU(3) background, vertex block at M = 0: a0 minus | 10 | p^(3/2) | 2, 3, 5, 11 | symplectic |  | hadronic | SU(3) background, vertex block |
| SU(3) background, vertex block at M = 0: a2 minus | 10 | p^(3/2) | 2, 3, 5, 11 | symplectic |  | hadronic | SU(3) background, vertex block ×4 |
| electron in half flux (electric) at m = 1 | 10 | p^(3/2) | 2, 3, 5, 7, 11, 17, 29 | not determined |  | electroweak | QED electron, electric flux |
| electron in half flux (magnetic) at m = 1 | 12 | p^(3/2) | 2, 3, 7, 11, 13, 17, 23, 73 | not determined |  | electroweak | QED electron, magnetic flux |
| electron in half flux (both) at m = 1 | 16 expected | p^(3/2) | 2, 3, 5, 7, 13, 17, 37, 41, 53, 569 |  |  | electroweak | QED electron, both flux |

### Size p²

| Piece | Count | Size | Bad primes | Group | Centre | Rung | Seen in |
|---|---|---|---|---|---|---|---|
| free 5D field at M = 6 (massless point) | 4 | p² | 2, 3 |  | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 10 (massless point) | 4 | p² | 2, 3, 5 |  | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 2 (massless point) | 4 | p² | 2, 3 |  | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 1 | 5 | p² | 3, 5, 7, 11 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 3 | 5 | p² | 3, 5, 7, 13 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 7 | 5 | p² | 3, 5, 13, 17 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 8 | 5 | p² | 2, 3, 5, 7 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 26 | 5 | p² | 2, 3, 5, 7 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 14 | 5 | p² | 2, 3, 5 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 5 | 5 | p² | 3, 5, 7, 11 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 4 | 5 | p² | 2, 3, 5, 7 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 18 | 5 | p² | 2, 3, 5, 7 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 11 | 5 | p² | 3, 5, 7, 13, 17 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 15 | 5 | p² | 3, 5, 7, 13, 17 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 5/2 | 5 | p² | 2, 3, 5, 7, 17 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 13/2 | 5 | p² | 2, 3, 7, 11, 17 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 9 | 5 | p² | 3, 5, 7, 11, 19 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 12 | 5 | p² | 2, 3, 5, 7, 11 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 22 | 5 | p² | 2, 3, 5, 7 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 19 | 5 | p² | 3, 7, 13, 17, 29 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 30 | 5 | p² | 2, 3, 5, 7 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 19/3 | 5 | p² | 3, 11, 13, 37 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 34 | 5 | p² | 2, 3, 5, 7, 11 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 16 | 5 | p² | 2, 3, 5, 7, 11, 13 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 13 | 5 | p² | 3, 5, 7, 11, 19, 23 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 17 | 5 | p² | 3, 5, 7, 11, 19, 23 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 23 | 5 | p² | 3, 7, 11, 13, 17, 29 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 20 | 5 | p² | 2, 3, 5, 7, 11, 13 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 21 | 5 | p² | 3, 5, 11, 19, 23, 31 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 35 | 5 | p² | 3, 5, 11, 29, 37, 41 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |
| free 5D field at M = 39 | 5 | p² | 3, 5, 11, 29, 37, 41 | O(5) | no zero, sign + | 5D mesh | free field on the 5D mesh |

### Size p^(5/2)

| Piece | Count | Size | Bad primes | Group | Centre | Rung | Seen in |
|---|---|---|---|---|---|---|---|
| 6.6.a.a | 2 | p^(5/2) | 2, 3 |  |  | nuclear | two particles with a contact attraction |
| 24.6.a.a | 2 | p^(5/2) | 2, 3 |  |  | nuclear | two particles with a contact attraction |
| 6D band edge (threshold of the free pair on the 3D mesh) | 4 | p^(5/2) | 2, 3, 5 |  | zero of order 1 at s = 3, sign − | nuclear | two particles with a contact attraction |
| free 6D field at E | 6 | p^(5/2) | 2, 3, 5, 7 and the primes of E(E^2-16)(E^2-64)(E^2-144) |  |  | nuclear | two free particles on the 4D mesh ×7 |

### Size p^(7/2)

| Piece | Count | Size | Bad primes | Group | Centre | Rung | Seen in |
|---|---|---|---|---|---|---|---|
| 8D band centre, the further piece | 4 | p^(7/2) |  |  |  | nuclear | two particles with a contact attraction |
| 8D band edge (threshold of the free pair on the 4D mesh) | 6 | p^(7/2) | 2, 3, 5, 7 |  | zero of order 1 at s = 4, sign − | nuclear | two particles with a contact attraction |
| free pair on the 4D mesh at E (free 8D field) | 8 | p^(7/2) | 2, 3, 5, 7 and the primes of E(E^2-16)(E^2-64)(E^2-144)(E^2-256) |  |  | nuclear | two free particles on the 4D mesh |

### Size not determined

| Piece | Count | Size | Bad primes | Group | Centre | Rung | Seen in |
|---|---|---|---|---|---|---|---|
| SU(2) background, block A: six numbers of T+ | 6 | not determined |  |  |  | electroweak | SU(2) background, block A ×3 |
| SU(2) background, block B: T[1][1] | 6 | not determined |  |  |  | electroweak | SU(2) background, block B ×3 |
| SU(2) background, block B: six numbers of T+ | 6 | not determined |  |  |  | electroweak | SU(2) background, block B ×3 |
| SU(2) background, block A: T- | at most 19 | not determined |  |  |  | electroweak | SU(2) background, block A ×3 |
| SU(2) background, block A: T_sgn | at most 25 | not determined |  |  |  | electroweak | SU(2) background, block A |
| SU(2) background, block A: T_std | at most 22 | not determined |  |  |  | electroweak | SU(2) background, block A ×2 |
| SU(2) background, block B: T- | at most 19 | not determined |  |  |  | electroweak | SU(2) background, block B ×3 |
| SU(2) background, block B: T_sgn | at most 29 | not determined |  |  |  | electroweak | SU(2) background, block B |
| SU(2) background, block B: T_std | at most 24 | not determined |  |  |  | electroweak | SU(2) background, block B ×2 |

## Notes

A piece without a label is above the range of the LMFDB, was searched for there and not found, or was
not identified. The reason for each is in [cards.json](cards.json). Further notes follow.

| Piece | Note |
|---|---|
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = -2 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = -8 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = 6 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = -9 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = 0 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = -3 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = -5 | one of 1595.1.e.a, 1595.1.e.b |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = -5 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = -3 | one of 2755.1.b.a, 2755.1.b.b |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = -6 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = 2 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = -7 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = -8 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = -9 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = 1 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = -1 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = 2 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = 0 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = 3 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = 1 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = 4 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = 3 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = 5 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = 4 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 2 x 2 and 2' x 2', c1 = 6 | even (both shells outside their bands); not in the LMFDB |
| 600-cell × time, shells 3 x 3 and 3' x 3', c1 = 5 | even (both shells outside their bands); not in the LMFDB |
| 768.2.c.a | the label is fixed up to a twist |
| 1872.d | one curve of the family E_M: y^2=((x-M)^2-4)(x^2-48) |
| 4400.c | one curve of the family E_M: y^2=((x-M)^2-4)(x^2-80) |
| 5152.e | one curve of the family E0_M: y^2=-(x^2-8)((x-M)^2-4) |
| 5472.g | one curve of the family E0_M: y^2=-(x^2-24)((x-M)^2-4) |
| 2.2.5.1-31.1-a | a curve over Q(√5) with conductor of norm 31 |
| 2.2.5.1-145.1-b | a curve over Q(√5) with conductor of norm 145 |
| 2.2.17.1-16.4-a | a curve over Q(√17) with conductor of norm 16 |
| 2.2.17.1-17.1-a | a curve over Q(√17) with conductor of norm 17 |
| 2.2.5.1-205.1-b | a curve over Q(√5) with conductor of norm 205 |
| 2.2.5.1-209.1-c | a curve over Q(√5) with conductor of norm 209 |
| 2.2.5.1-320.1-b | a curve over Q(√5) with conductor of norm 320 |
| 2.2.8.1-136.1-b | a curve over Q(√2) with conductor of norm 136 |
| 2.2.8.1-161.2-a | a curve over Q(√2) with conductor of norm 161 |
| 2.2.5.1-605.1-a | a curve over Q(√5) with conductor of norm 605 |
| 2.2.5.1-605.1-c | a curve over Q(√5) with conductor of norm 605 |
| 2.2.5.1-704.1-e | a curve over Q(√5) with conductor of norm 704 |
| 2.2.8.1-329.2-a | a curve over Q(√2) with conductor of norm 329 |
| 2.2.8.1-392.1-b | a curve over Q(√2) with conductor of norm 392 |
| 2.2.17.1-104.5-a | a curve over Q(√17) with conductor of norm 104 |
| 2.2.17.1-104.6-c | a curve over Q(√17) with conductor of norm 104 |
| 2.2.5.1-1349.1-a | a curve over Q(√5) with conductor of norm 1349 |
| 2.2.17.1-152.6-b | a curve over Q(√17) with conductor of norm 152 |
| 2.2.28.1-63.1-a | a curve over Q(√7) with conductor of norm 63 |
| 2.2.28.1-72.1-a | a curve over Q(√7) with conductor of norm 72 |
| 2.2.17.1-208.8-c | a curve over Q(√17) with conductor of norm 208 |
| 2.2.8.1-952.2-a | a curve over Q(√2) with conductor of norm 952 |
| 2.2.5.1-2581.1-a | a curve over Q(√5) with conductor of norm 2581 |
| 2.2.5.1-2945.2-b | a curve over Q(√5) with conductor of norm 2945 |
| 2.2.5.1-3245.1-a | a curve over Q(√5) with conductor of norm 3245 |
| 2.2.8.1-1736.2-d | a curve over Q(√2) with conductor of norm 1736 |
| 2.2.8.1-1817.1-b | a curve over Q(√2) with conductor of norm 1817 |
| curve over Q(√5) of conductor norm 6080 (dodecahedron faces, shells T1 and T2, c = 0) | a curve over Q(√5) with conductor of norm 6080; no label in the LMFDB |
| curve over Q(√5) of conductor norm 6080 (dodecahedron faces, shells T1 and T2, c = -10) | a curve over Q(√5) with conductor of norm 6080; no label in the LMFDB |
| curve over Q(√5) of conductor norm 6080 (dodecahedron spin 2, shell G, c = 0) | a curve over Q(√5) with conductor of norm 6080; no label in the LMFDB |
| curve over Q(√5) of conductor norm 6080 (dodecahedron spin 2, shell G, c = -10) | a curve over Q(√5) with conductor of norm 6080; no label in the LMFDB |
| curve over Q(√5) of conductor norm 6080 (dodecahedron vertices, shells T1 and T2, c = 2) | a curve over Q(√5) with conductor of norm 6080; no label in the LMFDB |
| curve over Q(√5) of conductor norm 6080 (dodecahedron vertices, shells T1 and T2, c = -8) | a curve over Q(√5) with conductor of norm 6080; no label in the LMFDB |
| 2.2.28.1-261.1-c | a curve over Q(√7) with conductor of norm 261 |
| 2.2.28.1-504.1-j | a curve over Q(√7) with conductor of norm 504 |
| curve over Q(√17) of conductor norm 1534 (Klein vertices, shells 7 and 7, c = 8) | a curve over Q(√17) with conductor of norm 1534; no label in the LMFDB |
| curve over Q(√5) of conductor norm 20416 (dodecahedron faces, shells T1 and T2, c = 2) | a curve over Q(√5) with conductor of norm 20416; no label in the LMFDB |
| curve over Q(√5) of conductor norm 20416 (dodecahedron faces, shells T1 and T2, c = -12) | a curve over Q(√5) with conductor of norm 20416; no label in the LMFDB |
| curve over Q(√5) of conductor norm 20416 (dodecahedron spin 2, shell G, c = 2) | a curve over Q(√5) with conductor of norm 20416; no label in the LMFDB |
| curve over Q(√5) of conductor norm 20416 (dodecahedron vertices, shells T1 and T2, c = 4) | a curve over Q(√5) with conductor of norm 20416; no label in the LMFDB |
| curve over Q(√5) of conductor norm 20416 (dodecahedron vertices, shells T1 and T2, c = -10) | a curve over Q(√5) with conductor of norm 20416; no label in the LMFDB |
| curve over Q(√5) of conductor norm 22345 (dodecahedron spin 2, shell H, c = 3) | a curve over Q(√5) with conductor of norm 22345; no label in the LMFDB |
| curve over Q(√5) of conductor norm 22345 (dodecahedron spin 2, shell H, c = -10) | a curve over Q(√5) with conductor of norm 22345; no label in the LMFDB |
| curve over Q(√5) of conductor norm 22345 (dodecahedron spin 2, shell T2, c = -1) | a curve over Q(√5) with conductor of norm 22345; no label in the LMFDB |
| curve over Q(√7) of conductor norm 1197 (Klein faces, shells 8 and 8, c = -3) | a curve over Q(√7) with conductor of norm 1197; no label in the LMFDB |
| curve over Q(√7) of conductor norm 1197 (Klein faces, shells 8 and 8, c = -11) | a curve over Q(√7) with conductor of norm 1197; no label in the LMFDB |
| curve over Q(√17) of conductor norm 4472 (Klein vertices, shells 7 and 7, c = 2) | a curve over Q(√17) with conductor of norm 4472; no label in the LMFDB |
| curve over Q(√17) of conductor norm 4472 (Klein vertices, shells 7 and 7, c = -9) | a curve over Q(√17) with conductor of norm 4472; no label in the LMFDB |
| curve over Q(√17) of conductor norm 5168 (Klein vertices, shells 7 and 7, c = 5) | a curve over Q(√17) with conductor of norm 5168; no label in the LMFDB |
| curve over Q(√17) of conductor norm 5168 (Klein vertices, shells 7 and 7, c = -12) | a curve over Q(√17) with conductor of norm 5168; no label in the LMFDB |
| curve over Q(√5) of conductor norm 79255 (dodecahedron spin 2, shell H, c = 4) | a curve over Q(√5) with conductor of norm 79255; no label in the LMFDB |
| curve over Q(√5) of conductor norm 79255 (dodecahedron spin 2, shell T2, c = 0) | a curve over Q(√5) with conductor of norm 79255; no label in the LMFDB |
| curve over Q(√7) of conductor norm 2664 (Klein faces, shells 8 and 8, c = 2) | a curve over Q(√7) with conductor of norm 2664; no label in the LMFDB |
| curve over Q(√7) of conductor norm 2664 (Klein faces, shells 8 and 8, c = -2) | a curve over Q(√7) with conductor of norm 2664; no label in the LMFDB |
| curve over Q(√7) of conductor norm 2664 (Klein faces, shells 8 and 8, c = -12) | a curve over Q(√7) with conductor of norm 2664; no label in the LMFDB |
| curve over Q(√5) of conductor norm 90211 (dodecahedron faces, shells T1 and T2, c = 3) | a curve over Q(√5) with conductor of norm 90211; no label in the LMFDB |
| curve over Q(√5) of conductor norm 90211 (dodecahedron spin 2, shell G, c = 3) | a curve over Q(√5) with conductor of norm 90211; no label in the LMFDB |
| curve over Q(√5) of conductor norm 90211 (dodecahedron vertices, shells T1 and T2, c = 5) | a curve over Q(√5) with conductor of norm 90211; no label in the LMFDB |
| curve over Q(√5) of conductor norm 90211 (dodecahedron vertices, shells T1 and T2, c = -11) | a curve over Q(√5) with conductor of norm 90211; no label in the LMFDB |
| curve over Q(√17) of conductor norm 8056 (Klein vertices, shells 7 and 7, c = 3) | a curve over Q(√17) with conductor of norm 8056; no label in the LMFDB |
| curve over Q(√17) of conductor norm 8056 (Klein vertices, shells 7 and 7, c = -10) | a curve over Q(√17) with conductor of norm 8056; no label in the LMFDB |
| curve over Q(√2) of conductor norm 39151 (Klein vertices, shells 6 and 6, c = 4) | a curve over Q(√2) with conductor of norm 39151; no label in the LMFDB |
| curve over Q(√2) of conductor norm 39151 (Klein vertices, shells 6 and 6, c = -10) | a curve over Q(√2) with conductor of norm 39151; no label in the LMFDB |
| curve over Q(√2) of conductor norm 39151 (Klein vertices, shells 8 and 8, c = 5) | a curve over Q(√2) with conductor of norm 39151; no label in the LMFDB |
| curve over Q(√2) of conductor norm 39151 (Klein vertices, shells 8 and 8, c = -9) | a curve over Q(√2) with conductor of norm 39151; no label in the LMFDB |
| curve over Q(√5) of conductor norm 209095 (dodecahedron spin 2, shell H, c = 5) | a curve over Q(√5) with conductor of norm 209095; no label in the LMFDB |
| curve over Q(√5) of conductor norm 209095 (dodecahedron spin 2, shell T2, c = 1) | a curve over Q(√5) with conductor of norm 209095; no label in the LMFDB |
| curve over Q(√2) of conductor norm 92344 (Klein vertices, shells 6 and 6, c = 7) | a curve over Q(√2) with conductor of norm 92344; no label in the LMFDB |
| curve over Q(√2) of conductor norm 92344 (Klein vertices, shells 8 and 8, c = 8) | a curve over Q(√2) with conductor of norm 92344; no label in the LMFDB |
| curve over Q(√2) of conductor norm 92344 (Klein vertices, shells 8 and 8, c = -12) | a curve over Q(√2) with conductor of norm 92344; no label in the LMFDB |
| curve over Q(√5) of conductor norm 249280 (dodecahedron faces, shells T1 and T2, c = 4) | a curve over Q(√5) with conductor of norm 249280; no label in the LMFDB |
| curve over Q(√5) of conductor norm 249280 (dodecahedron spin 2, shell G, c = 4) | a curve over Q(√5) with conductor of norm 249280; no label in the LMFDB |
| curve over Q(√5) of conductor norm 249280 (dodecahedron vertices, shells T1 and T2, c = 6) | a curve over Q(√5) with conductor of norm 249280; no label in the LMFDB |
| curve over Q(√5) of conductor norm 249280 (dodecahedron vertices, shells T1 and T2, c = -12) | a curve over Q(√5) with conductor of norm 249280; no label in the LMFDB |
| curve over Q(√7) of conductor norm 8091 (Klein faces, shells 8 and 8, c = -1) | a curve over Q(√7) with conductor of norm 8091; no label in the LMFDB |
| curve over Q(√7) of conductor norm 9576 (Klein faces, shells 8 and 8, c = 0) | a curve over Q(√7) with conductor of norm 9576; no label in the LMFDB |
| curve over Q(√2) of conductor norm 123256 (Klein vertices, shells 6 and 6, c = 5) | a curve over Q(√2) with conductor of norm 123256; no label in the LMFDB |
| curve over Q(√2) of conductor norm 123256 (Klein vertices, shells 6 and 6, c = -11) | a curve over Q(√2) with conductor of norm 123256; no label in the LMFDB |
| curve over Q(√2) of conductor norm 123256 (Klein vertices, shells 8 and 8, c = 6) | a curve over Q(√2) with conductor of norm 123256; no label in the LMFDB |
| curve over Q(√2) of conductor norm 123256 (Klein vertices, shells 8 and 8, c = -10) | a curve over Q(√2) with conductor of norm 123256; no label in the LMFDB |
| curve over Q(√5) of conductor norm 467161 (dodecahedron spin 2, shell H, c = 6) | a curve over Q(√5) with conductor of norm 467161; no label in the LMFDB |
| curve over Q(√5) of conductor norm 467161 (dodecahedron spin 2, shell T2, c = 2) | a curve over Q(√5) with conductor of norm 467161; no label in the LMFDB |
| curve over Q(√17) of conductor norm 44368 (Klein vertices, shells 7 and 7, c = 12) | a curve over Q(√17) with conductor of norm 44368; no label in the LMFDB |
| curve over Q(√5) of conductor norm 562495 (dodecahedron faces, shells T1 and T2, c = 5) | a curve over Q(√5) with conductor of norm 562495; no label in the LMFDB |
| curve over Q(√5) of conductor norm 562495 (dodecahedron spin 2, shell G, c = 5) | a curve over Q(√5) with conductor of norm 562495; no label in the LMFDB |
| curve over Q(√5) of conductor norm 562495 (dodecahedron vertices, shells T1 and T2, c = 7) | a curve over Q(√5) with conductor of norm 562495; no label in the LMFDB |
| curve over Q(√7) of conductor norm 23427 (Klein faces, shells 8 and 8, c = 1) | a curve over Q(√7) with conductor of norm 23427; no label in the LMFDB |
| curve over Q(√2) of conductor norm 303439 (Klein vertices, shells 6 and 6, c = 6) | a curve over Q(√2) with conductor of norm 303439; no label in the LMFDB |
| curve over Q(√2) of conductor norm 303439 (Klein vertices, shells 6 and 6, c = -12) | a curve over Q(√2) with conductor of norm 303439; no label in the LMFDB |
| curve over Q(√2) of conductor norm 303439 (Klein vertices, shells 8 and 8, c = 7) | a curve over Q(√2) with conductor of norm 303439; no label in the LMFDB |
| curve over Q(√2) of conductor norm 303439 (Klein vertices, shells 8 and 8, c = -11) | a curve over Q(√2) with conductor of norm 303439; no label in the LMFDB |
| curve over Q(√5) of conductor norm 934021 (dodecahedron spin 2, shell H, c = 7) | a curve over Q(√5) with conductor of norm 934021; no label in the LMFDB |
| curve over Q(√5) of conductor norm 934021 (dodecahedron spin 2, shell T2, c = 3) | a curve over Q(√5) with conductor of norm 934021; no label in the LMFDB |
| curve over Q(√5) of conductor norm 1122880 (dodecahedron faces, shells T1 and T2, c = 6) | a curve over Q(√5) with conductor of norm 1122880; no label in the LMFDB |
| curve over Q(√5) of conductor norm 1122880 (dodecahedron spin 2, shell G, c = 6) | a curve over Q(√5) with conductor of norm 1122880; no label in the LMFDB |
| curve over Q(√5) of conductor norm 1122880 (dodecahedron vertices, shells T1 and T2, c = 8) | a curve over Q(√5) with conductor of norm 1122880; no label in the LMFDB |
| curve over Q(√5) of conductor norm 1721995 (dodecahedron spin 2, shell H, c = 8) | a curve over Q(√5) with conductor of norm 1721995; no label in the LMFDB |
| curve over Q(√5) of conductor norm 1721995 (dodecahedron spin 2, shell T2, c = 4) | a curve over Q(√5) with conductor of norm 1721995; no label in the LMFDB |
| curve over Q(√7) of conductor norm 56637 (Klein faces, shells 8 and 8, c = 3) | a curve over Q(√7) with conductor of norm 56637; no label in the LMFDB |
| curve over Q(√17) of conductor norm 173128 (Klein vertices, shells 7 and 7, c = 9) | a curve over Q(√17) with conductor of norm 173128; no label in the LMFDB |
| curve over Q(√5) of conductor norm 2058451 (dodecahedron faces, shells T1 and T2, c = 7) | a curve over Q(√5) with conductor of norm 2058451; no label in the LMFDB |
| curve over Q(√5) of conductor norm 2058451 (dodecahedron spin 2, shell G, c = 7) | a curve over Q(√5) with conductor of norm 2058451; no label in the LMFDB |
| curve over Q(√5) of conductor norm 2058451 (dodecahedron vertices, shells T1 and T2, c = 9) | a curve over Q(√5) with conductor of norm 2058451; no label in the LMFDB |
| curve over Q(√2) of conductor norm 874552 (Klein vertices, shells 6 and 6, c = 11) | a curve over Q(√2) with conductor of norm 874552; no label in the LMFDB |
| curve over Q(√2) of conductor norm 874552 (Klein vertices, shells 8 and 8, c = 12) | a curve over Q(√2) with conductor of norm 874552; no label in the LMFDB |
| curve over Q(√5) of conductor norm 2982355 (dodecahedron spin 2, shell T2, c = 5) | a curve over Q(√5) with conductor of norm 2982355; no label in the LMFDB |
| curve over Q(√2) of conductor norm 1247239 (Klein vertices, shells 6 and 6, c = 8) | a curve over Q(√2) with conductor of norm 1247239; no label in the LMFDB |
| curve over Q(√2) of conductor norm 1247239 (Klein vertices, shells 8 and 8, c = 9) | a curve over Q(√2) with conductor of norm 1247239; no label in the LMFDB |
| curve over Q(√5) of conductor norm 3539776 (dodecahedron faces, shells T1 and T2, c = 8) | a curve over Q(√5) with conductor of norm 3539776; no label in the LMFDB |
| curve over Q(√5) of conductor norm 3539776 (dodecahedron spin 2, shell G, c = 8) | a curve over Q(√5) with conductor of norm 3539776; no label in the LMFDB |
| curve over Q(√5) of conductor norm 3539776 (dodecahedron vertices, shells T1 and T2, c = 10) | a curve over Q(√5) with conductor of norm 3539776; no label in the LMFDB |
| curve over Q(√7) of conductor norm 125208 (Klein faces, shells 8 and 8, c = 6) | a curve over Q(√7) with conductor of norm 125208; no label in the LMFDB |
| curve over Q(√17) of conductor norm 398008 (Klein vertices, shells 7 and 7, c = 6) | a curve over Q(√17) with conductor of norm 398008; no label in the LMFDB |
| curve over Q(√5) of conductor norm 4913245 (dodecahedron spin 2, shell T2, c = 6) | a curve over Q(√5) with conductor of norm 4913245; no label in the LMFDB |
| curve over Q(√2) of conductor norm 2236216 (Klein vertices, shells 6 and 6, c = 9) | a curve over Q(√2) with conductor of norm 2236216; no label in the LMFDB |
| curve over Q(√2) of conductor norm 2236216 (Klein vertices, shells 8 and 8, c = 10) | a curve over Q(√2) with conductor of norm 2236216; no label in the LMFDB |
| curve over Q(√5) of conductor norm 5788255 (dodecahedron faces, shells T1 and T2, c = 9) | a curve over Q(√5) with conductor of norm 5788255; no label in the LMFDB |
| curve over Q(√5) of conductor norm 5788255 (dodecahedron vertices, shells T1 and T2, c = 11) | a curve over Q(√5) with conductor of norm 5788255; no label in the LMFDB |
| curve over Q(√17) of conductor norm 567736 (Klein vertices, shells 7 and 7, c = 11) | a curve over Q(√17) with conductor of norm 567736; no label in the LMFDB |
| curve over Q(√5) of conductor norm 7768321 (dodecahedron spin 2, shell T2, c = 7) | a curve over Q(√5) with conductor of norm 7768321; no label in the LMFDB |
| curve over Q(√5) of conductor norm 9085120 (dodecahedron faces, shells T1 and T2, c = 10) | a curve over Q(√5) with conductor of norm 9085120; no label in the LMFDB |
| curve over Q(√5) of conductor norm 9085120 (dodecahedron vertices, shells T1 and T2, c = 12) | a curve over Q(√5) with conductor of norm 9085120; no label in the LMFDB |
| curve over Q(√17) of conductor norm 829768 (Klein vertices, shells 7 and 7, c = 7) | a curve over Q(√17) with conductor of norm 829768; no label in the LMFDB |
| curve over Q(√2) of conductor norm 3786391 (Klein vertices, shells 6 and 6, c = 10) | a curve over Q(√2) with conductor of norm 3786391; no label in the LMFDB |
| curve over Q(√2) of conductor norm 3786391 (Klein vertices, shells 8 and 8, c = 11) | a curve over Q(√2) with conductor of norm 3786391; no label in the LMFDB |
| curve over Q(√5) of conductor norm 11866111 (dodecahedron spin 2, shell T2, c = 8) | a curve over Q(√5) with conductor of norm 11866111; no label in the LMFDB |
| curve over Q(√5) of conductor norm 13781155 (dodecahedron faces, shells T1 and T2, c = 11) | a curve over Q(√5) with conductor of norm 13781155; no label in the LMFDB |
| curve over Q(√7) of conductor norm 619101 (Klein faces, shells 8 and 8, c = 7) | a curve over Q(√7) with conductor of norm 619101; no label in the LMFDB |
| curve over Q(√5) of conductor norm 20307136 (dodecahedron faces, shells T1 and T2, c = 12) | a curve over Q(√5) with conductor of norm 20307136; no label in the LMFDB |
| curve over Q(√7) of conductor norm 734328 (Klein faces, shells 8 and 8, c = 10) | a curve over Q(√7) with conductor of norm 734328; no label in the LMFDB |
| curve over Q(√2) of conductor norm 9526783 (Klein vertices, shells 6 and 6, c = 12) | a curve over Q(√2) with conductor of norm 9526783; no label in the LMFDB |
| curve over Q(√7) of conductor norm 1043784 (Klein faces, shells 8 and 8, c = 4) | a curve over Q(√7) with conductor of norm 1043784; no label in the LMFDB |
| curve over Q(√7) of conductor norm 1058463 (Klein faces, shells 8 and 8, c = 11) | a curve over Q(√7) with conductor of norm 1058463; no label in the LMFDB |
| curve over Q(√17) of conductor norm 4623016 (Klein vertices, shells 7 and 7, c = 10) | a curve over Q(√17) with conductor of norm 4623016; no label in the LMFDB |
| curve over Q(√7) of conductor norm 1944441 (Klein faces, shells 8 and 8, c = 5) | a curve over Q(√7) with conductor of norm 1944441; no label in the LMFDB |
| curve over Q(√7) of conductor norm 8797608 (Klein faces, shells 8 and 8, c = 8) | a curve over Q(√7) with conductor of norm 8797608; no label in the LMFDB |
| curve over Q(√7) of conductor norm 13406409 (Klein faces, shells 8 and 8, c = 9) | a curve over Q(√7) with conductor of norm 13406409; no label in the LMFDB |
| curve over Q(√7) of conductor norm 13427928 (Klein faces, shells 8 and 8, c = 12) | a curve over Q(√7) with conductor of norm 13427928; no label in the LMFDB |
| SU(3) background, plane check at E = 1: genus-2 piece, twisted by −3 | not looked up |
| SU(3) background, plane check at E = 3: genus-2 piece, twisted by −3 | not looked up |
| SU(3) background, plane check at E = 4: genus-2 piece, twisted by −3 | not looked up |
| 3.3.49.1-791.1-f | a curve over the cubic field of discriminant 49 with conductor of norm 791 |
| 3.3.49.1-889.1-a | a curve over the cubic field of discriminant 49 with conductor of norm 889 |
| 3.3.49.1-1763.2-a | a curve over the cubic field of discriminant 49 with conductor of norm 1763 |
| curve over the cubic field of discriminant 49 of conductor norm 3731 (Klein, spin 1 and its conjugates, c = -4) | a curve over the cubic field of discriminant 49 with conductor of norm 3731; no label in the LMFDB |
| curve over the cubic field of discriminant 49 of conductor norm 4901 (Klein, spin 1 and its conjugates, c = -5) | a curve over the cubic field of discriminant 49 with conductor of norm 4901; no label in the LMFDB |
| curve over the cubic field of discriminant 49 of conductor norm 9073 (Klein, spin 1 and its conjugates, c = -2) | a curve over the cubic field of discriminant 49 with conductor of norm 9073; no label in the LMFDB |
| 3.3.564.1-153.1-d | a curve over the cubic field of discriminant 564 with conductor of norm 153 |
| curve over the cubic field of discriminant 49 of conductor norm 48503 (Klein, spin 1 and its conjugates, c = 0) | a curve over the cubic field of discriminant 49 with conductor of norm 48503; no label in the LMFDB |
| curve over the cubic field of discriminant 49 of conductor norm 86897 (Klein, spin 1 and its conjugates, c = 1) | a curve over the cubic field of discriminant 49 with conductor of norm 86897; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 657 (N = 9, vertices, three conjugate shells, c = -5) | a curve over the cubic field of discriminant 564 with conductor of norm 657; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 936 (N = 9, vertices, three conjugate shells, c = -2) | a curve over the cubic field of discriminant 564 with conductor of norm 936; no label in the LMFDB |
| curve over the cubic field of discriminant 49 of conductor norm 131573 (Klein, spin 1 and its conjugates, c = -1) | a curve over the cubic field of discriminant 49 with conductor of norm 131573; no label in the LMFDB |
| curve over the cubic field of discriminant 49 of conductor norm 133783 (Klein, spin 1 and its conjugates, c = -8) | a curve over the cubic field of discriminant 49 with conductor of norm 133783; no label in the LMFDB |
| curve over the cubic field of discriminant 49 of conductor norm 160433 (Klein, spin 1 and its conjugates, c = 4) | a curve over the cubic field of discriminant 49 with conductor of norm 160433; no label in the LMFDB |
| curve over the cubic field of discriminant 49 of conductor norm 224293 (Klein, spin 1 and its conjugates, c = 2) | a curve over the cubic field of discriminant 49 with conductor of norm 224293; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 4248 (N = 9, vertices, three conjugate shells, c = -6) | a curve over the cubic field of discriminant 564 with conductor of norm 4248; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 4392 (N = 9, vertices, three conjugate shells, c = -4) | a curve over the cubic field of discriminant 564 with conductor of norm 4392; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 5301 (N = 9, vertices, three conjugate shells, c = -3) | a curve over the cubic field of discriminant 564 with conductor of norm 5301; no label in the LMFDB |
| curve over the cubic field of discriminant 49 of conductor norm 921011 (Klein, spin 1 and its conjugates, c = 3) | a curve over the cubic field of discriminant 49 with conductor of norm 921011; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 9432 (N = 9, vertices, three conjugate shells, c = 0) | a curve over the cubic field of discriminant 564 with conductor of norm 9432; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 38223 (N = 9, vertices, three conjugate shells, c = 1) | a curve over the cubic field of discriminant 564 with conductor of norm 38223; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 91143 (N = 9, vertices, three conjugate shells, c = -7) | a curve over the cubic field of discriminant 564 with conductor of norm 91143; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 94536 (N = 9, vertices, three conjugate shells, c = 2) | a curve over the cubic field of discriminant 564 with conductor of norm 94536; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 130509 (N = 9, vertices, three conjugate shells, c = 3) | a curve over the cubic field of discriminant 564 with conductor of norm 130509; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 557784 (N = 9, vertices, three conjugate shells, c = -8) | a curve over the cubic field of discriminant 564 with conductor of norm 557784; no label in the LMFDB |
| curve over the cubic field of discriminant 49 of conductor norm 100408139 (Klein, spin 1 and its conjugates, c = 8) | a curve over the cubic field of discriminant 49 with conductor of norm 100408139; no label in the LMFDB |
| curve over the cubic field of discriminant 49 of conductor norm 204468641 (Klein, spin 1 and its conjugates, c = 5) | a curve over the cubic field of discriminant 49 with conductor of norm 204468641; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 1820376 (N = 9, vertices, three conjugate shells, c = 4) | a curve over the cubic field of discriminant 564 with conductor of norm 1820376; no label in the LMFDB |
| curve over the cubic field of discriminant 49 of conductor norm 255970211 (Klein, spin 1 and its conjugates, c = 7) | a curve over the cubic field of discriminant 49 with conductor of norm 255970211; no label in the LMFDB |
| SU(3) background, vertex block at M = 0: a2 plus | not in the LMFDB; it enters times p |
| curve over the cubic field of discriminant 49 of conductor norm 659197127 (Klein, spin 1 and its conjugates, c = 6) | a curve over the cubic field of discriminant 49 with conductor of norm 659197127; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 19455507 (N = 9, vertices, three conjugate shells, c = 5) | a curve over the cubic field of discriminant 564 with conductor of norm 19455507; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 34587144 (N = 9, vertices, three conjugate shells, c = 8) | a curve over the cubic field of discriminant 564 with conductor of norm 34587144; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 92928888 (N = 9, vertices, three conjugate shells, c = 6) | a curve over the cubic field of discriminant 564 with conductor of norm 92928888; no label in the LMFDB |
| curve over the cubic field of discriminant 564 of conductor norm 107930943 (N = 9, vertices, three conjugate shells, c = 7) | a curve over the cubic field of discriminant 564 with conductor of norm 107930943; no label in the LMFDB |
| symmetric square of 17.a | built from the curve 17.a |
| symmetric square of 20.a | built from the curve 20.a |
| symmetric square of 36.a | built from the curve 36.a |
| symmetric square of 36.a, twisted by chi_D with D = 12 | built from the curve 36.a |
| symmetric square of 36.a, twisted by chi_D with D = -3 | built from the curve 36.a |
| symmetric square of 40.a | built from the curve 40.a |
| symmetric square of 49.a, twisted by chi_D with D = -7 | built from the curve 49.a |
| symmetric square of 300.a, twisted by chi_D with D = 5 | built from the curve 300.a |
| symmetric square of 768.g, twisted by chi_D with D = 8 | built from the curve 768.g |
| symmetric square of 867.a, twisted by chi_D with D = 17 | built from the curve 867.a |
| symmetric square of 1176.b, twisted by chi_D with D = -7 | built from the curve 1176.b |
| symmetric square of 1575.d, twisted by chi_D with D = -15 | built from the curve 1575.d |
| symmetric square of 1800.d, twisted by chi_D with D = -15 | built from the curve 1800.d |
| symmetric square of 7605.b, twisted by chi_D with D = -39 | built from the curve 7605.b |
| symmetric square of 8820.m, twisted by chi_D with D = 21 | built from the curve 8820.m |
| symmetric square of 9075.c, twisted by chi_D with D = -55 | built from the curve 9075.c |
| symmetric square of 20691.n, twisted by chi_D with D = 33 | built from the curve 20691.n |
| symmetric square of 35739.d, twisted by chi_D with D = 57 | built from the curve 35739.d |
| symmetric square of 60984.bg, twisted by chi_D with D = 33 | built from the curve 60984.bg |
| symmetric square of 101400.d, twisted by chi_D with D = 65 | built from the curve 101400.d |
| symmetric square of 143325.cc, twisted by chi_D with D = 105 | built from the curve 143325.cc |
| symmetric square of 388815.q, twisted by chi_D with D = 161 | built from the curve 388815.q |
| symmetric square of the curve with j = 25625808/121, twisted by chi_D with D = 105 | its base curve is above the range of the LMFDB |
| symmetric square of the curve with j = 76765625/441, twisted by chi_D with D = 377 | its base curve is above the range of the LMFDB |
| symmetric square of the curve with j = 135005697/529, twisted by chi_D with D = 465 | its base curve is above the range of the LMFDB |
| electron in half flux (both) at m = 1 | not counted: the first good case is out of reach |
| free 5D field at M = 6 (massless point) | not in the LMFDB; its pairs lie in Q(sqrt 6); guess: Asai lift of a Hilbert modular form of weight (4,2) over Q(sqrt 6) |
| free 5D field at M = 10 (massless point) | not in the LMFDB; its pairs lie in Q(sqrt 30); guess: Asai lift of a Hilbert modular form of weight (4,2) over Q(sqrt 30) |
| free 5D field at M = 2 (massless point) | not in the LMFDB; its pairs lie in Q(sqrt 3); guess: Asai lift of a Hilbert modular form of weight (4,2) over Q(sqrt 3) |
| 6D band edge (threshold of the free pair on the 3D mesh) | values: L(2) = -480 W_24 / pi^2, L(4) = (4/9) pi^2 W_24 (25 digits) |
| 8D band edge (threshold of the free pair on the 4D mesh) | values: L(5) = (1024/405) pi^6 W_135, L(3) = -8192 W_137 / pi^2 (22 digits) |
