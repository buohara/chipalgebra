# Knowledge base

The knowledge base holds one entry for each physical system and one for each family of curves that the systems
reach. [INDEX.md](INDEX.md) shows the entries by physics area, and [LFUNCTIONS.md](LFUNCTIONS.md) shows them by
L-function. Both pages and every entry are written by `python3 -m route build`.

[COUNTING.md](COUNTING.md) holds the counting techniques: the ways to count solutions modulo primes without
plain enumeration, with the cost of each and the code that implements it. Agents read it before they count.

Two files are written by hand: this one and COUNTING.md. Nothing else here is edited by hand.

## The areas

| Area | System | Parameter |
|---|---|---|
| QED | none yet: taken on the 4D mesh only | |
| Electroweak | none yet: taken on the 4D mesh only | |
| Strong | none yet | |
| Nuclear | none yet | |
| Ising models | the Ising magnet on a plane net | v = tanh(J / kT) |
| Semiconductor | an electron hopping between the vertices of a plane net, in one case with a magnetic field | energy E |
| Plasmas | a screened charge on a plane net (Debye) | K = kappa^2, the inverse square of the screening length |

The route handles two step factors so far, so every entry is on a plane net.

## A system entry

A system entry is a file `systems/<area>/<net>.json`.

| Field | Contents |
|---|---|
| `net` | the net and its cells: numbers of vertices, edges and faces in the cell, sizes of the faces, and the source |
| `cells` | what sits on the vertices, on the edges and on the faces |
| `equation` | where the equation comes from, in words |
| `checks before counting` | the cell counts, and one simple limit of the equation on the uniform wave |
| `factors of the equation` | each factor: a flat band, a shared family with the map t(parameter), or a family of its own |
| `special values` | the parameter values where the curve degenerates, with what happens there on real waves |
| `L-function at each value` | for each tried value of the parameter: the family, t, inside or outside the band, and the LMFDB label |

## A family entry

A family entry is a file `families/<name>.json`. A family is one equation in the step factors X, Y with a
parameter t. A shared family has the form tau(X, Y) = t, and several systems reach it through different maps.

| Field | Contents |
|---|---|
| `equation`, `standard form` | the equation, and the cubic form of the curve with t in its coefficients |
| `special values` | the values of t where the curve degenerates |
| `systems` | the systems that reach the family, each with its map |
| `fibres` | one record for each curve that was computed |

A record in `fibres` holds the following.

| Group | Fields |
|---|---|
| Curve | `t`, `curve` (five coefficients), `conductor`, `label` and `L-function` from the LMFDB |
| Frobenius | `a_p` for the primes below 100, `counts match` (the direct count of solutions modulo p agrees with a_p), `group` |
| Values | `rank`, `L(1)`, `L'(0)`, the two periods |
| Direct sums on the mesh | `density of states` inside the band; `Green function at the origin` and `free energy` outside |
| Ratios | each direct sum divided by a number of the curve, kept only when it is a fraction to nine digits |

## A worked case

The electron on the square net has the equation

```
X + 1/X + Y + 1/Y = E
```

At E = 5 the curve is the elliptic curve 15.a6 of the LMFDB. The count of solutions modulo p agrees with a_p at
every prime below 100. The energy lies outside the band, which runs from -4 to 4. Two direct sums over the
waves of the mesh were compared with the curve.

| Direct sum | Value | Number of the curve |
|---|---|---|
| Green function at the origin, the average of 1 / (5 - X - 1/X - Y - 1/Y) | 0.254049840024 | imaginary period / 2 pi |
| free energy, the average of log(5 - X - 1/X - Y - 1/Y) | 1.50798260228 | 6 L'(0) |

The same curve appears for the screened charge on the square net at K = 1, because the Laplace operator on that
net is 4 minus the hopping, and for the electron with half a unit of flux per face at E = 3 and E = -3, because
its equation is the square family at t = E^2 - 4.

## Commands

```sh
python3 -m route fetch     # download the RCSR files into data/rcsr (not kept in git)
python3 -m route build     # run every system through the six stages and rewrite the entries
python3 -m route check     # rebuild in a scratch folder and report every entry that differs
```

The LMFDB is reached through its public read-only database copy. The answers are kept in
`cache/lmfdb_curves.json`, so a rebuild works without a network.
