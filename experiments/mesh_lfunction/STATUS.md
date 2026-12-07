# Status: what worked, what didn't, what's next

Short tracking sheet. Details and numbers: [NOTES.md](NOTES.md). Full log: [TRIED.md](TRIED.md).
Last updated 7 December 2026.

## At a glance

Each row is a physical system; each column is a step of the chain. Read across to see where a system gets
stuck, down to see which step is the bottleneck. ✓ worked · ½ partly · ✗ didn't · ○ not tried.

```
                          on the   one whole-   counts      L-function   physical
                          mesh     number eq.   obey law    type         value
2D  free field             ✓          ✓            ✓          deg 1        ✓
2D  massive field          ✓          ✓            ✓          deg 2        ✓
2D  magnetic field         ✓          ✓            ✓          deg 2        ✓
2D  Ising magnet           ✓          ✓            ✓          deg 2        ✓
4D  free field             ✓          ✓            ✓          deg 2        ✓
4D  massive field          ✓          ✓            ✓          deg 4        ½
4D  electron, massive      ✓          ✓            ½          2 + ?        ○
4D  field in magnetic f.   ✓          ✓            ✗          ?            ○
4D  electron + QED         ○          ○            ○                       ○
4D  electroweak            ○          ○            ○                       ○
4D  interacting QED        ○          ○            ○                       ○
```

The mesh and the equation always work now. The breaks are in the last two columns, and only in 4D with mass. At the Higgs mass the value is a
cross-product of two loop integrals, not a single one (two numbers per prime); W and Z not yet.
The empty rows are the open questions; the best bet is an empty row that stays massless.

## Details

✓ worked · ½ partly · ✗ didn't · ○ not tried

**L-function types** (the standard classification is by degree and weight):

| Type | What each prime gives | Examples |
|---|---|---|
| degree 1 (Dirichlet) | a sign, +1 or −1 | line; Catalan's constant |
| degree 2, weight 2 (elliptic curve) | one number, size about 2√p | plane |
| degree 2, weight 4 (modular form) | one number, size about 2p^1.5 | 4D without mass |
| degree 4 | two numbers | 4D with mass |

## 2D

| | System / experiment | Quantity | L-function | Result / why |
|---|---|---|---|---|
| | **Free field (no mass)** | | | |
| ✓ | &nbsp;&nbsp;Spanning trees | growth rate | degree 1 (χ₋₄) | (4/π) L(2), classical |
| ✗ | &nbsp;&nbsp;Counts from tilted sub-meshes | — | degree 1 | Works here only; tilted meshes ignore mass |
| | **Gauge field** | | | |
| ✓ | &nbsp;&nbsp;Matter in a fixed magnetic field (half flux) | free energy, masses 0, 1, 2 | degree 2, weight 2 | Exact: rational × L(2)/π² |
| ✓ | &nbsp;&nbsp;Where the turns go | — | — | On edges, in both sums; one sum only breaks gauge invariance |
| ○ | &nbsp;&nbsp;Fluctuating gauge field by counting | plaquette average | — | Only Monte Carlo so far, as a check |
| | **Massive field** | | | |
| ✓ | &nbsp;&nbsp;Free energy | free energy | degree 2, weight 2 | (45/2π²) L(2) |
| ✓ | &nbsp;&nbsp;Single loop, two-propagator loop | loop value | degree 2, weight 2 (twisted) | L(1); one factor fitted |
| ✓ | &nbsp;&nbsp;Special "quarter-turn" mass | free energy | degree 2, weight 2 (from prime multivectors) | 16 L(2)/π² |
| ✗ | &nbsp;&nbsp;Mass on faces (volume element) | free energy | degree 2, weight 2 | Clean counts, no matching value |
| ✗ | &nbsp;&nbsp;Mass as a tie to the dual mesh | free energy | degree 2, weight 2 | Plain mass again, or no matching value |
| | **Interacting field** | | | |
| ✓ | &nbsp;&nbsp;Ising magnet | free energy | degree 2, weight 2 | Matches Onsager; reduces to a free field |
| ✗ | &nbsp;&nbsp;Three-value magnet, refinement | free energy | — | Only last digits of huge counts; needs the answer already known |

## 4D

| | System / experiment | Quantity | L-function | Result / why |
|---|---|---|---|---|
| | **Free field (no mass)** | | | |
| ✓ | &nbsp;&nbsp;One-loop tadpole | Z0 | degree 2, weight 4 | (3/π²) L(f, 2); closed form looks new |
| ✓ | &nbsp;&nbsp;Spanning trees, random walk | growth rate, return chance | degree 2, weight 4 | Exact |
| | **Gauge field** | | | |
| ✓ | &nbsp;&nbsp;Where the turns go | — | — | On edges, in both sums: counts depend only on the flux |
| ½ | &nbsp;&nbsp;Field on all cells in a fixed magnetic field, with mass | counts | unknown | Equation found, no rule for its counts |
| ○ | &nbsp;&nbsp;Electron (Hestenes) with turns |  |  |  |
| ○ | &nbsp;&nbsp;Maxwell on faces, A on edges |  |  |  |
| | **Massive field** | | | |
| ✓ | &nbsp;&nbsp;Higgs mass (M = 32) | loop integrals | degree 4 | L(2) = −(π²/32) × cross-product of tadpole and a companion, 70 digits |
| ½ | &nbsp;&nbsp;W, Z masses | loop integrals | degree 4 (sign −) | No cross-product matches L′(2); likely needs a log-type quantity |
| ✓ | &nbsp;&nbsp;Electron: ψ even, centre values, mass as ψT | energy–momentum–mass relation | — | Correct relation |
| ½ | &nbsp;&nbsp;Electron counts | counts | degree 2 weight 2 pieces + two unknown | Same core as W, Z, Higgs |
| ✗ | &nbsp;&nbsp;Electron, right factors at one site or values at corners | — | — | Right multiplication must move cells half a step |
| ✗ | &nbsp;&nbsp;A special mass with simple counts | — | degree 4 | None found |
| ✗ | &nbsp;&nbsp;SU(2) × SU(2) split of the two numbers | — | degree 4 | Failed on scalar counts (odd weight); untested on the electron |
| ½ | &nbsp;&nbsp;One-loop bubble | loop value | none yet | Mesh sum approaches the standard value |
| | **Interacting field** | | | |
| ○ | &nbsp;&nbsp;QED, electroweak with fluctuating gauge field |  |  |  |

## Pattern

Degree 1 and 2 give exact values. Degree 4 (4D with mass) gives clean L-functions but no values yet. Mass is the
obstacle, not the gauge field. In 4D, the gauge field and the interacting field are mostly untried.

## Next (4D only: EM, QED, electroweak)

- [ ] **Massless QED.** Electron equation with m = 0 and U(1) turns on edges, in a fixed magnetic field.
      Fills the 4D gauge-field gap and should stay at degree 2, where we get values.
- [ ] **Massless electroweak.** Same, with SU(2) turns on edges. Electroweak starts massless; mass comes later
      from the Higgs.
- [ ] **Mass last.** Massive electron: both numbers per prime with the field off and on; test values against
      cross-products of two mesh quantities.
