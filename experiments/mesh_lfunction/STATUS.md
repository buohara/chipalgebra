# Status: what worked, what didn't, what's next

Short tracking sheet. Details and numbers: [NOTES.md](NOTES.md). Full log: [TRIED.md](TRIED.md).
Last updated 12 December 2026.

## Tracks

✓ done · ½ partly · ○ next · ⏳ running

**1. Catalog** — the grid below. Rows come from tracks 3 and 4.

**2. Constants as mesh limits**

| | Item | Result |
|---|---|---|
| ✓ | mass, line | log 2.618 = 0.9624 = √5 L(1) |
| ✓ | mass, 4D free (M = 18, 32) | log x = √q L(1)/4; mesh ratios → x |
| ○ | join N steps in 4D | |
| ○ | charge: edge rotor R → R^N | needs track 3 |

**3. Tractable gauge counting**

Notes: [GAUGE_COUNTING.md](GAUGE_COUNTING.md).

| | Lever | Saving |
|---|---|---|
| ○ | row-reduce ψ | ψ leaves the exponent |
| ○ | fluxes only | one p per vertex |
| ○ | N steps around, p ≡ 1 mod N | 8 × 8 blocks |
| ○ | symmetry | up to 384 N⁴ |
| ○ | charge order by order (e² = 0) | one loop per order |

**4. Massive loop family**: L(2) = r π² W02

| | M | conductor | r |
|---|---|---|---|
| ✓ | 16 | 720 | −1/64 |
| ✓ | 32 | 5040 | −1/32 |
| ✓ | 64 | 85680 | −3/128 |
| ½ | 128 | 4173840 | sign −: L(2) = 0, needs L′(2) |
| ○ | odd M, M → 8 | | |

**5. Applications** — investigation topics where counting could beat existing methods: [APPLICATIONS.md](APPLICATIONS.md).
Quantum codes tested: counting reproduces the published counts, the same way IBM's codes are already counted; a parallel, not new ([notes](../quantum_codes/NOTES.md)).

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
4D  massive field (free)   ✓          ✓            ✓          deg 4        ½
4D  electron, massive      ✓          ✓            ½          2+4+?        ○
4D  field in magnetic f.   ✓          ✓            ✗          ?            ○
4D  electron + QED         ○          ○            ○                       ○
4D  electroweak            ○          ○            ○                       ○
4D  interacting QED        ○          ○            ○                       ○
```

The mesh and the equation always work now. The breaks are in the last two columns, and only in 4D with mass. For a free massive field, masses with
symmetry sign + give a value as a cross-product of two loop integrals (two numbers per prime); sign − is open.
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
| ✓ | &nbsp;&nbsp;Free field, M = 16, 32, 64 (sign +) | loop integrals | degree 4 | L(2) = r π² × cross-product of tadpole and a companion; r = −1/64, −1/32, −3/128 |
| ✓ | &nbsp;&nbsp;Free field, mass as a limit | mass | degree 1 | log x = √q L(1)/4 (M = 18, 32); mesh ratios converge to x |
| ½ | &nbsp;&nbsp;Free field, M = 18, 21 (sign −; the "W, Z" masses) | loop integrals, free energy | degree 4 (sign −) | L(2) = 0; L′(2) matches no closed-surface cross-product (38 digits); predicted to need a boundary-sourced integral (parked) |
| ✓ | &nbsp;&nbsp;Electron: ψ even, centre values, mass as ψT | energy–momentum–mass relation | — | Correct relation |
| ½ | &nbsp;&nbsp;Electron counts | counts | degree 2 pieces + degree 4 core + one unknown | Core = free massive field at mass² m² + 4 |
| ✗ | &nbsp;&nbsp;Electron, right factors at one site or values at corners | — | — | Right multiplication must move cells half a step |
| ✗ | &nbsp;&nbsp;A special mass with simple counts | — | degree 4 | None found |
| ✗ | &nbsp;&nbsp;SU(2) × SU(2) split of the two numbers | — | degree 4 | Failed on scalar counts (odd weight); untested on the electron |
| ½ | &nbsp;&nbsp;One-loop bubble | loop value | none yet | Mesh sum approaches the standard value |
| | **Interacting field** | | | |
| ○ | &nbsp;&nbsp;QED, electroweak with fluctuating gauge field |  |  |  |

## Pattern

Degree 1 and 2 give exact values. Degree 4 (4D with mass) gives a value at masses with symmetry sign + (M = 32) as a
cross-product of two loop integrals; sign − (M = 18, 21) not yet. Mass is the obstacle, not the gauge field. In 4D, the gauge field and the interacting field are mostly untried.

## Next (4D only: EM, QED, electroweak)

- [ ] **Massless QED.** Electron equation with m = 0 and U(1) turns on edges, in a fixed magnetic field.
      Fills the 4D gauge-field gap and should stay at degree 2, where we get values.
- [ ] **Massless electroweak.** Same, with SU(2) turns on edges. Electroweak starts massless; mass comes later
      from the Higgs.
- [ ] **Mass last.** Massive electron: both numbers per prime with the field off and on; test values against
      cross-products of two mesh quantities.

## Queued

**Sign − masses M = 18, 21** (done, `wz_precise.py`, parked): L-functions good to about 60 digits
(`lvalues_W.json`, `lvalues_Z.json`). L′(2) matches no closed-surface cross-product at 38 digits; predicted to need
a boundary-sourced integral (candidate: propagators to nearby sites). Off the path to physics; parked.
The "W, Z, Higgs" masses are only mass values of a free field; the real W and Z are in the electroweak row.

**More masses** (`mass_family.py`, parked): M = 9 gives a good L-function (conductor 3315, sign −). M = 11, 13
fail the functional-equation check because the factors at primes dividing M are unknown; M = 15 and up time out.

**Mass as a limit of ratios** (line case checked; README and article): on the wire, mass log x = 0.9624 is the limit
of ratios of the voltages 0, 1, 3, 8, 21, ...; joining N steps runs the constant 3 → x^N + x^−N = 7, 18, 47, 123;
modulo p it returns to 3. Next: the same for the 4D mass term and for the edge rotor (charge), R → R^N.

**1. Make the M = 32 identity airtight** — our best candidate for an original result:
L(2) = −(π²/32) × (y0 θy2 − y2 θy0) at M = 32 (`periods4d.py`).
- [ ] Literature check: Calabi–Yau periods and L-values (Candelas, de la Ossa, van Straten; Golyshev; Zudilin),
      4D lattice Green functions (Guttmann), Feynman integrals and L-values (Broadhurst; Bloch, Kerr, Vanhove).
- [ ] 100+ digits (more coefficients, as for W and Z).
- [ ] Other masses with sign +: build their L-functions (factors at the bad primes) and test the same formula.
      One identity is a curiosity; a family is a result.
- [ ] If it holds: short arXiv note (identity in the title, conjecture with evidence, code), emails to a few experts,
      L-function data to the LMFDB.

**2. A two-loop QED diagram on the mesh** — tests whether counting can replace integrating beyond one loop.
- [ ] Pick the diagram: electron vacuum polarisation or the sunset, on the 4D mesh, electron as kψ = mψT.
- [ ] Write its denominator as a whole-number equation; count solutions mod p.
- [ ] Build the L-function; compare its value with a direct sum over the mesh.
