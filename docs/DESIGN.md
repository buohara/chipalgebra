# chipalgebra design

## Goal

Take the definition of an algebra — its sorts, operators and the equations they satisfy — and
produce hardware for it:

1. an **exact machine representation**: a fixed-width bit encoding of every sort, and fixed-width
   operations that implement every operator;
2. an **architecture**: storage layout (register file, RAM, ROM) and a core that executes the
   operators, chosen for a specific FPGA target;
3. **synthesizable Verilog** for that architecture, plus the evidence that it is correct.

The search steps (which encoding, which architecture) are where AI tools are meant to work. The
design principle is that nothing an AI proposes is trusted: every proposal has to pass the same
mechanical checks, so the search can be as creative as it likes.

## Layers

```
 spec ──► algebraic software model ──► boolean circuit model ──► architecture / Verilog
      (a)                          (b)                       (c)
```

| Layer | What it is | In the code today |
|---|---|---|
| Spec | the algebra: sorts, operators, laws | `.calg` file; operators come from a built-in theory, equations are laws to check |
| Algebraic software model | executable, exact mathematics (unbounded integers) | `CliffordModel(modulus=None)`, `NttAlgebra` |
| Boolean circuit model | every operator as a function on fixed-width bit patterns; no notion of time | hand-written per family: `CliffordModel(modulus=2^W)`, `BarrettEncoding` |
| Architecture / Verilog | storage, schedule over clock cycles, synthesizable RTL | `explore()` + `rtl/` + generated files |

Each arrow is an obligation:

- **(a)** the software model satisfies the spec's laws *and has not collapsed anything* (the
  all-zero model satisfies every equation; for Clifford the 2ⁿ blades must be independent).
- **(b)** the circuit model agrees with the software model under the encoding, to the degree of
  exactness the spec asks for (e.g. "modulo 2^W" or "whenever results fit in W bits").
- **(c)** the clocked machine, run to completion, computes the circuit model's function.

Every build tests each obligation on random values. `--prove` attempts proofs that hold for
every input and records each as proved, refuted, timed out or skipped:

| Obligation | Method in the code | Proven so far |
|---|---|---|
| (a) | Clifford: run the model on symbols (`symbolic.py`) and compare polynomials. GF(2^m): every assignment (numpy) | Cl(4,1): 16 laws. GF(2^8): 11 laws. NTT: none |
| (b) | Clifford: symbolic, modulo 2^W. GF(2^m): every input | Cl(4,1), GF(2^8). NTT: Barrett multiply only, as part of the Verilog proof |
| (c) | SymbiYosys + Bitwuzla. Combinational parts against their definition; the Clifford core by unrolling against untimed sums it carries under `ifdef FORMAL` | GF(2^8) core; Barrett multiplier; Clifford sign logic; Clifford core on a reduced instance. Not: NTT core; Clifford core at full size |

Known gaps: "has not collapsed" in (a) is argued by construction, not checked. The Clifford
core proof covers one operation started in the cycle after reset (any register contents, any
op and registers); generalising it to any start time needs induction with an invariant. At full
size (Cl(4,1), 16-bit, 134 cycles) the solver unrolls every cycle but does not settle the final
comparison within 40 minutes; the next things to try are induction with a per-cycle invariant,
proving one coefficient at a time, and treating the multipliers as uninterpreted. Each
solver proof has been run against deliberately broken designs and refutes them.

Two structural changes this requires: operators defined *in the spec* by generators and rules
(so the software model is proven against the spec rather than being the definition), and the
boolean circuit model expressed in one shared expression language rather than per-family code
(so one prover and one Verilog emitter serve every algebra).

Every build writes `report.json`, recording each decision and each check result.

## Multiplication schemes

The product of an n-dimensional algebra is a table T[i][j][k]. A scheme (U, V, W, D) computes
it with `rank` multiplications of sums, and is correct exactly when
`sum_t U[t][i] V[t][j] W[k][t] = D * T[i][j][k]`, a finite integer check
([bilinear.py](../src/chipalgebra/bilinear.py)). Three things follow from that:

- **Search is safe.** A scheme from any source is accepted or rejected by the check.
- **Wrap-around integers.** With D = 2^s, running the scheme modulo 2^(w+s) and shifting by s
  gives the exact product modulo 2^w, so schemes that "need division by 2" are usable.
- **Clifford algebras in general.** Basis elements commute or anticommute, so the generators can
  be regrouped into anticommuting pairs (4-dimensional factors: 2×2 matrices, rank 7, or
  quaternions, rank 8) and central elements (2-dimensional factors, rank 2 or 3). The algebra is
  the tensor product of the factors, the basis change is a signed permutation, and the rank is
  the product of the factor ranks. `clifford_scheme` searches over groupings.

Obligation (c) for a scheme datapath is discharged by `netlist.py`: Yosys reads the Verilog,
and the netlist is evaluated on symbols, giving a polynomial per result register to compare
with T. This proves the full Cl(4,1) product datapath (1024 or 147 multipliers) in under a
second, where the SMT route did not finish. SMT is the wrong tool for this step: it cannot
prove even the 3-multiplication complex product equal to the 4-multiplication one at 16 bits.

Open: the gap between found ranks and lower bounds (63 vs 147 for Cl(4,1)); search by agents;
sharing the scheme machinery with `chipalgebra build`; sequential (folded) scheme datapaths.

## Specification language

`.calg` files use a small functional-module subset of Maude syntax:

```
fmod CGA is
  including CLIFFORD{p: 4, q: 1} .
  vars A B C : MV .
  eq [gp-assoc] : gp(gp(A, B), C) = gp(A, gp(B, C)) .
endfm
```

- `including THEORY{params}` brings in a built-in theory: its sorts, operators and constants.
- `eq` states a law. Equations are **proof obligations**, not rewrite rules: they are checked
  against the algebraic model and the circuit model. A false equation fails the build.
- Terms are prefix applications only (no Maude mixfix).

Differences from real Maude, and why: an equational presentation alone does not pin down a
carrier you can build (the field axioms don't tell you q), so the carrier comes from a
parameterised theory and the equations constrain and document it. Deriving the carrier from a
purely equational spec, and accepting user-defined sorts and operators, is future work.

## Families

A *family* (`src/chipalgebra/families/`) packages everything known about a class of algebras:
signature, algebraic model, encoding and circuit model, architecture generator, RTL generator, testbench
generator. A spec selects a family through the theories it includes.

### Binary field — `GF2M{m, poly}`

- **Algebra**: GF(2^m) as polynomials over GF(2) modulo an irreducible polynomial; add, mul,
  inv. Used for AES (poly 283) and Reed–Solomon codes (poly 285).
- **Encoding**: m bits, polynomial basis. Each product bit is an XOR of AND terms derived from
  x^(j+k) mod poly; the multiplier is generated as exactly those terms. Inverse is a^(2^m − 2).
- **Architecture**: combinational datapath, registered result, one cycle.

### NTT — `ZMOD{q}` + `NTT{n}`

- **Algebra**: the prime field Z/q, vectors of length n (power of two dividing q−1), the
  transform X[k] = Σ x[j]·ω^(jk), pointwise vector ops, cyclic convolution (specification-only).
  ω defaults to the smallest primitive n-th root of unity.
- **Encoding**: canonical residues in ⌈log₂ q⌉ bits. Add/sub with one conditional correction;
  multiply by Barrett reduction (k = 2w), which needs exactly one conditional subtract.
- **Architecture**: one butterfly, one true-dual-port RAM (n × w), one twiddle ROM (n × w).
  The memory alternates between natural and bit-reversed order: transforms from natural order
  run decimation-in-frequency passes, transforms from bit-reversed order run
  decimation-in-time passes, and the external address is bit-reversed to match. No permutation
  pass is ever needed. The inverse reuses the ROM (ω^-k = ROM[n−k]) and adds a scaling pass.
  Two cycles per butterfly: n·log₂n cycles forward, +2n inverse.

### Clifford — `CLIFFORD{p, q, r}`

- **Algebra**: Cl(p,q,r) over the integers with geometric product, wedge, left contraction,
  add, sub, reverse. Conformal geometric algebra is Cl(4,1) in the orthogonal basis
  e1 e2 e3 e+ e−; the null basis is a change of basis done in the spec (nᵢ = e− + e+).
- **Encoding**: a multivector is 2ⁿ coefficients; the blade index is the bitmask of its basis
  vectors. The product of blades i and j is blade `i XOR j`, with a sign that is an XOR of AND
  terms of the bits of i and j — generated from the signature. Coefficients are W-bit two's
  complement, i.e. the ring Z/2^W. Because Z → Z/2^W is a ring homomorphism, every identity of
  the algebra holds bit-exactly and results equal the integer results whenever those fit.
- **Architecture**: a register file of multivectors plus P multiply-accumulate lanes that sweep
  the 2²ⁿ blade pairs. In each cycle i is fixed and the lanes take distinct j, so they write
  distinct accumulators. P is the explored parameter: more lanes, fewer cycles, more DSP blocks.

**On "exact"**: all three prototypes are exact because their coefficient rings are finite or are
quotient rings. Real-valued geometric algebra (fixed or floating point) is not exact; supporting
it means carrying error bounds instead of equalities, which this design does not yet do.

## Where the AI goes

Every step below the specification is a *propose → verify → cost* loop, and nothing proposed is
trusted. Today the proposers are fixed rules. The place where a search has most to find is the
multiplication scheme: for full Clifford algebras the structure of the algebra already gives a
good scheme, but not for the gap down to the lower bounds (63 against 147 for Cl(4,1)), and not
for products of elements that do not form an algebra, such as a rigid motion applied to a
point. A scheme is a small table of integers and is checked in milliseconds, so this is the
first target for agents. Cost must come from synthesis, since fewer multipliers mean more adders.

## Target

`target.py` describes a device (currently Stratix 10 GX) and gives first-order DSP and block-RAM
estimates used for ranking. The build writes a Quartus project (`.qpf/.qsf/.sdc`) with virtual
pins so a core can be compiled stand-alone. **Nothing has been run through Quartus yet**: the
RTL is linted and simulated, but area and timing are unmeasured, and the combinational Barrett
multiplier will need pipelining to reach a competitive clock rate.

## Related tools

Surveyed November 2026 before committing to our own languages. Links are to primary sources.

| Tool | What it offers | Why it is not adopted as-is |
|---|---|---|
| [Cryptol](https://github.com/GaloisInc/cryptol) + [SAW](https://galoisinc.github.io/saw-script/master/saw-user-manual/index.html) | pure, untimed, width-typed language with `Z n` and SMT-backed `:prove`; actively released | no user-defined algebras with laws; no maintained synthesis route found (SAW's `write_verilog` looks like a solver-format dump — unconfirmed); no Lean link; Haskell toolchain |
| [SPIRAL](https://www.spiral.net/hardware.html) | search over algebraic rewritings of linear transforms; Verilog generator for FFT | linear transforms only; no proofs; hardware generator appears to be web-only |
| [Fiat Cryptography](https://github.com/mit-plv/fiat-crypto) | machine-checked field arithmetic, including Barrett and Montgomery | software output only; the model for obligation (b) on modular arithmetic |
| [Kôika](https://github.com/mit-plv/koika) | rule-based hardware language with a compiler verified in Coq | research prototype; relevant to obligation (c) |
| [XLS](https://github.com/google/xls) | pure functions to pipelined Verilog, with Z3 equivalence checks | no algebraic specs; closest existing circuit-model-to-architecture tool |
| [Gaalop](https://www.esa.informatik.tu-darmstadt.de/assets/publications/materials/2013/gaalop_edgedetection_paper.pdf) | geometric algebra expressions to Verilog | no proofs; maintenance of the Verilog backend unchecked |

Conclusion: nothing starts from a user-stated algebra, and nothing carries a proof from the
laws down to Verilog, so the spec language and the circuit language are our own. Borrowed
ideas: Cryptol's width typing and `Z n`; SPIRAL's rewrite search; Fiat's family-wide proofs;
SAW's re-import of synthesised netlists through Yosys to close the loop.

Lean 4 facts relevant to the proofs: Mathlib has `CliffordAlgebra` and its module isomorphism
with the exterior algebra (where 2 is invertible), and a basis for the exterior algebra; a
stated rank-2ⁿ theorem for `CliffordAlgebra` was not found. `bv_decide` (Lean ≥ 4.12) proves
`BitVec` goals by SAT with a checked certificate.

## Roadmap

1. Compute the best regrouping of generators directly from the signature, replacing the random
   search in `clifford_scheme`.
2. Schemes for products that are not algebra products: vector × vector, a motion applied to a
   point, products with only some output coefficients.
3. Search over schemes (classical first, then agents), scored by synthesized cost.
4. Connect schemes to `chipalgebra build`, with pipelined and folded datapaths.
5. Other coefficient systems: prime fields, residue number systems.
6. Vendor synthesis (Quartus) for area and clock rate.
7. A specification language in which the user defines the algebra by generators and rules.
