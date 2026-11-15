# chipalgebra design

## Goal

Take the definition of an algebra — its sorts, operators and the equations they satisfy — and
produce hardware for it:

1. an **exact machine representation**: a fixed-width bit encoding of every sort, and bit-level
   operations that implement every operator;
2. an **architecture**: storage layout (register file, RAM, ROM) and a core that executes the
   operators, chosen for a specific FPGA target;
3. **synthesizable Verilog** for that architecture, plus the evidence that it is correct.

The search steps (which encoding, which architecture) are where AI tools are meant to work. The
design principle is that nothing an AI proposes is trusted: every proposal has to pass the same
mechanical checks, so the search can be as creative as it likes.

## Pipeline

```
 .calg spec ──► reference model ──► encoding ──► architecture ──► Verilog ──► lint + simulation
   (math)        (exact, slow)     (bit-level     (storage +       (rtl/)      (and Quartus
                                    model)         core, costed)                project files)
```

| Stage | Produces | Checked by |
|---|---|---|
| Spec | parsed module, sort-checked | parser + sort checker |
| Reference | executable mathematical semantics (Python integers) | the spec's equations, on random values |
| Encoding | bit widths and a bit-level model of every operator | the spec's equations again, on the bit-level model; operator-by-operator agreement with the reference; an encoding-specific self-check (exhaustive where feasible) |
| Architecture | parameters, storage plan, cycle counts, resource estimate | — (a choice among correct options, ranked by cost) |
| RTL | Verilog, testbench, Quartus project | Verilator lint; Icarus simulation against vectors from the bit-level model |

The chain of trust is: *equations* ⇒ reference model ⇒ bit-level model ⇒ RTL. Each arrow is a
check that runs on every build, and `report.json` records every decision and every check result.

What the checks are today: random testing (plus exhaustive checks for small carriers). They
are evidence, not proof. Replacing the arrows with proofs (SMT / equivalence checking) is the
main planned hardening — see Roadmap.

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
  against the reference and against the encoding. A false equation fails the build.
- Terms are prefix applications only (no Maude mixfix).

Differences from real Maude, and why: an equational presentation alone does not pin down a
carrier you can build (the field axioms don't tell you q), so the carrier comes from a
parameterised theory and the equations constrain and document it. Deriving the carrier from a
purely equational spec, and accepting user-defined sorts and operators, is future work.

## Families

A *family* (`src/chipalgebra/families/`) packages everything known about a class of algebras:
signature, reference model, encodings, architecture generator, RTL generator, testbench
generator. A spec selects a family through the theories it includes.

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

**On "exact"**: both prototypes are exact because their coefficient rings are finite or are
quotient rings. Real-valued geometric algebra (fixed or floating point) is not exact; supporting
it means carrying error bounds instead of equalities, which this design does not yet do.

## Where the AI goes

Encoding and architecture selection are both *propose → verify → cost* loops. Today the
proposers are deterministic and tiny (one encoding per family; lane count for Clifford). The
intended extension is to let a model propose:

- encodings — e.g. Montgomery or redundant residues, special-form reduction for sparse primes,
  sparse or grade-restricted multivector layouts (CGA points, rotors and motors use a fraction
  of the 32 blades);
- architectures — pipelining, multiple butterflies, RAM-backed register files, operator
  scheduling;
- new families from a spec that matches no built-in theory.

A proposal is accepted only if it passes the stage's checks, and ranked by measured cost. That
requires the checks to be strong (proofs, not samples) and the cost to be real (synthesis
results, not estimates) before the search is opened up.

## Target

`target.py` describes a device (currently Stratix 10 GX) and gives first-order DSP and block-RAM
estimates used for ranking. The build writes a Quartus project (`.qpf/.qsf/.sdc`) with virtual
pins so a core can be compiled stand-alone. **Nothing has been run through Quartus yet**: the
RTL is linted and simulated, but area and timing are unmeasured, and the combinational Barrett
multiplier will need pipelining to reach a competitive clock rate.

## Roadmap

1. Quartus in the loop: real area/Fmax per candidate, fed back to the explorer.
2. Formal checks: SMT for encoding operators against the reference; equivalence checking of
   RTL against the bit-level model.
3. Wider design spaces: pipelined and multi-butterfly NTT, negacyclic NTT, sparse multivector
   types, RAM-backed register files.
4. AI proposers for encodings and architectures behind the existing checks.
5. A richer spec language: user-defined sorts and operators, definitional equations.
