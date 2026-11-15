# Literature review (November 2026)

Three questions, each answered by about 15–25 web searches. Evidence is mostly abstracts and
project pages, not full papers, so "not found" means *not found in a short search*.

## Verdict

| Idea | Status |
|---|---|
| Proof chain from a functional spec to clocked Verilog | done (Slind et al. 2007; Vericert; Kami; Cryptol/SAW) |
| Rewrite-driven datapath optimisation with formal checks | done for fixed bit-vector rules (ROVER) |
| AI agents building hardware gated by SMT and Lean | done for floating point (Zhao 2026); crowded area |
| Search for cheaper multiplication schemes | done for matrices, structured matrices, polynomials (AlphaTensor, AlphaEvolve, flip graphs) |
| Clifford algebra reduces to matrix multiplication | known folklore; our 1024 → 147 count for Cl(4,1) is a corollary |
| Tool whose input is a user-stated algebra with laws, generic across fields, Clifford algebras, semirings | not found |
| Explicit multiplication counts for Cl(p,q) by signature, or for motor / rotor / even products | not found |
| Schemes designed for Z/2^k (no division by 2) | not found; the best known schemes need 2 invertible |
| Formally verified geometric-algebra hardware | not found; no GA hardware paper mentions formal verification |
| Search over a user-stated algebra, proof-gated, emitting verified hardware | not found |

The framework alone is not novel. A reviewer would call it "Slind et al. + ROVER + Cryptol with
a nicer front end" unless the algebra layer produces results the existing tools cannot.

## Closest work

**Spec to proven hardware**
- Slind, Owens, Iyoda, Gordon, "Proof producing synthesis of arithmetic and cryptographic
  hardware", Formal Aspects of Computing 19(3), 2007. HOL functions to clocked Verilog on FPGAs.
- Coward, Drane, Constantinides: "Automatic Datapath Optimization using E-Graphs" (ARITH 2022,
  arXiv:2204.11478); ROVER (IEEE TCAD 43(12), 2024; arXiv:2406.12421).
- Zhao, "Machine-Checked Trust for Agent-Built Hardware", NeurIPS 2026 AI-for-Chip-Design
  workshop. Agents, one bit-vector IR rendered to SystemVerilog, SMT-LIB and Lean 4.
- Li et al., FormalRTL (arXiv:2603.08738). Singh, Ruby in Lean 4 (talk, Feb 2026).
- Older: Goguen (OBJ hardware verification); Harman & Tucker, "Algebraic Models of
  Microprocessors" (1996); Johnson's DDD.

**Multiplication counts and search**
- Lysikov, quaternion algebras, rank 8, characteristic ≠ 2 (arXiv:1206.5501).
- Jain, octonion rank bounds with Lean-checked lower bounds (arXiv:2608.16649).
- Cariow & Cariowa: hand-derived schemes for quaternions, dual quaternions (24 vs 64), Pauli
  numbers / Cl(3,0) (24 + 8 halvings vs 64), aimed at FPGAs, unverified.
- AlphaTensor (Nature 2022); AlphaEvolve (48 multiplications for 4×4 over C); Rosowski, 48 over
  any ring not of characteristic 2 (arXiv:2506.13242).
- Khoruzhii, Gelß, Pokutta, structured matrix multiplication by flip-graph search
  (arXiv:2511.10786): notes that search has focused almost only on matrix and polynomial
  multiplication.
- Budinich, "On Computational Complexity of Clifford Algebra" (J. Math. Phys. 2009): discusses
  the matrix isomorphism, gives no counts.
- CoqEAL: verified Strassen–Winograd and Karatsuba.
- Alder–Strassen bound applied to Cl(4,1) ≅ M4(C) gives a lower bound of 63. The bound holds over any field, and the
  algebras it is applied to in the paper are simple (checked November 2026).

**Geometric-algebra hardware** (all unverified)
- Vitabile, Franchini, Vassallo, "An Optimized Architecture for CGA Operations…",
  Electronics 11(21):3508, 2022. Float, single-grade operands, Virtex-5, 132 DSPs. Geometric
  product: 856 cycles vector×vector, 4,612 bivector×bivector (including bus overhead).
- Franchini, Hildenbrand et al., GAPPCO FPGA coprocessor (AGACSE 2024): 288 DSPs, one 5D
  reflection in 123 cycles.
- Stock, Koch, Hildenbrand, Gaalop Verilog back-end (2013); Lange et al. (FCCM 2009).
- Earlier: Perwass et al. (2003), CliffoSor (2005), Mishra & Wilson ASIC.
- No design found uses the matrix isomorphism or a dedicated even-subalgebra datapath.

**Formalised geometric algebra** (no link to hardware)
- Wieser & Song, "Formalizing Geometric Algebra in Lean" (2022); Mathlib `CliffordAlgebra`.
- Fuchs & Théry, verified GA products in Coq (2014): closest verified GA software.
- Li et al., GA in HOL Light (2018); Wu et al., CGA collision detection verified at the model
  level (arXiv:2312.04598).

## Not checked

ARITH, FMCAD and CPP proceedings 2024–26; the FloPoCo ecosystem; full texts of most papers above.
