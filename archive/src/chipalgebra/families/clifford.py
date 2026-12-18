"""Family: Clifford (geometric) algebra Cl(p, q, r) over the integers (theory CLIFFORD{p, q, r}).

Conformal geometric algebra is CLIFFORD{p: 4, q: 1}: basis e1 e2 e3 ep em with ep^2 = +1,
em^2 = -1 (aliases for e4, e5). The null vectors are ni = em + ep and 2*no = em - ep.

Algebraic model       CliffordModel(modulus=None)   coefficients in Z (Python integers)
Encoding              blade index = bitmask of basis vectors; coefficients two's complement,
                      i.e. the quotient ring Z/2^W. Z -> Z/2^W is a ring homomorphism, so every
                      identity of the algebra holds bit-exactly, and results equal the integer
                      results whenever those fit in W bits.
Circuit model         CliffordModel(modulus=2^W)    mirrors rtl/ca_clifford_core.v
Architecture          multivector register file + P parallel multiply-accumulate lanes
"""
from __future__ import annotations

import itertools
import time

from .. import prove
from ..model import evaluate
from ..symbolic import Poly
from ..spec import SpecError

_MM = (("MV", "MV"), "MV")
SIGNATURE = {
    "gp": _MM, "wedge": _MM, "lcont": _MM, "add": _MM, "sub": _MM,
    "rev": (("MV",), "MV"), "neg": (("MV",), "MV"),
}
OPCODES = {"gp": 0, "wedge": 1, "lcont": 2, "add": 3, "sub": 4, "rev": 5, "mov": 6}


def blade_sign(a: int, b: int, neg_mask: int, zero_mask: int) -> int:
    """Sign of the product of basis blades a and b (bitmasks); the product blade is a ^ b."""
    if a & b & zero_mask:
        return 0
    swaps, t = 0, a >> 1
    while t:
        swaps += bin(t & b).count("1")
        t >>= 1
    swaps += bin(a & b & neg_mask).count("1")
    return -1 if swaps & 1 else 1


def conformal_point(x) -> tuple:
    """The point x of R^3 as the Cl(4,1) vector 2x + |x|^2 (em + ep) + (em - ep), doubled so
    that its coefficients are integers. Blade order e1 e2 e3 ep em."""
    sq = sum(c * c for c in x)
    v = [0] * 32
    for k, c in enumerate((2 * x[0], 2 * x[1], 2 * x[2], sq - 1, sq + 1)):
        v[1 << k] = c
    return tuple(v)


class CliffordModel:
    """Cl(p, q, r) with coefficients in Z (modulus=None) or Z/modulus."""

    sorts = {"MV"}

    def __init__(self, p: int, q: int, r: int, modulus: int | None = None, bound: int = 1 << 15):
        self.p, self.q, self.r = p, q, r
        self.dims = p + q + r
        self.size = 1 << self.dims
        self.modulus, self.bound = modulus, bound
        neg_mask = ((1 << q) - 1) << p
        zero_mask = ((1 << r) - 1) << (p + q)
        rng_ = range(self.size)
        self.sign = [[blade_sign(a, b, neg_mask, zero_mask) for b in rng_] for a in rng_]
        self.rev_neg = [bool(bin(b).count("1") & 2) for b in rng_]

    def _norm(self, coeffs):
        if self.modulus is None:
            return tuple(coeffs)
        return tuple(c % self.modulus for c in coeffs)

    def encode(self, sort, value):
        return self._norm(value)

    def sample(self, sort, rng):
        return self._norm(rng.randrange(-self.bound, self.bound) for _ in range(self.size))

    def blade(self, index: int, coeff: int = 1):
        v = [0] * self.size
        v[index] = coeff
        return self._norm(v)

    def const(self, name):
        if name.isdigit():
            return self.blade(0, int(name))
        if name == "zero":
            return self.blade(0, 0)
        if name == "one":
            return self.blade(0)
        if self.dims >= 5 and name in ("ep", "em"):
            return self.blade(1 << (3 if name == "ep" else 4))
        if name[0] == "e" and name[1:].isdigit() and 1 <= int(name[1:]) <= self.dims:
            return self.blade(1 << (int(name[1:]) - 1))
        raise KeyError(name)

    def product(self, a, b, mode: str):
        out = [0] * self.size
        for i, ai in enumerate(a):
            if not ai:
                continue
            row = self.sign[i]
            for j, bj in enumerate(b):
                if not bj or not row[j]:
                    continue
                if mode == "wedge" and i & j:
                    continue
                if mode == "lcont" and i & ~j:
                    continue
                out[i ^ j] += row[j] * ai * bj
        return self._norm(out)

    def apply(self, op, args):
        if op in ("gp", "wedge", "lcont"):
            return self.product(args[0], args[1], op)
        if op == "add":
            return self._norm(x + y for x, y in zip(*args))
        if op == "sub":
            return self._norm(x - y for x, y in zip(*args))
        if op == "neg":
            return self._norm(-x for x in args[0])
        if op == "rev":
            return self._norm(-x if n else x for x, n in zip(args[0], self.rev_neg))
        if op == "mov":
            return args[0]
        raise KeyError(op)


class CliffordEncoding:
    def __init__(self, family, width: int):
        self.family, self.width = family, width

    def self_check(self, rng) -> dict:
        """The XOR-form sign function used by the hardware must reproduce the algebra's
        defining relations on basis vectors: e_i e_i = metric, e_i e_j = -e_j e_i."""
        f = self.family
        m = CliffordModel(f.p, f.q, f.r)
        metric = [1] * f.p + [-1] * f.q + [0] * f.r
        ok, cases = True, 0
        for i in range(m.dims):
            cases += 1
            ok &= m.sign[1 << i][1 << i] == metric[i]
            for j in range(i):
                cases += 1
                ok &= m.sign[1 << i][1 << j] == -m.sign[1 << j][1 << i] != 0
        return {"check": "basis-vector relations of the blade sign function",
                "mode": "exhaustive", "cases": cases, "ok": bool(ok)}

    def summary(self) -> dict:
        f = self.family
        return {
            "sort MV": f"{1 << f.dims} coefficients x {self.width} bits "
                       f"({(1 << f.dims) * self.width} bits), blade index = basis-vector bitmask",
            "coefficients": f"two's complement, ring Z/2^{self.width} "
                            "(exact over Z while values fit)",
            "blade product": "target blade = i XOR j; sign = XOR of AND terms of the bits of i, j",
        }


class CliffordFamily:
    kind = "clifford"
    theories = {"CLIFFORD"}
    sorts = {"MV"}
    signature = SIGNATURE
    numeral_sort = "MV"
    hw_ops = ["gp", "wedge", "lcont", "add", "sub", "rev"]

    def __init__(self, params: dict):
        c = params["CLIFFORD"]
        try:
            self.p, self.q, self.r = int(c.get("p", 0)), int(c.get("q", 0)), int(c.get("r", 0))
        except ValueError:
            raise SpecError("CLIFFORD parameters p, q, r must be integers") from None
        self.dims = self.p + self.q + self.r
        if not 1 <= self.dims <= 6:
            raise SpecError(f"CLIFFORD dimension p+q+r = {self.dims} must be between 1 and 6")
        self.consts = {"zero": "MV", "one": "MV"}
        self.consts.update({f"e{i + 1}": "MV" for i in range(self.dims)})
        if self.dims >= 5:
            self.consts.update({"ep": "MV", "em": "MV"})
        self._alg = CliffordModel(self.p, self.q, self.r)

    def algebraic_model(self):
        return self._alg

    def encode(self, opts: dict):
        width = int(opts.get("width") or 16)
        if not 2 <= width <= 64:
            raise SpecError(f"coefficient width {width} must be between 2 and 64")
        return CliffordEncoding(self, width)

    def circuit_model(self, enc):
        return CliffordModel(self.p, self.q, self.r, modulus=1 << enc.width)

    def explore(self, enc, target, opts: dict) -> dict:
        w, size = enc.width, 1 << self.dims
        pairs = size * size
        regs = int(opts.get("regs") or 4)
        if regs < 2 or regs & (regs - 1):
            raise SpecError(f"register count {regs} must be a power of two >= 2")
        budget = int(opts.get("mult_budget") or 8)
        per_mult = target.mult_dsp(w, w)
        candidates = []
        for logp in range(self.dims + 1):
            lanes = 1 << logp
            candidates.append({"lanes": lanes, "multipliers": lanes,
                               "dsp_blocks": lanes * per_mult,
                               "product_cycles": pairs // lanes + 1})
        if opts.get("lanes"):
            lanes = int(opts["lanes"])
            if lanes not in [c["lanes"] for c in candidates]:
                raise SpecError(f"lanes={lanes} must be a power of two <= {size}")
            why = "fixed by --lanes"
        else:
            lanes = max(c["lanes"] for c in candidates if c["lanes"] <= max(budget, 1))
            why = f"fastest candidate within the multiplier budget ({budget})"
        chosen = next(c for c in candidates if c["lanes"] == lanes)
        return {
            "architecture": f"multivector register file + {lanes} multiply-accumulate lane(s)",
            "selection": why,
            "candidates": candidates,
            "params": {"W": w, "NB": self.dims, "LOGP": lanes.bit_length() - 1,
                       "LOGR": regs.bit_length() - 1},
            "storage": {
                "register file": f"{regs} multivectors x {size} blades x {w} bits (flip-flops)",
                "accumulators": f"{size} x {w} bits",
            },
            "cycles": {"gp/wedge/lcont": chosen["product_cycles"], "add/sub/rev/mov": 1},
            "estimate": {"dsp_blocks": chosen["dsp_blocks"],
                         "register_bits": (regs + 1) * size * w},
            "opcodes": OPCODES,
        }

    # ---- RTL ---------------------------------------------------------------------------
    ports = ["rst", "start", "op", "rd", "rs1", "rs2", "busy", "done",
             "we", "wreg", "wblade", "wdata", "rreg", "rblade", "rdata"]
    library = ["ca_clifford_core.v"]

    def generate(self, enc, arch, top: str) -> dict:
        p = arch["params"]
        w, nb, logr = p["W"], p["NB"], p["LOGR"]
        swaps = [f"(i[{a}] & j[{b}])" for a in range(nb) for b in range(a)]
        negs = [f"(i[{m}] & j[{m}])" for m in range(self.p, self.p + self.q)]
        zeros = [f"(i[{m}] & j[{m}])" for m in range(self.p + self.q, nb)]
        sign_v = f"""// Generated by chipalgebra: sign of the blade product in Cl({self.p},{self.q},{self.r}).
// neg  = parity of the transpositions needed to sort the basis vectors of blade i followed by
//        blade j, xor the parity of shared basis vectors that square to -1.
// zero = the blades share a basis vector that squares to 0.
module ca_clifford_sign (
    input  wire [{nb - 1}:0] i,
    input  wire [{nb - 1}:0] j,
    output wire       neg,
    output wire       zero
);
    assign neg  = {' ^ '.join(swaps + negs) or "1'b0"};
    assign zero = {' | '.join(zeros) or "1'b0"};
endmodule
"""
        top_v = f"""// Generated by chipalgebra: Cl({self.p},{self.q},{self.r}) multivector core, {w}-bit coefficients.
// op: 0 gp, 1 wedge, 2 lcont (left contraction), 3 add, 4 sub, 5 rev, 6 mov.  rd <- rs1 op rs2
module {top} (
    input  wire        clk,
    input  wire        rst,
    input  wire        start,
    input  wire [2:0]  op,
    input  wire [{logr - 1}:0]  rd,
    input  wire [{logr - 1}:0]  rs1,
    input  wire [{logr - 1}:0]  rs2,
    output wire        busy,
    output wire        done,
    input  wire        we,
    input  wire [{logr - 1}:0]  wreg,
    input  wire [{nb - 1}:0]  wblade,
    input  wire [{w - 1}:0] wdata,
    input  wire [{logr - 1}:0]  rreg,
    input  wire [{nb - 1}:0]  rblade,
    output wire [{w - 1}:0] rdata
);
    ca_clifford_core #(.W({w}), .NB({nb}), .LOGP({p['LOGP']}), .LOGR({logr})) u_core (
        .clk(clk), .rst(rst), .start(start), .op(op), .rd(rd), .rs1(rs1), .rs2(rs2),
        .busy(busy), .done(done),
        .we(we), .wreg(wreg), .wblade(wblade), .wdata(wdata),
        .rreg(rreg), .rblade(rblade), .rdata(rdata)
    );
endmodule
"""
        return {"ca_clifford_sign.v": sign_v, f"{top}.v": top_v}

    def testbench(self, enc, arch, top: str, rng) -> str:
        p = arch["params"]
        w, nb, logr = p["W"], p["NB"], p["LOGR"]
        nregs = 1 << logr
        alg, circ = self._alg, self.circuit_model(enc)
        full = CliffordModel(self.p, self.q, self.r, bound=1 << (w - 1))
        sparse = CliffordModel(self.p, self.q, self.r, bound=4)
        ref_zero = alg.blade(0, 0)
        regs_alg = [ref_zero] * nregs   # integer shadow, reduced only when compared
        regs = [None] * nregs                  # bit-model contents (None = never written)
        body = []

        def load(r, value):
            regs_alg[r], regs[r] = value, circ.encode("MV", value)
            body.extend(f"        wr({r}, {b}, {w}'h{c:x});" for b, c in enumerate(regs[r]))

        def execute(op, rd, rs1, rs2):
            args = [rs1] if op in ("rev", "mov") else [rs1, rs2]
            regs_alg[rd] = alg.apply(op, [regs_alg[r] for r in args])
            regs[rd] = circ.apply(op, [regs[r] for r in args])
            assert regs[rd] == circ.encode("MV", regs_alg[rd]), f"circuit model disagrees with algebraic model: {op}"
            body.append(f'        $display("check: r{rd} = {op}(r{rs1}, r{rs2})");')
            body.append(f"        exec({OPCODES[op]}, {rd}, {rs1}, {rs2});")
            body.extend(f"        chk({rd}, {b}, {w}'h{c:x});" for b, c in enumerate(regs[rd]))

        a, b, c = 0, 1, nregs - 1
        load(a, sparse.sample("MV", rng))
        load(b, sparse.sample("MV", rng))
        for op in ("gp", "wedge", "lcont", "add", "sub", "rev", "mov"):
            execute(op, c, a, b)
        execute("gp", c, b, a)
        execute("gp", c, c, c)        # destination aliases both sources
        execute("wedge", a, a, c)     # destination aliases one source
        if (self.p, self.q, self.r) == (4, 1, 0) and w >= 12:
            # Conformal points: 2P = 2x + |x|^2 ni + 2no. P.P = 0, and (2P).(2Q) = -2 |x - y|^2.
            x, y = (3, -1, 4), (0, 2, -2)
            load(a, conformal_point(x))
            load(b, conformal_point(y))
            execute("gp", c, a, a)
            assert regs_alg[c] == ref_zero, "a conformal point must be null"
            execute("lcont", c, a, b)
            dist2 = sum((s - t) ** 2 for s, t in zip(x, y))
            assert regs_alg[c] == alg.blade(0, -2 * dist2), "point inner product must be -2 d^2"
        load(a, full.sample("MV", rng))   # full-range coefficients: wraps mod 2^W
        load(b, full.sample("MV", rng))
        for op in ("gp", "wedge", "lcont", "sub", "rev"):
            execute(op, c, a, b)
        lines = "\n".join(body)
        return f"""// Generated by chipalgebra: self-checking testbench for {top}.
`timescale 1ns/1ps
module tb;
    reg clk = 0, rst = 1, start = 0, we = 0;
    reg  [2:0] op = 0;
    reg  [{logr - 1}:0] rd = 0, rs1 = 0, rs2 = 0, wreg = 0, rreg = 0;
    reg  [{nb - 1}:0] wblade = 0, rblade = 0;
    reg  [{w - 1}:0] wdata = 0;
    wire [{w - 1}:0] rdata;
    wire busy, done;
    integer errors = 0;

    {top} dut (.clk(clk), .rst(rst), .start(start), .op(op), .rd(rd), .rs1(rs1), .rs2(rs2),
               .busy(busy), .done(done), .we(we), .wreg(wreg), .wblade(wblade), .wdata(wdata),
               .rreg(rreg), .rblade(rblade), .rdata(rdata));

    always #5 clk = ~clk;

    task wr(input [{logr - 1}:0] r, input [{nb - 1}:0] b, input [{w - 1}:0] d);
        begin
            @(negedge clk); wreg = r; wblade = b; wdata = d; we = 1;
            @(negedge clk); we = 0;
        end
    endtask

    task chk(input [{logr - 1}:0] r, input [{nb - 1}:0] b, input [{w - 1}:0] e);
        begin
            rreg = r; rblade = b;
            #1;
            if (rdata !== e) begin
                errors = errors + 1;
                if (errors <= 10) $display("MISMATCH r%0d blade %0d: got %h, expected %h", r, b, rdata, e);
            end
        end
    endtask

    task exec(input [2:0] o, input [{logr - 1}:0] d, input [{logr - 1}:0] s1, input [{logr - 1}:0] s2);
        begin
            @(negedge clk); op = o; rd = d; rs1 = s1; rs2 = s2; start = 1;
            @(negedge clk); start = 0;
            while (!done) @(negedge clk);
        end
    endtask

    initial begin
        repeat (3) @(negedge clk);
        rst = 0;
{lines}
        if (errors == 0) $display("PASS");
        else $display("FAIL: %0d mismatches", errors);
        $finish;
    end
endmodule
"""

    # ---- proofs ------------------------------------------------------------------------
    def prove(self, module, enc, arch, top, rtl_files, workdir, timeout) -> list[dict]:
        nb, size, alg = self.dims, 1 << self.dims, self._alg
        pairs = [(i, j) for i in reversed(range(size)) for j in reversed(range(size))]
        neg = "".join("1" if alg.sign[i][j] < 0 else "0" for i, j in pairs)
        zero = "".join("1" if alg.sign[i][j] == 0 else "0" for i, j in pairs)
        harness = f"""module formal_top (input wire [{nb - 1}:0] i, input wire [{nb - 1}:0] j);
    localparam [{size * size - 1}:0] NEG  = {size * size}'b{neg};
    localparam [{size * size - 1}:0] ZERO = {size * size}'b{zero};
    wire neg, zero;
    ca_clifford_sign dut (.i(i), .j(j), .neg(neg), .zero(zero));
    always @(*) begin
        assert(zero == ZERO[{{i, j}}]);
        if (!zero) assert(neg == NEG[{{i, j}}]);
    end
endmodule
"""
        files = [f for f in rtl_files if f.name == "ca_clifford_sign.v"]
        status, secs, detail = prove.sby("sign", harness, files, "formal_top", workdir,
                                         timeout=timeout)
        results = self._prove_symbolic(module, enc)
        results += [prove.result(
            "b+c", f"the Verilog sign logic matches the algebraic model on all {size * size} blade pairs",
            "SMT, all inputs", status, secs, detail)]
        results.append(self._prove_core(enc, arch, top, rtl_files, workdir, timeout))
        return results

    def _prove_symbolic(self, module, enc) -> list[dict]:
        """(a) and (b) by running the models on symbols: each coefficient of each side becomes
        a polynomial in the input coefficients, and equal polynomials mean equal values for
        every integer input."""
        alg, circ, size = self._alg, self.circuit_model(enc), 1 << self.dims
        fresh = itertools.count()

        def symbolic_mv():
            return tuple(Poly.symbol(next(fresh)) for _ in range(size))

        t0 = time.time()
        failed = []
        for idx, eq in enumerate(module.equations):
            names = sorted({s for s in (*eq.lhs.symbols(), *eq.rhs.symbols()) if s in module.vars})
            env = {v: symbolic_mv() for v in names}
            if evaluate(eq.lhs, env, alg) != evaluate(eq.rhs, env, alg):
                failed.append(eq.label or f"eq{idx + 1}")
        laws = prove.result(
            "a", f"all {len(module.equations)} laws hold in the algebraic model, over the integers",
            "symbolic expansion", "refuted" if failed else "proved", time.time() - t0,
            f"failing: {', '.join(failed)}" if failed else "")

        # (b) Each circuit operator, on symbols, must be the algebraic operator with its
        # coefficients reduced modulo 2^W. Two polynomials that agree modulo 2^W take equal
        # values in Z/2^W, so this covers every bit pattern.
        t0 = time.time()
        failed = []
        for op in self.hw_ops:
            args = [symbolic_mv() for _ in self.signature[op][0]]
            want = circ.encode("MV", alg.apply(op, args))
            got = circ.apply(op, [circ.encode("MV", a) for a in args])
            if want != got:
                failed.append(op)
        agree = prove.result(
            "b", f"every circuit-model operator equals the algebraic one modulo 2^{enc.width}",
            "symbolic expansion", "refuted" if failed else "proved", time.time() - t0,
            f"failing: {', '.join(failed)}" if failed else f"{len(self.hw_ops)} operators")
        return [laws, agree]

    def _prove_core(self, enc, arch, top, rtl_files, workdir, timeout) -> dict:
        """Bounded check of the assertions the core carries under `ifdef FORMAL`: one operation,
        started right after reset on arbitrary register contents, against the untimed sums."""
        lanes = 1 << arch["params"]["LOGP"]
        depth = (1 << (2 * self.dims)) // lanes + 6
        status, secs, detail = prove.sby("core", None, rtl_files, top, workdir, depth=depth,
                                         timeout=timeout)
        return prove.result(
            "c", "one operation on any register contents leaves the circuit model's result in rd "
                 "(any op, rd, rs1, rs2; started right after reset)",
            f"SMT, unrolled {depth} cycles", status, secs, detail)
