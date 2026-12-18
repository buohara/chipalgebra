"""Family: binary extension field GF(2^m) (theory GF2M{m, poly}).

`poly` is the reduction polynomial as an integer bitmask (283 = x^8+x^4+x^3+x+1, the AES field;
285 is the usual Reed-Solomon field).

Algebraic model   GF2mAlgebra   polynomials over GF(2): carry-less multiply, long division,
                                inverse by the extended Euclidean algorithm
Encoding          GF2mEncoding  m bits, polynomial basis. Each product bit is an XOR of
                                AND terms a[j] & b[k], derived from x^(j+k) mod poly
Circuit model     GF2mCircuit   evaluates those XOR/AND terms; inverse as a^(2^m - 2)
Architecture      combinational datapath with a registered result (one cycle)

The carrier is small, so for m <= 8 every obligation can be settled over all inputs.
"""
from __future__ import annotations

import time

from .. import prove
from ..model import evaluate
from ..spec import SpecError

_EE = (("Elt", "Elt"), "Elt")
SIGNATURE = {"add": _EE, "mul": _EE, "inv": (("Elt",), "Elt")}
OPCODES = {"add": 0, "mul": 1, "inv": 2}


def _polymod(a: int, poly: int) -> int:
    m = poly.bit_length() - 1
    while a.bit_length() > m:
        a ^= poly << (a.bit_length() - 1 - m)
    return a


def _clmul(a: int, b: int) -> int:
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def _irreducible(poly: int) -> bool:
    m = poly.bit_length() - 1
    return all(_polymod(poly, d) != 0 for d in range(2, 1 << (m // 2 + 1)))


class GF2mAlgebra:
    """GF(2)[x] / (poly), elements held as coefficient bitmasks."""

    sorts = {"Elt"}

    def __init__(self, m: int, poly: int):
        self.m, self.poly, self.size = m, poly, 1 << m

    def sample(self, sort, rng):
        return rng.randrange(self.size)

    def const(self, name):
        if name.isdigit():
            if int(name) >= self.size:
                raise SpecError(f"numeral {name} is not an element of GF(2^{self.m})")
            return int(name)
        return {"zero": 0, "one": 1}[name]

    def mul(self, a, b):
        return _polymod(_clmul(a, b), self.poly)

    def inv(self, a):
        """Extended Euclid over GF(2)[x]; inv(0) is defined as 0."""
        if a == 0:
            return 0
        # invariant: r0 = s0 * a and r1 = s1 * a (mod poly)
        r0, r1, s0, s1 = self.poly, a, 0, 1
        while r1:
            while r0.bit_length() >= r1.bit_length():
                shift = r0.bit_length() - r1.bit_length()
                r0 ^= r1 << shift
                s0 ^= s1 << shift
            r0, r1, s0, s1 = r1, r0, s1, s0
        return _polymod(s0, self.poly)   # r0 is now gcd(poly, a) = 1

    def apply(self, op, args):
        if op == "add":
            return args[0] ^ args[1]
        if op == "mul":
            return self.mul(*args)
        if op == "inv":
            return self.inv(args[0])
        raise KeyError(op)


class GF2mEncoding:
    def __init__(self, alg: GF2mAlgebra):
        self.alg, self.m = alg, alg.m
        m = self.m
        # terms[i] = the (j, k) pairs whose AND contributes to product bit i
        self.terms = [[] for _ in range(m)]
        for j in range(m):
            for k in range(m):
                reduced = _polymod(1 << (j + k), alg.poly)
                for i in range(m):
                    if reduced >> i & 1:
                        self.terms[i].append((j, k))

    def mul(self, a, b):
        r = 0
        for i, terms in enumerate(self.terms):
            bit = 0
            for j, k in terms:
                bit ^= (a >> j) & (b >> k)
            r |= (bit & 1) << i
        return r

    def inv(self, a):
        sq, acc = a, 1
        for _ in range(1, self.m):
            sq = self.mul(sq, sq)
            acc = self.mul(acc, sq)
        return acc

    def agreement(self):
        """Compare circuit-model mul and inv with the algebraic model on every input."""
        n, alg = self.alg.size, self.alg
        ok = all(self.mul(a, b) == alg.mul(a, b) for a in range(n) for b in range(n))
        ok = ok and all(self.inv(a) == alg.inv(a) for a in range(n))
        return ok, n * n + n

    def self_check(self, rng) -> dict:
        if self.m <= 8:
            ok, cases = self.agreement()
            mode = "exhaustive"
        else:
            n, alg, cases, mode = self.alg.size, self.alg, 20000, "random"
            pairs = [(rng.randrange(n), rng.randrange(n)) for _ in range(cases)]
            ok = all(self.mul(a, b) == alg.mul(a, b) and self.inv(a) == alg.inv(a) for a, b in pairs)
        return {"check": "XOR/AND multiply and inverse == polynomial arithmetic",
                "mode": mode, "cases": cases, "ok": ok}

    def summary(self) -> dict:
        ands = self.m * self.m
        xors = sum(len(t) - 1 for t in self.terms)
        return {
            "sort Elt": f"{self.m} bits, polynomial basis (bit i = coefficient of x^i)",
            "add": "bitwise XOR",
            "mul": f"each result bit is an XOR of AND terms: {ands} AND, {xors} XOR in total",
            "inv": f"a^(2^{self.m} - 2): {self.m - 1} squarings and {self.m - 1} multiplies",
        }


class GF2mCircuit:
    sorts = {"Elt"}

    def __init__(self, enc: GF2mEncoding):
        self.enc = enc

    def sample(self, sort, rng):
        return self.enc.alg.sample(sort, rng)

    def encode(self, sort, value):
        return value

    def const(self, name):
        return self.enc.alg.const(name)

    def apply(self, op, args):
        if op == "add":
            return args[0] ^ args[1]
        if op == "mul":
            return self.enc.mul(*args)
        if op == "inv":
            return self.enc.inv(args[0])
        raise KeyError(op)


class GF2mFamily:
    kind = "gf2m"
    theories = {"GF2M"}
    sorts = {"Elt"}
    signature = SIGNATURE
    consts = {"zero": "Elt", "one": "Elt"}
    numeral_sort = "Elt"
    hw_ops = ["add", "mul", "inv"]

    def __init__(self, params: dict):
        p = params["GF2M"]
        try:
            self.m, self.poly = int(p["m"]), int(p["poly"])
        except (KeyError, ValueError):
            raise SpecError("expected integer parameters GF2M{m: ..., poly: ...}") from None
        if not 2 <= self.m <= 16:
            raise SpecError(f"GF2M degree m = {self.m} must be between 2 and 16")
        if self.poly.bit_length() - 1 != self.m:
            raise SpecError(f"poly = {self.poly} does not have degree m = {self.m}")
        if not _irreducible(self.poly):
            raise SpecError(f"poly = {self.poly} is reducible, so the quotient is not a field")
        self._alg = GF2mAlgebra(self.m, self.poly)

    def algebraic_model(self):
        return self._alg

    def encode(self, opts: dict):
        return GF2mEncoding(self._alg)

    def circuit_model(self, enc):
        return GF2mCircuit(enc)

    def explore(self, enc, target, opts: dict) -> dict:
        m = self.m
        ands, xors = m * m, sum(len(t) - 1 for t in enc.terms)
        return {
            "architecture": "combinational datapath, registered result",
            "candidates_considered": 1,
            "params": {"M": m, "poly": self.poly},
            "storage": {"result register": f"{m} bits"},
            "cycles": {"add/mul/inv": 1},
            "estimate": {"dsp_blocks": 0, "ram_blocks": 0,
                         "multiplier_gates": {"and": ands, "xor": xors},
                         "multiplier_instances": 2 * m - 1},
            "opcodes": OPCODES,
        }

    # ---- RTL ---------------------------------------------------------------------------
    ports = ["rst", "start", "op", "a", "b", "done", "r"]
    library = ["ca_gf2m_core.v"]

    def generate(self, enc, arch, top: str) -> dict:
        m = self.m
        rows = "\n".join(
            f"    assign r[{i}] = " + " ^ ".join(f"(a[{j}] & b[{k}])" for j, k in terms) + ";"
            for i, terms in enumerate(enc.terms))
        mul_v = f"""// Generated by chipalgebra: multiplier for GF(2^{m}), reduction polynomial {self.poly}
// ({bin(self.poly)}). Product bit i collects a[j] & b[k] for every j, k with bit i set in
// x^(j+k) mod poly.
module ca_gf2m_mul (
    input  wire [{m - 1}:0] a,
    input  wire [{m - 1}:0] b,
    output wire [{m - 1}:0] r
);
{rows}
endmodule
"""
        top_v = f"""// Generated by chipalgebra: GF(2^{m}) arithmetic unit, reduction polynomial {self.poly}.
// op: 0 add, 1 mul, 2 inv (of a).  r and done are valid the cycle after start.
module {top} (
    input  wire       clk,
    input  wire       rst,
    input  wire       start,
    input  wire [1:0] op,
    input  wire [{m - 1}:0] a,
    input  wire [{m - 1}:0] b,
    output wire       done,
    output wire [{m - 1}:0] r
);
    ca_gf2m_core #(.M({m})) u_core (
        .clk(clk), .rst(rst), .start(start), .op(op), .a(a), .b(b), .done(done), .r(r)
    );
endmodule
"""
        return {"ca_gf2m_mul.v": mul_v, f"{top}.v": top_v}

    def testbench(self, enc, arch, top: str, rng) -> str:
        m, alg, circ = self.m, self._alg, self.circuit_model(enc)
        n = alg.size
        # kept short: the inverse chain is deep XOR logic, which is slow in an event-driven
        # simulator; full input coverage comes from the proofs
        cases = [("inv", a, 0) for a in [0, 1, n - 1] + [rng.randrange(n) for _ in range(29)]]
        cases += [(op, rng.randrange(n), rng.randrange(n)) for op in ("add", "mul") for _ in range(150)]
        body = []
        for op, a, b in cases:
            args = [a] if op == "inv" else [a, b]
            want = circ.apply(op, args)
            assert want == alg.apply(op, args), f"circuit model disagrees with algebraic model: {op}"
            body.append(f"        chk({OPCODES[op]}, {a}, {b}, {want});")
        lines = "\n".join(body)
        return f"""// Generated by chipalgebra: self-checking testbench for {top}.
`timescale 1ns/1ps
module tb;
    reg clk = 0, rst = 1, start = 0;
    reg  [1:0] op = 0;
    reg  [{m - 1}:0] a = 0, b = 0;
    wire [{m - 1}:0] r;
    wire done;
    integer errors = 0;

    {top} dut (.clk(clk), .rst(rst), .start(start), .op(op), .a(a), .b(b), .done(done), .r(r));

    always #5 clk = ~clk;

    task chk(input [1:0] o, input [{m - 1}:0] x, input [{m - 1}:0] y, input [{m - 1}:0] e);
        begin
            @(negedge clk); op = o; a = x; b = y; start = 1;
            @(negedge clk); start = 0;
            if (!done || r !== e) begin
                errors = errors + 1;
                if (errors <= 10) $display("MISMATCH op %0d a %0d b %0d: got %0d, expected %0d", o, x, y, r, e);
            end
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
        m, alg, n = self.m, self._alg, self._alg.size
        if m > 8:
            skipped = [prove.result(o, c, "exhaustion", "skipped", detail="only attempted for m <= 8")
                       for o, c in (("a", "the laws hold in the algebraic model"),
                                    ("b", "the circuit model agrees with the algebraic model"))]
            return skipped + [self._prove_core(top, rtl_files, workdir, timeout)]
        results = []

        # (a) every law of the spec, on every assignment of its variables
        t0 = time.time()
        try:
            import numpy as np
        except ImportError:
            results.append(prove.result("a", "the laws hold in the algebraic model", "exhaustion",
                                        "skipped", detail="needs numpy"))
        else:
            table = np.array([[alg.mul(a, b) for b in range(n)] for a in range(n)], dtype=np.uint16)
            inverse = np.array([alg.inv(a) for a in range(n)], dtype=np.uint16)

            class Grid:  # the algebraic model, applied to whole arrays of assignments at once
                def const(self, name):
                    return np.uint16(alg.const(name))

                def apply(self, op, args):
                    if op == "add":
                        return args[0] ^ args[1]
                    return table[args[0], args[1]] if op == "mul" else inverse[args[0]]

            failed, total = [], 0
            for idx, eq in enumerate(module.equations):
                names = sorted({s for s in (*eq.lhs.symbols(), *eq.rhs.symbols()) if s in module.vars})
                axes = np.meshgrid(*[np.arange(n, dtype=np.uint16)] * len(names), indexing="ij")
                env = {v: ax.ravel() for v, ax in zip(names, axes)}
                total += n ** len(names)
                if not np.all(evaluate(eq.lhs, env, Grid()) == evaluate(eq.rhs, env, Grid())):
                    failed.append(eq.label or f"eq{idx + 1}")
            results.append(prove.result(
                "a", f"all {len(module.equations)} laws hold in the algebraic model", "exhaustion",
                "refuted" if failed else "proved", time.time() - t0,
                detail=f"failing: {', '.join(failed)}" if failed else f"{total} assignments"))

        # (b) circuit model == algebraic model on every input
        t0 = time.time()
        ok, cases = enc.agreement()
        results.append(prove.result(
            "b", "circuit-model mul and inv agree with the algebraic model (add is XOR in both)",
            "exhaustion", "proved" if ok else "refuted", time.time() - t0, detail=f"{cases} inputs"))

        results.append(self._prove_core(top, rtl_files, workdir, timeout))
        return results

    def _prove_core(self, top, rtl_files, workdir, timeout) -> dict:
        """The Verilog against the field's definition: multiplication as a carry-less product
        followed by long division by the polynomial, and the inverse by its defining property."""
        m = self.m
        harness = f"""module formal_top (
    input wire clk, input wire start, input wire [1:0] op,
    input wire [{m - 1}:0] a, input wire [{m - 1}:0] b
);
    function [{m - 1}:0] ref_mul;
        input [{m - 1}:0] x, y;
        reg [{2 * m - 2}:0] p;
        integer i;
        begin
            p = 0;
            for (i = 0; i < {m}; i = i + 1) if (y[i]) p = p ^ (x << i);
            for (i = {2 * m - 2}; i >= {m}; i = i - 1) if (p[i]) p = p ^ ({m + 1}'d{self.poly} << (i - {m}));
            ref_mul = p[{m - 1}:0];
        end
    endfunction

    wire done;
    wire [{m - 1}:0] r;
    {top} dut (.clk(clk), .rst(1'b0), .start(start), .op(op), .a(a), .b(b), .done(done), .r(r));

    reg pending = 1'b0;
    reg [1:0] op_q;
    reg [{m - 1}:0] a_q, b_q;
    always @(posedge clk) begin
        pending <= start;
        op_q <= op;
        a_q <= a;
        b_q <= b;
    end
    always @(*) if (pending) begin
        assert(done);
        case (op_q)
            2'd0:    assert(r == (a_q ^ b_q));
            2'd1:    assert(r == ref_mul(a_q, b_q));
            2'd2:    assert(a_q == 0 ? r == 0 : ref_mul(a_q, r) == 1);
            default: assert(r == a_q);
        endcase
    end
endmodule
"""
        status, secs, detail = prove.sby("gf2m_core", harness, rtl_files, "formal_top", workdir,
                                         mode="prove", depth=2, timeout=timeout)
        return prove.result(
            "b+c", "the Verilog core computes add, mul and inv as polynomial arithmetic defines them",
            "SMT, induction over cycles", status, secs, detail=detail)
