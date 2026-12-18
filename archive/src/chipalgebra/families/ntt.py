"""Family: number-theoretic transform over a prime field (theories ZMOD{q} + NTT{n}).

Algebraic model       NttAlgebra           exact integers mod q, transform by its O(n^2) definition
Encoding              BarrettEncoding  canonical residues in ceil(log2 q) bits, Barrett multiply
Circuit model         NttCircuit / NttCoreModel   mirrors rtl/ca_ntt_core.v operation for operation
Architecture          one butterfly, in-place, alternating DIF/DIT (no bit-reversal pass)
"""
from __future__ import annotations

from dataclasses import dataclass

from .. import prove
from ..spec import SpecError

_EE = (("Elt", "Elt"), "Elt")
_VV = (("Vec", "Vec"), "Vec")
SIGNATURE = {
    "add": _EE, "sub": _EE, "mul": _EE, "neg": (("Elt",), "Elt"),
    "ntt": (("Vec",), "Vec"), "intt": (("Vec",), "Vec"),
    "vadd": _VV, "vsub": _VV, "vmul": _VV,
    "conv": _VV,  # cyclic convolution: specification-only ("ghost") operator
}


def _is_prime(q: int) -> bool:
    if q < 2:
        return False
    d = 2
    while d * d <= q:
        if q % d == 0:
            return False
        d += 1
    return True


def find_root(q: int, n: int) -> int:
    """Smallest primitive n-th root of unity mod prime q (n a power of two)."""
    for x in range(2, q):
        if pow(x, n // 2, q) == q - 1:
            return x
    raise SpecError(f"no primitive {n}-th root of unity mod {q}")


def bitrev(x: int, bits: int) -> int:
    return int(format(x, f"0{bits}b")[::-1], 2)


class NttAlgebra:
    """Algebraic software model: Z/q and the length-n transform X[k] = sum_j x[j] w^(jk)."""

    sorts = {"Elt", "Vec"}

    def __init__(self, q: int, n: int, omega: int):
        self.q, self.n, self.omega = q, n, omega
        self.pw = [pow(omega, k, q) for k in range(n)]
        self.ninv = pow(n, -1, q)

    def sample(self, sort, rng):
        if sort == "Elt":
            return rng.randrange(self.q)
        return tuple(rng.randrange(self.q) for _ in range(self.n))

    def const(self, name):
        if name.isdigit():
            return int(name) % self.q
        return {"zero": 0, "one": 1 % self.q}[name]

    def _dft(self, v, sign):
        n, q, pw = self.n, self.q, self.pw
        return tuple(sum(x * pw[(sign * j * k) % n] for j, x in enumerate(v)) % q for k in range(n))

    def apply(self, op, args):
        q = self.q
        if op == "add":
            return (args[0] + args[1]) % q
        if op == "sub":
            return (args[0] - args[1]) % q
        if op == "mul":
            return (args[0] * args[1]) % q
        if op == "neg":
            return -args[0] % q
        if op == "ntt":
            return self._dft(args[0], 1)
        if op == "intt":
            return tuple(x * self.ninv % q for x in self._dft(args[0], -1))
        a, b = args
        if op == "vadd":
            return tuple((x + y) % q for x, y in zip(a, b))
        if op == "vsub":
            return tuple((x - y) % q for x, y in zip(a, b))
        if op == "vmul":
            return tuple((x * y) % q for x, y in zip(a, b))
        if op == "conv":
            n = self.n
            return tuple(sum(a[i] * b[(k - i) % n] for i in range(n)) % q for k in range(n))
        raise KeyError(op)


@dataclass
class BarrettEncoding:
    """Canonical residues in w bits; multiplication by Barrett reduction with k = 2w."""

    q: int

    def __post_init__(self):
        self.w = (self.q - 1).bit_length()
        self.k = 2 * self.w
        self.m = (1 << self.k) // self.q

    def add(self, a, b):
        s = a + b
        return s - self.q if s >= self.q else s

    def sub(self, a, b):
        d = a - b
        return d + self.q if d < 0 else d

    def mul(self, a, b):
        w = self.w
        p = a * b
        t = ((p * self.m) >> self.k) & ((1 << w) - 1)
        d = (p - t * self.q) & ((1 << (w + 2)) - 1)
        return d - self.q if d >= self.q else d

    def self_check(self, rng) -> dict:
        """Compare the circuit-model multiply against a*b mod q: exhaustively when q is small."""
        q = self.q
        if q <= 1024:
            pairs = ((a, b) for a in range(q) for b in range(q))
            mode, count = "exhaustive", q * q
        else:
            edge = [0, 1, 2, q - 2, q - 1, q // 2, (1 << (self.w - 1)) % q]
            cases = [(a, b) for a in edge for b in edge]
            cases += [(rng.randrange(q), rng.randrange(q)) for _ in range(20000)]
            pairs, mode, count = cases, "random+edges", len(cases)
        ok = all(self.mul(a, b) == a * b % q for a, b in pairs)
        return {"check": "barrett multiply == a*b mod q", "mode": mode, "cases": count, "ok": ok}

    def summary(self) -> dict:
        return {
            "sort Elt": f"{self.w}-bit unsigned canonical residue in [0, {self.q})",
            "sort Vec": f"RAM of n words x {self.w} bits",
            "add/sub": "w+1-bit add/subtract with one conditional correction",
            "mul": f"Barrett: k={self.k}, m=floor(2^k/q)={self.m}, one conditional subtract",
        }


class NttCoreModel:
    """Functional mirror of rtl/ca_ntt_core.v, including the natural/bit-reversed `br` state."""

    def __init__(self, enc: BarrettEncoding, n: int, omega: int):
        self.enc, self.n, self.logn = enc, n, n.bit_length() - 1
        self.rom = [pow(omega, k, enc.q) for k in range(n)]
        self.ninv = pow(n, -1, enc.q)
        self.mem = [0] * n
        self.br = False

    def _x(self, addr):
        return bitrev(addr, self.logn) if self.br else addr

    def write(self, addr, value):
        self.mem[self._x(addr)] = value

    def read(self, addr):
        return self.mem[self._x(addr)]

    def load(self, values):
        for a, v in enumerate(values):
            self.write(a, v)

    def dump(self):
        return tuple(self.read(a) for a in range(self.n))

    def transform(self, inv: bool):
        enc, n, mem = self.enc, self.n, self.mem
        dit = self.br
        lens = [1 << s for s in range(self.logn)]
        if not dit:
            lens.reverse()
        for ln in lens:
            tstep = n // (2 * ln)
            for blk in range(0, n, 2 * ln):
                for j in range(ln):
                    idx = j * tstep
                    tw = self.rom[(-idx) % n if inv else idx]
                    pa, pb = blk | j, blk | j | ln
                    u, v = mem[pa], mem[pb]
                    if dit:
                        t = enc.mul(v, tw)
                        mem[pa], mem[pb] = enc.add(u, t), enc.sub(u, t)
                    else:
                        mem[pa], mem[pb] = enc.add(u, v), enc.mul(enc.sub(u, v), tw)
        self.br = not self.br
        if inv:
            for a in range(n):
                mem[a] = enc.mul(mem[a], self.ninv)

    def cycles(self, inv: bool) -> int:
        return self.n * self.logn + (2 * self.n if inv else 0)


class NttCircuit:
    """Boolean circuit model of the spec's operators, built from the encoding and the core model."""

    sorts = {"Elt", "Vec"}

    def __init__(self, enc: BarrettEncoding, alg: NttAlgebra):
        self.enc, self.alg = enc, alg

    def sample(self, sort, rng):
        return self.alg.sample(sort, rng)

    def encode(self, sort, value):
        return value  # canonical residues are their own encoding

    def const(self, name):
        return self.alg.const(name)

    def apply(self, op, args):
        enc = self.enc
        if op == "add":
            return enc.add(*args)
        if op == "sub":
            return enc.sub(*args)
        if op == "mul":
            return enc.mul(*args)
        if op == "neg":
            return enc.sub(0, args[0])
        if op in ("ntt", "intt"):
            core = NttCoreModel(enc, self.alg.n, self.alg.omega)
            core.load(args[0])
            core.transform(op == "intt")
            return core.dump()
        if op in ("vadd", "vsub", "vmul"):
            f = getattr(enc, op[1:])
            return tuple(f(x, y) for x, y in zip(*args))
        return self.alg.apply(op, args)  # ghost operators


class NttFamily:
    kind = "ntt"
    theories = {"ZMOD", "NTT"}
    sorts = {"Elt", "Vec"}
    signature = SIGNATURE
    consts = {"zero": "Elt", "one": "Elt"}
    numeral_sort = "Elt"
    hw_ops = ["add", "sub", "mul", "neg", "ntt", "intt", "vadd", "vsub", "vmul"]

    def __init__(self, params: dict):
        zmod, ntt = params.get("ZMOD"), params.get("NTT")
        if zmod is None or ntt is None:
            raise SpecError("an NTT spec must include both ZMOD{q: ...} and NTT{n: ...}")
        try:
            self.q, self.n = int(zmod["q"]), int(ntt["n"])
        except (KeyError, ValueError):
            raise SpecError("expected integer parameters ZMOD{q: ...} and NTT{n: ...}") from None
        q, n = self.q, self.n
        if not _is_prime(q):
            raise SpecError(f"ZMOD modulus {q} is not prime (only prime fields are supported)")
        if n < 4 or n & (n - 1):
            raise SpecError(f"NTT length {n} must be a power of two >= 4")
        if (q - 1) % n:
            raise SpecError(f"no length-{n} NTT exists mod {q}: {n} does not divide q-1")
        if "omega" in ntt:
            self.omega = int(ntt["omega"])
            if pow(self.omega, n // 2, q) != q - 1:
                raise SpecError(f"omega={self.omega} is not a primitive {n}-th root of unity mod {q}")
        else:
            self.omega = find_root(q, n)
        self._alg = NttAlgebra(q, n, self.omega)

    def algebraic_model(self):
        return self._alg

    def encode(self, opts: dict):
        return BarrettEncoding(self.q)

    def circuit_model(self, enc):
        return NttCircuit(enc, self._alg)

    def explore(self, enc: BarrettEncoding, target, opts: dict) -> dict:
        n, w, logn = self.n, enc.w, self.n.bit_length() - 1
        dsp = target.mult_dsp(w, w) + target.mult_dsp(2 * w, w + 1)
        return {
            "architecture": "iterative radix-2, 1 butterfly, in-place, alternating DIF/DIT",
            "candidates_considered": 1,
            "params": {"W": w, "LOGN": logn, "Q": self.q, "M": enc.m,
                       "NINV": pow(n, -1, self.q), "omega": self.omega},
            "storage": {
                "coefficients": f"true dual-port RAM {n} x {w}",
                "twiddles": f"ROM {n} x {w} (w^k; inverse reads w^(n-k))",
            },
            "cycles": {"forward": n * logn, "inverse": n * logn + 2 * n},
            "estimate": {
                "ram_blocks": target.ram_blocks(n, w) + target.ram_blocks(n, w),
                "dsp_blocks": dsp,
                "note": "t*q constant multiply assumed to map to shift-add logic",
            },
        }

    # ---- RTL ---------------------------------------------------------------------------
    ports = ["rst", "start", "inv", "busy", "done", "addr", "we", "wdata", "rdata"]
    library = ["ca_modmul_barrett.v", "ca_dpram.v", "ca_ntt_core.v"]

    def generate(self, enc, arch, top: str) -> dict:
        """Return {filename: verilog text} for the design-specific RTL."""
        p = arch["params"]
        w, logn = p["W"], p["LOGN"]
        rom = [pow(self.omega, k, self.q) for k in range(self.n)]
        cases = "\n".join(f"            {logn}'d{k}: data <= {w}'d{x};" for k, x in enumerate(rom))
        rom_v = f"""// Generated by chipalgebra: twiddle ROM, data = {self.omega}^addr mod {self.q}.
module ca_ntt_twiddle_rom (
    input  wire            clk,
    input  wire [{logn - 1}:0] addr,
    output reg  [{w - 1}:0] data
);
    always @(posedge clk) begin
        case (addr)
{cases}
        endcase
    end
endmodule
"""
        top_v = f"""// Generated by chipalgebra: length-{self.n} NTT over Z/{self.q} (omega = {self.omega}).
module {top} (
    input  wire            clk,
    input  wire            rst,
    input  wire            start,
    input  wire            inv,
    output wire            busy,
    output wire            done,
    input  wire [{logn - 1}:0] addr,
    input  wire            we,
    input  wire [{w - 1}:0] wdata,
    output wire [{w - 1}:0] rdata
);
    ca_ntt_core #(
        .W({w}), .LOGN({logn}), .Q({w}'d{p['Q']}), .M({w + 1}'d{p['M']}), .NINV({w}'d{p['NINV']})
    ) u_core (
        .clk(clk), .rst(rst), .start(start), .inv(inv), .busy(busy), .done(done),
        .addr(addr), .we(we), .wdata(wdata), .rdata(rdata)
    );
endmodule
"""
        return {"ca_ntt_twiddle_rom.v": rom_v, f"{top}.v": top_v}

    def testbench(self, enc, arch, top: str, rng) -> str:
        """Self-checking testbench; expected values come from the circuit model, which is
        itself asserted against the algebraic model here."""
        alg, n = self._alg, self.n
        w, logn = arch["params"]["W"], arch["params"]["LOGN"]
        core = NttCoreModel(enc, n, self.omega)
        body = []

        def load(vec):
            core.load(vec)
            body.extend(f"        wr({a}, {v});" for a, v in enumerate(vec))

        def run(inv):
            core.transform(inv)
            body.append(f"        run({int(inv)});")

        def check(expected, what):
            assert core.dump() == tuple(expected), f"circuit model disagrees with algebraic model: {what}"
            body.append(f'        $display("check: {what}");')
            body.extend(f"        chk({a}, {v});" for a, v in enumerate(expected))

        x, y = alg.sample("Vec", rng), alg.sample("Vec", rng)
        fx = alg.apply("ntt", [x])
        load(x)
        run(False)
        check(fx, "forward (DIF) == ntt(x)")
        run(True)
        check(x, "inverse (DIT) recovers x")
        run(False)
        run(False)
        check(alg.apply("ntt", [fx]), "forward twice (DIF, DIT) == ntt(ntt(x))")
        run(False)
        load(y)
        run(True)
        check(alg.apply("intt", [y]), "load in bit-reversed state, inverse (DIT) == intt(y)")
        run(True)
        run(False)
        check(alg.apply("intt", [y]), "inverse (DIF) then forward (DIT) is the identity")
        lines = "\n".join(body)
        return f"""// Generated by chipalgebra: self-checking testbench for {top}.
`timescale 1ns/1ps
module tb;
    reg clk = 0, rst = 1, start = 0, inv = 0, we = 0;
    reg  [{logn - 1}:0] addr = 0;
    reg  [{w - 1}:0] wdata = 0;
    wire [{w - 1}:0] rdata;
    wire busy, done;
    integer errors = 0;

    {top} dut (.clk(clk), .rst(rst), .start(start), .inv(inv), .busy(busy), .done(done),
               .addr(addr), .we(we), .wdata(wdata), .rdata(rdata));

    always #5 clk = ~clk;

    task wr(input [{logn - 1}:0] a, input [{w - 1}:0] d);
        begin
            @(negedge clk); addr = a; wdata = d; we = 1;
            @(negedge clk); we = 0;
        end
    endtask

    task chk(input [{logn - 1}:0] a, input [{w - 1}:0] e);
        begin
            @(negedge clk); addr = a;
            @(negedge clk);
            if (rdata !== e) begin
                errors = errors + 1;
                if (errors <= 10) $display("MISMATCH addr %0d: got %0d, expected %0d", a, rdata, e);
            end
        end
    endtask

    task run(input i);
        begin
            @(negedge clk); inv = i; start = 1;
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
        w, q = enc.w, self.q
        harness = f"""module formal_top (input wire [{w - 1}:0] a, input wire [{w - 1}:0] b);
    wire [{w - 1}:0] r;
    ca_modmul_barrett #(.W({w}), .Q({w}'d{q}), .M({w + 1}'d{enc.m})) dut (.a(a), .b(b), .r(r));
    wire [{2 * w - 1}:0] p = a * b;
    always @(*) begin
        assume(a < {w}'d{q});
        assume(b < {w}'d{q});
        assert(r == p % {2 * w}'d{q});
    end
endmodule
"""
        files = [f for f in rtl_files if f.name == "ca_modmul_barrett.v"]
        status, secs, detail = prove.sby("barrett", harness, files, "formal_top", workdir,
                                         timeout=timeout)
        return [
            prove.result("b+c", f"the Verilog multiplier returns a*b mod {q} for all a, b < {q}",
                         "SMT, all inputs", status, secs, detail),
            prove.result("c", "the NTT core computes the transform", "-", "skipped",
                         detail="not yet attempted"),
        ]
