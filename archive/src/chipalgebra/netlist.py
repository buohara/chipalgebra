"""Prove what a Verilog datapath computes, by evaluating its netlist on symbols.

Yosys reads the Verilog and writes the netlist as JSON. For a datapath built only from
additions, subtractions and multiplications, every signal is then a polynomial in the input
coefficients, with integer coefficients taken modulo 2^width of the signal. Comparing the
polynomial at each result register with the algebra's product table establishes, for every
input, what the hardware returns. The Verilog generator is not trusted: only Yosys's reading of
the Verilog and this evaluator are.
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

from .symbolic import Poly


class Unsupported(Exception):
    pass


def read_netlist(verilog: Path, top: str, workdir: Path) -> dict:
    workdir.mkdir(parents=True, exist_ok=True)
    out = workdir / f"{top}.json"
    script = f"read_verilog {verilog}; hierarchy -top {top}; proc; opt_clean; write_json {out}"
    subprocess.run(["yosys", "-q", "-p", script], check=True, capture_output=True, text=True)
    return json.loads(out.read_text())["modules"][top]


def prove_product_datapath(module: dict, table, denominator: int, width: int) -> tuple[bool, str]:
    """Check that output port `c` holds, one clock after inputs `a` and `b`, the product given
    by `table` (table[i][j][k]) modulo 2^width, computed as numerator / denominator."""
    n = len(table)
    shift = denominator.bit_length() - 1
    ports, cells = module["ports"], module["cells"]
    driver = {}
    for op in "ab":
        for idx, bit in enumerate(ports[op]["bits"]):
            driver[bit] = ("in", op, idx)
    for cname, cell in cells.items():
        out_port = "Q" if cell["type"] in ("$dff", "$sdff", "$dffe") else "Y"
        for idx, bit in enumerate(cell["connections"].get(out_port, [])):
            driver[bit] = ("cell", cname, idx)
    symbol = {("a", i): Poly.symbol(i) for i in range(n)}
    symbol.update({("b", i): Poly.symbol(n + i) for i in range(n)})
    memo = {}

    def param(cell, key):
        v = cell["parameters"][key]
        return int(v, 2) if isinstance(v, str) else int(v)

    def cell_value(cname):
        if cname not in memo:
            cell = cells[cname]
            kind, conn = cell["type"], cell["connections"]
            if kind not in ("$add", "$sub", "$mul", "$neg"):
                raise Unsupported(f"cell type {kind}")
            if param(cell, "A_SIGNED") or (kind != "$neg" and param(cell, "B_SIGNED")):
                raise Unsupported("signed operands")
            x = word(conn["A"])
            y = word(conn["B"]) if kind != "$neg" else None
            v = {"$add": lambda: x + y, "$sub": lambda: x - y, "$mul": lambda: x * y,
                 "$neg": lambda: -x}[kind]()
            memo[cname] = reduce(v, len(conn["Y"]))
        return memo[cname]

    def reduce(v, bits):
        return v % (1 << bits)

    def word(bits):
        """The value of a list of bits (least significant first) as a polynomial."""
        total, pos = 0, 0
        while pos < len(bits):
            bit = bits[pos]
            if bit in ("0", "1"):
                total = total + (int(bit) << pos)
                pos += 1
                continue
            if bit not in driver:
                raise Unsupported(f"undriven bit {bit}")
            kind, src, start = driver[bit]
            length = 1
            while (pos + length < len(bits) and bits[pos + length] not in ("0", "1")
                   and driver.get(bits[pos + length]) == (kind, src, start + length)):
                length += 1
            if kind == "in":
                if start % width or length != width:
                    raise Unsupported("operand used other than as whole coefficients")
                value = symbol[(src, start // width)]
            else:
                if start != 0:
                    raise Unsupported("slice of an intermediate signal")
                value = reduce(cell_value(src), length)
            total = total + value * (1 << pos)
            pos += length
        return total

    a = [symbol[("a", i)] for i in range(n)]
    b = [symbol[("b", i)] for i in range(n)]
    registers = {}
    for cname, cell in cells.items():
        if cell["type"] == "$dff":
            for d, q in zip(cell["connections"]["D"], cell["connections"]["Q"]):
                registers[q] = d
    try:
        for k in range(n):
            q_bits = ports["c"]["bits"][k * width:(k + 1) * width]
            d_bits = [registers[q] for q in q_bits]
            kind, src, start = driver[d_bits[0]]
            if kind != "cell" or start != shift or any(
                    driver.get(bit) != ("cell", src, shift + i) for i, bit in enumerate(d_bits)):
                raise Unsupported("result is not bits [shift, shift + width) of one signal")
            got = cell_value(src)
            total_bits = len(cells[src]["connections"]["Y"])
            if total_bits < width + shift:
                raise Unsupported("numerator is too narrow for the shift")
            want = 0
            for i in range(n):
                for j in range(n):
                    if table[i][j][k]:
                        want = want + (denominator * int(table[i][j][k])) * (a[i] * b[j])
            if reduce(got, width + shift) != reduce(want, width + shift):
                return False, f"coefficient {k} differs from the product table"
    except Unsupported as e:
        return False, f"unsupported netlist: {e}"
    return True, f"{n} coefficients, {len(cells)} cells"
