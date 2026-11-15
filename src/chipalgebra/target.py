"""FPGA target descriptors and first-order resource estimates.

The estimates are deliberately crude (no synthesis tool is in the loop yet); they exist so the
architecture explorer has something to rank candidates with. Real numbers come from Quartus.
"""
from __future__ import annotations

import math
from dataclasses import dataclass


@dataclass(frozen=True)
class Target:
    name: str
    family: str          # Quartus FAMILY string
    device: str          # Quartus DEVICE string
    clock_ns: float      # clock constraint written to the SDC
    ram_block_bits: int  # capacity of one block RAM
    dsp_small: int       # widest operand for which two multipliers share a DSP block
    dsp_large: int       # widest operand that fits one multiplier per DSP block

    def mult_dsp(self, wa: int, wb: int) -> float:
        """Estimated DSP blocks for one wa x wb multiplier."""
        w = max(wa, wb)
        if w <= self.dsp_small:
            return 0.5
        if w <= self.dsp_large:
            return 1.0
        return float(math.ceil(wa / self.dsp_large) * math.ceil(wb / self.dsp_large))

    def ram_blocks(self, depth: int, width: int) -> int:
        return math.ceil(depth * width / self.ram_block_bits)


TARGETS = {
    "stratix10": Target(
        name="stratix10",
        family="Stratix 10",
        device="1SG280LU2F50E2VG",
        clock_ns=10.0,
        ram_block_bits=20480,  # M20K
        dsp_small=18,
        dsp_large=27,
    ),
}
