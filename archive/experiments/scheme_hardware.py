"""Generate, simulate and synthesise hardware for multiplication schemes.

Run:  PYTHONPATH=src python3 experiments/scheme_hardware.py [--synth]
"""
import random
import re
import subprocess
import sys
import time
from pathlib import Path

from chipalgebra import sim
from chipalgebra.bilinear import CliffordProduct, clifford_scheme, textbook
from chipalgebra.rtl_scheme import scheme_testbench, scheme_verilog

OUT = Path("build/schemes")
WIDTH = 16
CASES = [
    ("quaternion", CliffordProduct(0, 2)),
    ("space", CliffordProduct(3, 0)),
    ("motor", CliffordProduct(3, 0, 1, even=True)),
    ("cga_even", CliffordProduct(4, 1, even=True)),
    ("cga", CliffordProduct(4, 1)),
]


def synth(files, top):
    report = OUT / f"{top}.stat"
    script = (f"read_verilog {' '.join(str(f) for f in files)}; "
              f"synth_intel_alm -top {top} -family cyclonev -nobram; tee -o {report} stat")
    subprocess.run(["yosys", "-q", "-p", script], capture_output=True, text=True)
    out = report.read_text()
    count = lambda pat: sum(int(n) for n, _ in re.findall(rf"^\s*(\d+)\s+({pat})\s*$", out, re.M))
    return count(r"MISTRAL_MUL\w+"), count(r"MISTRAL_ALUT\w+"), count(r"MISTRAL_FF")


def main():
    do_synth = "--synth" in sys.argv
    OUT.mkdir(parents=True, exist_ok=True)
    rng = random.Random(2)
    print(f"{'design':<26}{'multipliers':>12}{'simulation':>12}" + ("   DSP blocks     LUTs      FFs" if do_synth else ""))
    for label, alg in CASES:
        n = len(alg.elems)
        for kind, scheme in (("textbook", textbook(alg.T)), ("scheme", clifford_scheme(alg))):
            assert scheme.proves(alg.T)
            name = f"{label}_{kind}"
            rtl = OUT / f"{name}.v"
            rtl.write_text(scheme_verilog(scheme, name, WIDTH))
            vectors = []
            for _ in range(40):
                a = [rng.randrange(1 << WIDTH) for _ in range(n)]
                b = [rng.randrange(1 << WIDTH) for _ in range(n)]
                vectors.append((a, b, textbook(alg.T).apply(a, b, WIDTH)))
            tb = OUT / f"{name}_tb.v"
            tb.write_text(scheme_testbench(name, n, WIDTH, vectors))
            ok, _ = sim.simulate([rtl, tb], OUT / f"sim_{name}")
            line = f"{name:<26}{scheme.rank:>12}{'agrees' if ok else 'FAILS':>12}"
            if do_synth:
                t0 = time.time()
                dsp, luts, ffs = synth([rtl], name)
                line += f"{dsp:>13}{luts:>9}{ffs:>9}   ({time.time() - t0:.0f} s)"
            print(line, flush=True)


if __name__ == "__main__":
    main()
