"""Thin wrappers around Verilator (lint) and Icarus Verilog (simulation)."""
from __future__ import annotations

import shutil
import subprocess
from pathlib import Path


def have(tool: str) -> bool:
    return shutil.which(tool) is not None


def lint(files, top: str) -> tuple[bool, str]:
    cmd = ["verilator", "--lint-only", "-Wall", "-Wno-DECLFILENAME", "-Wno-UNUSEDSIGNAL",
           "--top-module", top]
    proc = subprocess.run(cmd + [str(f) for f in files], capture_output=True, text=True)
    return proc.returncode == 0, (proc.stdout + proc.stderr).strip()


def simulate(files, workdir: Path, top: str = "tb") -> tuple[bool, str]:
    """Compile and run a self-checking testbench; it must print PASS."""
    workdir.mkdir(parents=True, exist_ok=True)
    vvp = workdir / "sim.vvp"
    cmd = ["iverilog", "-g2005", "-s", top, "-o", str(vvp)] + [str(f) for f in files]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        return False, (proc.stdout + proc.stderr).strip()
    proc = subprocess.run(["vvp", "-n", str(vvp)], capture_output=True, text=True)
    out = (proc.stdout + proc.stderr).strip()
    lines = out.splitlines()
    return proc.returncode == 0 and "PASS" in lines and "FAIL" not in out, out
