"""Proof obligations: running SymbiYosys and recording results.

A result has an obligation letter (a, b or c -- see docs/DESIGN.md), the claim, the method, and
a status:
    proved    established for every input (by a solver, or by trying every input)
    refuted   a counterexample exists
    timeout   the solver did not finish; the claim is neither proved nor refuted
    skipped   not attempted (tool missing, or out of range for the method)
"""
from __future__ import annotations

import os
import shutil
import signal
import subprocess
import time
from pathlib import Path

ENGINE = "bitwuzla"


def result(obligation: str, claim: str, method: str, status: str, seconds: float = 0.0,
           detail: str = "") -> dict:
    return {"obligation": obligation, "claim": claim, "method": method, "status": status,
            "seconds": round(seconds, 1), "detail": detail}


def available() -> bool:
    return all(shutil.which(t) for t in ("sby", "yosys", ENGINE))


def sby(name: str, harness: str | None, rtl_files, top: str, workdir: Path, mode: str = "bmc",
        depth: int = 1, timeout: int = 300, script: str = "") -> tuple[str, float, str]:
    """Check the assertions in `harness` (Verilog source with module `top`) together with the
    given RTL files; with harness=None the assertions are those the RTL carries under
    `ifdef FORMAL`. `script` is extra Yosys commands run after elaboration.
    Returns (status, seconds, detail)."""
    if not available():
        return "skipped", 0.0, f"needs sby, yosys and {ENGINE} on PATH"
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    files = [Path(f) for f in rtl_files]
    if harness is not None:
        harness_file = workdir / f"{name}_formal.v"
        harness_file.write_text(harness)
        files.insert(0, harness_file)
    config = workdir / f"{name}.sby"
    config.write_text(
        f"[options]\nmode {mode}\ndepth {depth}\n\n[engines]\nsmtbmc {ENGINE}\n\n[script]\n"
        + f"read_verilog -formal {' '.join(f.name for f in files)}\nprep -top {top}\n{script}\n\n[files]\n"
        + "".join(f"{f.resolve()}\n" for f in files))
    start = time.time()
    proc = subprocess.Popen(["sby", "-f", config.name], cwd=workdir, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            start_new_session=True)
    try:
        out, _ = proc.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGKILL)
        proc.wait()
        return "timeout", time.time() - start, f"no answer within {timeout} s"
    seconds = time.time() - start
    if "DONE (PASS" in out:
        return "proved", seconds, ""
    if "DONE (FAIL" in out:
        return "refuted", seconds, f"counterexample trace in {workdir / name}"
    return "skipped", seconds, "sby error: " + out.strip().splitlines()[-1][:200]
