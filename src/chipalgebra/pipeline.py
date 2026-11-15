"""The chipalgebra pipeline: spec -> algebraic model -> circuit model -> architecture / Verilog.

Every stage records what it decided and what evidence supports it in the returned report
(also written to <outdir>/report.json). `report["ok"]` is False if any check failed.
"""
from __future__ import annotations

import json
import random
import re
import shutil
from pathlib import Path

from . import sim
from .families import resolve
from .model import check_equations, check_agreement, typecheck
from .spec import parse_file
from .target import TARGETS

RTL_LIB = Path(__file__).parent / "rtl"


def _quartus(outdir: Path, top: str, rtl_files, ports, target) -> list[Path]:
    """Project files for Quartus Prime Pro. Ports are virtual pins so the core can be compiled
    stand-alone for area/timing. Not validated here: Quartus is not part of the test loop."""
    qdir = outdir / "quartus"
    qdir.mkdir(exist_ok=True)
    qsf = [
        f'set_global_assignment -name FAMILY "{target.family}"',
        f"set_global_assignment -name DEVICE {target.device}",
        f"set_global_assignment -name TOP_LEVEL_ENTITY {top}",
        f"set_global_assignment -name SDC_FILE {top}.sdc",
    ]
    qsf += [f"set_global_assignment -name VERILOG_FILE ../rtl/{f.name}" for f in rtl_files]
    qsf += [f"set_instance_assignment -name VIRTUAL_PIN ON -to {p}" for p in ports]
    sdc = f"create_clock -name clk -period {target.clock_ns:.3f} [get_ports clk]\n"
    files = {f"{top}.qpf": f'PROJECT_REVISION = "{top}"\n', f"{top}.qsf": "\n".join(qsf) + "\n",
             f"{top}.sdc": sdc}
    for name, text in files.items():
        (qdir / name).write_text(text)
    return [qdir / name for name in files]


def build(spec_path, outdir=None, target: str = "stratix10", trials: int = 8, seed: int = 0,
          opts: dict | None = None, run_sim: bool = True, run_lint: bool = True,
          run_proofs: bool = False, proof_timeout: int = 300) -> dict:
    opts = opts or {}
    rng = random.Random(seed)
    tgt = TARGETS[target]

    # 1. specification
    module = parse_file(spec_path)
    family = resolve(module)
    typecheck(module, family)
    slug = re.sub(r"[^a-z0-9]+", "_", module.name.lower()).strip("_")
    top = f"{slug}_top"
    outdir = Path(outdir) if outdir else Path("build") / slug
    report = {"module": module.name, "family": family.kind, "target": tgt.name, "seed": seed,
              "outdir": str(outdir)}

    # 2. algebraic software model: the equations must hold in exact arithmetic
    alg = family.algebraic_model()
    report["algebraic_model"] = {
        "equations": [r.as_dict() for r in check_equations(module, alg, rng, trials)]}

    # 3. boolean circuit model: fixed-width operators, checked against the algebraic model
    #    and against the equations
    enc = family.encode(opts)
    circ = family.circuit_model(enc)
    report["circuit_model"] = {
        "encoding": enc.summary(),
        "self_check": enc.self_check(rng),
        "agreement": check_agreement(alg, circ, family, rng, trials),
        "equations": [r.as_dict() for r in check_equations(module, circ, rng, trials)],
    }

    # 4. architecture
    arch = family.explore(enc, tgt, opts)
    report["architecture"] = arch

    # 5. RTL
    rtl_dir, tb_dir = outdir / "rtl", outdir / "tb"
    rtl_dir.mkdir(parents=True, exist_ok=True)
    tb_dir.mkdir(exist_ok=True)
    rtl_files = []
    for name in family.library:
        shutil.copyfile(RTL_LIB / name, rtl_dir / name)
        rtl_files.append(rtl_dir / name)
    for name, text in family.generate(enc, arch, top).items():
        (rtl_dir / name).write_text(text)
        rtl_files.append(rtl_dir / name)
    tb_file = tb_dir / f"{top}_tb.v"
    tb_file.write_text(family.testbench(enc, arch, top, rng))
    quartus_files = _quartus(outdir, top, rtl_files, family.ports, tgt)
    report["files"] = {"top": top, "rtl": [str(f) for f in rtl_files], "testbench": str(tb_file),
                       "quartus": [str(f) for f in quartus_files]}

    # 6. RTL checks
    rtl = {}
    if run_lint:
        if sim.have("verilator"):
            ok, out = sim.lint(rtl_files, top)
            rtl["lint"] = {"tool": "verilator", "ok": ok, "output": out}
        else:
            rtl["lint"] = {"skipped": "verilator not found"}
    if run_sim:
        if sim.have("iverilog"):
            ok, out = sim.simulate(rtl_files + [tb_file], outdir / "sim")
            rtl["simulation"] = {"tool": "iverilog", "ok": ok, "output": out[-2000:]}
        else:
            rtl["simulation"] = {"skipped": "iverilog not found"}
    report["rtl_checks"] = rtl

    # 7. proofs (optional): claims established for every input, not just sampled ones
    if run_proofs:
        report["proofs"] = family.prove(module, enc, arch, top, rtl_files, outdir / "proofs",
                                        proof_timeout)

    checks = report["algebraic_model"]["equations"] + report["circuit_model"]["equations"]
    checks += report["circuit_model"]["agreement"] + [report["circuit_model"]["self_check"]]
    checks += [c for c in rtl.values() if "ok" in c]
    report["ok"] = (all(c["ok"] for c in checks)
                    and not any(p["status"] == "refuted" for p in report.get("proofs", [])))
    (outdir / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    return report
