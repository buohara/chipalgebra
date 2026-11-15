"""Command line: `python -m chipalgebra build specs/cga.calg`."""
from __future__ import annotations

import argparse
import sys

from .pipeline import build
from .spec import SpecError
from .target import TARGETS


def _mark(ok: bool) -> str:
    return "ok  " if ok else "FAIL"


def _print_report(r: dict) -> None:
    print(f"module {r['module']}  (family {r['family']}, target {r['target']})")
    print("\nequations                      algebraic  circuit")
    for a, b in zip(r["algebraic_model"]["equations"], r["circuit_model"]["equations"]):
        print(f"  {a['label']:<28} {_mark(a['ok'])}       {_mark(b['ok'])}   x{a['trials']}")
        for side, res in (("algebraic model", a), ("circuit model", b)):
            if not res["ok"]:
                print(f"      {side} counterexample: {res['counterexample']}")
    enc = r["circuit_model"]
    print("\nencoding")
    for k, v in enc["encoding"].items():
        print(f"  {k}: {v}")
    sc = enc["self_check"]
    print(f"  {_mark(sc['ok'])} {sc['check']} ({sc['mode']}, {sc['cases']} cases)")
    bad = [h["op"] for h in enc["agreement"] if not h["ok"]]
    print(f"  {_mark(not bad)} circuit-model operators agree with the algebraic model"
          + (f" -- failing: {', '.join(bad)}" if bad else f" ({len(enc['agreement'])} operators)"))
    arch = r["architecture"]
    print(f"\narchitecture: {arch['architecture']}")
    if "selection" in arch:
        print(f"  selection: {arch['selection']}")
    for k, v in arch["storage"].items():
        print(f"  {k}: {v}")
    print(f"  cycles: {arch['cycles']}")
    print(f"  estimate: {arch['estimate']}")
    print("\nrtl")
    for name, res in r["rtl_checks"].items():
        if "skipped" in res:
            print(f"  skip {name}: {res['skipped']}")
        else:
            print(f"  {_mark(res['ok'])} {name} ({res['tool']})")
            if not res["ok"]:
                print("      " + res["output"].replace("\n", "\n      "))
    if "proofs" in r:
        print("\nproofs")
        for p in r["proofs"]:
            extra = f" [{p['detail']}]" if p["detail"] else ""
            print(f"  {p['status']:<8} ({p['obligation']}) {p['claim']}")
            print(f"           {p['method']}, {p['seconds']} s{extra}")
    print(f"\n  output: {r['outdir']}/  (top module {r['files']['top']})")
    print("\nRESULT: " + ("all checks passed" if r["ok"] else "CHECKS FAILED"))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="chipalgebra")
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build", help="run the full pipeline on a .calg spec")
    b.add_argument("spec")
    b.add_argument("-o", "--outdir", help="output directory (default build/<module>)")
    b.add_argument("--target", default="stratix10", choices=sorted(TARGETS))
    b.add_argument("--trials", type=int, default=8, help="random trials per equation/operator")
    b.add_argument("--seed", type=int, default=0)
    b.add_argument("--no-sim", action="store_true", help="skip RTL simulation")
    b.add_argument("--no-lint", action="store_true", help="skip RTL lint")
    b.add_argument("--prove", action="store_true",
                   help="attempt the proof obligations (needs sby, yosys, bitwuzla)")
    b.add_argument("--proof-timeout", type=int, default=300, help="seconds per proof")
    g = b.add_argument_group("clifford options")
    g.add_argument("--width", type=int, help="coefficient width in bits (default 16)")
    g.add_argument("--regs", type=int, help="multivector registers (default 4)")
    g.add_argument("--mult-budget", type=int, help="max parallel multipliers (default 8)")
    g.add_argument("--lanes", type=int, help="force the number of multiply lanes")
    args = ap.parse_args(argv)

    opts = {k: getattr(args, k) for k in ("width", "regs", "mult_budget", "lanes")}
    try:
        report = build(args.spec, args.outdir, args.target, args.trials, args.seed, opts,
                       run_sim=not args.no_sim, run_lint=not args.no_lint,
                       run_proofs=args.prove, proof_timeout=args.proof_timeout)
    except (SpecError, OSError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    _print_report(report)
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
