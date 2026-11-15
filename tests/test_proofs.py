"""Proof obligations settled for every input: by a solver, or by trying every input."""
from pathlib import Path

import pytest

from chipalgebra import prove
from chipalgebra.pipeline import build

SPECS = Path(__file__).parent.parent / "specs"
needs_solver = pytest.mark.skipif(not prove.available(), reason="needs sby, yosys and bitwuzla")


def statuses(report):
    return {p["obligation"]: p["status"] for p in report["proofs"]}


@needs_solver
def test_gf256_is_proved_end_to_end(tmp_path):
    pytest.importorskip("numpy")
    report = build(SPECS / "gf256.calg", tmp_path, run_sim=False, run_lint=False, run_proofs=True)
    assert statuses(report) == {"a": "proved", "b": "proved", "b+c": "proved"}
    assert report["ok"]


@needs_solver
def test_broken_multiplier_is_refuted(tmp_path):
    report = build(SPECS / "gf256.calg", tmp_path, run_sim=False, run_lint=False)
    mul = tmp_path / "rtl" / "ca_gf2m_mul.v"
    mul.write_text(mul.read_text().replace("(a[0] & b[0])", "(a[0] & b[1])", 1))
    rtl = sorted((tmp_path / "rtl").glob("*.v"))
    family_cls = __import__("chipalgebra.families.gf2m", fromlist=["GF2mFamily"]).GF2mFamily
    result = family_cls({"GF2M": {"m": 8, "poly": 283}})._prove_core(
        report["files"]["top"], rtl, tmp_path / "proofs", 120)
    assert result["status"] == "refuted"


@needs_solver
def test_barrett_multiplier_small_modulus(tmp_path):
    spec = tmp_path / "t.calg"
    spec.write_text("fmod T is including ZMOD{q: 257} . including NTT{n: 16} . "
                    "var V : Vec . eq intt(ntt(V)) = V . endfm")
    report = build(spec, tmp_path / "out", run_sim=False, run_lint=False, run_proofs=True)
    assert report["proofs"][0]["status"] == "proved"


@needs_solver
def test_clifford_sign_and_small_core(tmp_path):
    spec = tmp_path / "t.calg"
    spec.write_text("fmod T is including CLIFFORD{p: 1, q: 1} . vars A B : MV . "
                    "eq gp(e2, e2) = neg(one) . endfm")
    report = build(spec, tmp_path / "out", opts={"width": 6, "lanes": 2, "regs": 2},
                   run_sim=False, run_lint=False, run_proofs=True)
    assert [(p["obligation"], p["status"]) for p in report["proofs"]] == [
        ("a", "proved"), ("b", "proved"), ("b+c", "proved"), ("c", "proved")]


def test_symbolic_prover_rejects_false_laws():
    from chipalgebra.families import resolve
    from chipalgebra.spec import parse

    def laws(*eqs):
        module = parse("fmod T is including CLIFFORD{p: 4, q: 1} . vars A B C : MV . "
                       + " ".join(f"eq {e} ." for e in eqs) + " endfm")
        family = resolve(module)
        return family._prove_symbolic(module, family.encode({}))[0]["status"]

    assert laws("gp(gp(A, B), C) = gp(A, gp(B, C))") == "proved"
    assert laws("gp(A, B) = gp(B, A)") == "refuted"
    assert laws("wedge(A, A) = zero") == "refuted"


def test_poly_arithmetic():
    from chipalgebra.symbolic import Poly

    x, y = Poly.symbol(0), Poly.symbol(1)
    assert (x + y) * (x - y) == x * x - y * y
    assert (x + 1) * (x + 1) - x * x - 2 * x == 1
    assert not (x - x)
    assert (65536 * x + 3 * y) % 65536 == 3 * y
