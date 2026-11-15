"""End-to-end: spec -> encoding -> architecture -> Verilog -> lint + RTL simulation."""
from pathlib import Path

import pytest

from chipalgebra import sim
from chipalgebra.pipeline import build

SPECS = Path(__file__).parent.parent / "specs"
needs_tools = pytest.mark.skipif(not (sim.have("iverilog") and sim.have("verilator")),
                                 reason="needs iverilog and verilator")


def assert_ok(report):
    assert report["rtl_checks"]["lint"]["ok"], report["rtl_checks"]["lint"]["output"]
    assert report["rtl_checks"]["simulation"]["ok"], report["rtl_checks"]["simulation"]["output"]
    assert report["ok"]


@needs_tools
def test_ntt_12289(tmp_path):
    assert_ok(build(SPECS / "ntt_12289.calg", tmp_path, trials=2))


@needs_tools
@pytest.mark.parametrize("q, n", [(17, 4), (17, 16), (257, 32)])
def test_small_ntt(tmp_path, q, n):
    spec = tmp_path / "t.calg"
    spec.write_text(f"fmod T is including ZMOD{{q: {q}}} . including NTT{{n: {n}}} . "
                    "var V : Vec . eq intt(ntt(V)) = V . endfm")
    assert_ok(build(spec, tmp_path / "out"))


@needs_tools
@pytest.mark.parametrize("lanes", [1, 8, 32])
def test_cga(tmp_path, lanes):
    report = build(SPECS / "cga.calg", tmp_path, trials=3, opts={"lanes": lanes})
    assert_ok(report)
    assert report["architecture"]["cycles"]["gp/wedge/lcont"] == 1024 // lanes + 1


@needs_tools
def test_other_signature_and_width(tmp_path):
    spec = tmp_path / "t.calg"
    spec.write_text("fmod PGA is including CLIFFORD{p: 3, r: 1} . vars A B C : MV . "
                    "eq gp(gp(A, B), C) = gp(A, gp(B, C)) . eq gp(e4, e4) = zero . endfm")
    assert_ok(build(spec, tmp_path / "out", opts={"width": 24, "regs": 2}))


def test_false_equation_is_reported(tmp_path):
    spec = tmp_path / "t.calg"
    spec.write_text("fmod BAD is including CLIFFORD{p: 4, q: 1} . vars A B : MV . "
                    "eq [commutes] : gp(A, B) = gp(B, A) . endfm")
    report = build(spec, tmp_path / "out", run_sim=False, run_lint=False)
    assert not report["ok"]
    assert not report["algebraic_model"]["equations"][0]["ok"]


@needs_tools
def test_gf256(tmp_path):
    assert_ok(build(SPECS / "gf256.calg", tmp_path))


@needs_tools
def test_reed_solomon_field(tmp_path):
    spec = tmp_path / "t.calg"
    spec.write_text("fmod RS is including GF2M{m: 8, poly: 285} . vars A B : Elt . "
                    "eq mul(A, mul(B, inv(B))) = mul(A, mul(B, inv(B))) . eq mul(2, 128) = 29 . endfm")
    assert_ok(build(spec, tmp_path / "out"))
