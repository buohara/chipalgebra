"""Multiplication schemes: every scheme the search returns must be proven, and wrong ones rejected."""
import random
import shutil

import numpy as np
import pytest

from chipalgebra.bilinear import CliffordProduct, clifford_scheme, textbook
from chipalgebra.families.clifford import CliffordModel

EXPECTED = [   # (p, q, r, even) -> (dimension, textbook multiplications, found, extra bits)
    ((0, 1, 0, False), (2, 4, 3, 0)),      # complex numbers
    ((0, 2, 0, False), (4, 16, 8, 2)),     # quaternions
    ((2, 0, 0, False), (4, 16, 7, 1)),     # 2x2 real matrices
    ((3, 0, 0, False), (8, 64, 21, 1)),
    ((3, 0, 0, True), (4, 16, 8, 2)),
    ((1, 3, 0, False), (16, 256, 56, 3)),
    ((3, 0, 1, False), (16, 192, 84, 1)),
    ((3, 0, 1, True), (8, 48, 24, 2)),     # dual quaternions
    ((4, 1, 0, True), (16, 256, 56, 3)),
    ((4, 1, 0, False), (32, 1024, 147, 2)),
]


@pytest.mark.parametrize("sig, want", EXPECTED)
def test_search_finds_proven_schemes(sig, want):
    p, q, r, even = sig
    alg = CliffordProduct(p, q, r, even=even)
    scheme = clifford_scheme(alg, tries=120)
    assert scheme.proves(alg.T)
    assert (len(alg.elems), textbook(alg.T).rank, scheme.rank, scheme.extra_bits) == want
    assert scheme.staged_additions() <= scheme.additions()


def test_product_table_matches_the_clifford_model():
    alg, model = CliffordProduct(4, 1), CliffordModel(4, 1, 0)
    rng = random.Random(0)
    a = [rng.randrange(-99, 99) for _ in range(32)]
    b = [rng.randrange(-99, 99) for _ in range(32)]
    assert textbook(alg.T).apply(a, b) == list(model.product(tuple(a), tuple(b), "gp"))


def test_wraparound_arithmetic_with_extra_bits():
    alg = CliffordProduct(4, 1, even=True)
    scheme, rng = clifford_scheme(alg, tries=60), random.Random(1)
    for _ in range(50):
        a = [rng.randrange(1 << 16) for _ in range(16)]
        b = [rng.randrange(1 << 16) for _ in range(16)]
        exact = textbook(alg.T).apply(a, b)
        assert scheme.apply(a, b, 16) == [x % (1 << 16) for x in exact]


def test_a_wrong_scheme_is_rejected():
    alg = CliffordProduct(0, 2)
    scheme = clifford_scheme(alg)
    scheme.W = scheme.W.copy()
    scheme.W[0, 0] += 1
    assert not scheme.proves(alg.T)


@pytest.mark.skipif(shutil.which("yosys") is None, reason="needs yosys")
def test_netlist_proof_of_generated_hardware(tmp_path):
    from chipalgebra.netlist import prove_product_datapath, read_netlist
    from chipalgebra.rtl_scheme import scheme_verilog

    alg = CliffordProduct(3, 0, 1, even=True)
    scheme = clifford_scheme(alg)
    good = tmp_path / "good.v"
    good.write_text(scheme_verilog(scheme, "good", 16))
    assert prove_product_datapath(read_netlist(good, "good", tmp_path), alg.T.tolist(), scheme.D, 16)[0]

    text = scheme_verilog(scheme, "bad", 16)
    cut = text.index(" m_5 = ")
    bad = tmp_path / "bad.v"
    bad.write_text(text[:cut] + text[cut:].replace(" * ", " * 18'd3 * ", 1))
    assert not prove_product_datapath(read_netlist(bad, "bad", tmp_path), alg.T.tolist(), scheme.D, 16)[0]


def classification_count(p, q):
    """Multiplications for Cl(p, q) from the classification by (p - q) mod 8."""
    n, k = p + q, (p - q) % 8
    if k in (0, 2):
        return 7 ** (n // 2)
    if k == 1:
        return 2 * 7 ** ((n - 1) // 2)
    if k in (3, 7):
        return 3 * 7 ** ((n - 1) // 2)
    if k in (4, 6):
        return 8 * 7 ** ((n - 2) // 2)
    return 16 * 7 ** ((n - 3) // 2)


@pytest.mark.parametrize("p, q", [(p, n - p) for n in range(1, 5) for p in range(n + 1)])
def test_counts_agree_with_the_classification(p, q):
    alg = CliffordProduct(p, q)
    scheme = clifford_scheme(alg, tries=200)
    assert scheme.proves(alg.T) and scheme.rank == classification_count(p, q)
