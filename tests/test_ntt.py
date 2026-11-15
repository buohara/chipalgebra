import random

import pytest

from chipalgebra.families.ntt import BarrettEncoding, NttCoreModel, NttAlgebra, find_root


@pytest.mark.parametrize("q", [5, 17, 97, 257, 769])
def test_barrett_exhaustive(q):
    assert BarrettEncoding(q).self_check(random.Random(0)) == {
        "check": "barrett multiply == a*b mod q", "mode": "exhaustive", "cases": q * q, "ok": True}


@pytest.mark.parametrize("q", [3329, 12289, 8380417, 2**31 - 1])
def test_barrett_random(q):
    assert BarrettEncoding(q).self_check(random.Random(1))["ok"]


@pytest.mark.parametrize("q, n", [(17, 4), (17, 16), (257, 64), (12289, 256)])
def test_core_model_matches_definition(q, n):
    """Every transform direction/ordering of the hardware algorithm equals the O(n^2) DFT."""
    rng = random.Random(q * n)
    omega = find_root(q, n)
    alg, core = NttAlgebra(q, n, omega), NttCoreModel(BarrettEncoding(q), n, omega)
    expect = alg.sample("Vec", rng)
    core.load(expect)
    for inv in (False, False, True, False, True, True):   # mixes DIF/DIT with forward/inverse
        core.transform(inv)
        expect = alg.apply("intt" if inv else "ntt", [expect])
        assert core.dump() == expect
