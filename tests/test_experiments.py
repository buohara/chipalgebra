"""The multiplication-count experiment: each scheme must be proven and have the stated cost."""
import importlib.util
from pathlib import Path

from chipalgebra.symbolic import Poly

PATH = Path(__file__).parent.parent / "experiments" / "cl41_product_schemes.py"
spec = importlib.util.spec_from_file_location("cl41_product_schemes", PATH)
exp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(exp)

A = [Poly.symbol(i) for i in range(32)]
B = [Poly.symbol(32 + i) for i in range(32)]
WANT = [4 * c for c in exp.ALG.product(tuple(A), tuple(B), "gp")]


def test_schemes_are_proven_with_expected_cost():
    costs = []
    for _, scheme in exp.SCHEMES:
        exp.MULS = 0
        assert scheme(A, B) == WANT
        costs.append(exp.MULS)
    assert costs == [1024, 256, 192, 196, 147]


def test_a_wrong_scheme_is_rejected():
    def wrong(a, b):   # operands swapped: the product is not commutative
        return exp.SCHEMES[4][1](b, a)
    assert wrong(A, B) != WANT
