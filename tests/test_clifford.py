import random

from chipalgebra.families.clifford import CliffordModel

CGA = CliffordModel(4, 1, 0)


def vec(*coeffs):
    """Vector with the given coefficients on e1, e2, e3, ep, em."""
    v = [0] * 32
    for i, c in enumerate(coeffs):
        v[1 << i] = c
    return tuple(v)


def test_conformal_points_are_null():
    """2P = 2x + x^2 ni + 2no is null, and P.Q = -|x-y|^2 / 2 (here scaled by 4)."""
    rng = random.Random(0)

    def point(x):
        sq = sum(c * c for c in x)   # 2P = 2x + sq*(em+ep) + (em-ep)
        return vec(2 * x[0], 2 * x[1], 2 * x[2], sq - 1, sq + 1)

    for _ in range(20):
        x = [rng.randrange(-50, 50) for _ in range(3)]
        y = [rng.randrange(-50, 50) for _ in range(3)]
        assert CGA.apply("gp", [point(x), point(x)]) == CGA.const("zero")
        dist2 = sum((a - b) ** 2 for a, b in zip(x, y))
        assert CGA.apply("lcont", [point(x), point(y)]) == CGA.blade(0, -2 * dist2)


def test_pseudoscalar_squares_to_minus_one():
    i5 = CGA.blade(31)
    assert CGA.apply("gp", [i5, i5]) == CGA.blade(0, -1)


def test_degenerate_metric():
    pga = CliffordModel(3, 0, 1)   # e4 squares to zero
    e4 = pga.const("e4")
    assert pga.apply("gp", [e4, e4]) == pga.const("zero")
    assert pga.apply("gp", [pga.const("e1"), e4]) == pga.blade(0b1001)
