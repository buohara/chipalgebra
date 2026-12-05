"""The learning-cell experiment: the winder model and the whole-number cells."""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent / "experiments" / "learning_cell"))

import cells  # noqa: E402
import plant  # noqa: E402
import run  # noqa: E402


def test_ideal_brake_holds_tension_at_gentle_speed():
    p = plant.Winder(plant.WIRE_A)
    p.speed = 0.25
    p.set_wire(plant.WIRE_A)
    worst = 0.0
    while p.turns < 2:
        u = plant.ideal_brake(p.wire, p.theta, 0.0, 0.25) / plant.BRAKE_FULL_SCALE * plant.COUNTS
        p.step(round(u), 0.25)
        worst = max(worst, abs(p.tension - 5.0))
    assert worst < 0.25


def test_cell_learns_a_weighted_sum_and_saturates():
    rng = np.random.default_rng(0)
    cell = cells.Cell(pool=4, slots=4, shift=6, limit=2047)
    want = np.array([300, -200, 0, 100])
    for _ in range(4000):
        x = rng.integers(-127, 128, 4)
        cell.learn(int((want * x).sum() >> 7) - cell.out(x), x)
    assert np.abs((cell.weights >> 8) - want).max() <= 3
    for _ in range(100000 // 50):
        cell.learn(511 * 50, np.full(4, 127))
    assert cell.weights.max() == cells.WEIGHT_MAX
    assert cell.out(np.full(4, 127)) == 2047


def test_renewal_recycles_only_idle_slots():
    cell = cells.Cell(pool=10, slots=4, shift=6, limit=2047, rng=np.random.default_rng(0))
    cell.age[:] = 5
    cell.use[:] = [100, 100, 0, 100]
    kept = cell.inputs[[0, 1, 3]].copy()
    cell.weights[:] = 77
    assert cell.renew(count=4, min_age=1) == 1
    assert (cell.inputs[[0, 1, 3]] == kept).all()
    assert cell.weights[2] == 0 and cell.weights[0] == 77
    assert len(set(cell.inputs)) == 4


def test_large_cell_beats_its_reflex_within_three_coils():
    mean = lambda turns: sum(t["rms"] for t in turns[-20:]) / 20
    _, base = run.simulate(lambda u: cells.Learner(run.REFLEX, u), coils=3, switch_coil=99)
    _, learned = run.simulate(lambda u: cells.FlatCell(run.REFLEX, u), coils=3, switch_coil=99)
    assert mean(learned) < 0.25 * mean(base)


def test_tokens_fit_eight_bits():
    for a in (0, 1000, 4095):
        assert np.abs(cells.angle_tokens(a)).max() <= 127
    assert cells.context_tokens(1.0, 1.0).max() <= 127
    assert math.isclose(cells.context_tokens(0.5, 0.0)[2], 31, abs_tol=1)
