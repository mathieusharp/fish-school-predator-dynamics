"""Tests of the shepherd. Run from the repository root: python3 -m pytest"""

import numpy as np

from predprey.geometry import norm
from predprey.params import Params
from predprey.shepherd import shepherd_step, simulate_shepherd


def test_shepherd_goes_behind_the_school_without_crossing_it():
    rng = np.random.default_rng(0)
    prey = 5 * rng.random((50, 2))  # school that does not move
    target = np.array([100.0, 2.5])
    p = Params()
    x = np.array([30.0, 3.0])  # wrong side: between the school and the target
    closest = np.inf
    for _ in range(3000):
        new = shepherd_step(x, prey, target, p)
        assert norm(new - x) <= p.shep_speed * p.dt + 1e-9
        x = new
        closest = min(closest, norm(prey - x).min())
    assert closest > 0.8 * p.shep_distance
    assert x[0] < prey[:, 0].min()  # the school is now between the shepherd and the target


def test_simulate_shepherd_is_reproducible():
    p = Params(N=60, pred_time=5, shep_time=5)
    a, b = simulate_shepherd(p, seed=1), simulate_shepherd(p, seed=1)
    assert np.array_equal(a["prey_pos"], b["prey_pos"])
    assert np.array_equal(a["shep_pos"], b["shep_pos"])
    assert 0 < a["cohesion"] <= 1
