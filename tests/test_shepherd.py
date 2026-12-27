"""Tests of the shepherd. Run from the repository root: python3 -m pytest"""

from dataclasses import replace

import numpy as np

from predprey.geometry import norm, unit, voronoi_neighbours
from predprey.params import Params
from predprey.shepherd import (
    guess_center,
    shepherd_step,
    shepherd_step_3d,
    simulate_shepherd,
    track_points,
)


def test_shepherd_goes_behind_the_school_without_crossing_it():
    rng = np.random.default_rng(0)
    prey = 5 * rng.random((50, 2))  # school that does not move
    target = np.array([100.0, 2.5])
    p = Params(shep_weave=0)
    x = np.array([45.0, 3.0])  # wrong side: between the school and the target
    closest, way = np.inf, 0
    for _ in range(3000):
        new, way, _ = shepherd_step(x, prey[voronoi_neighbours(prey, x)], target, p, way)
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


def test_control_school_does_not_see_the_shepherd():
    p = Params(N=60, pred_time=5, shep_time=5)
    control = replace(p, shepherd=False)
    a, b = simulate_shepherd(p, seed=1), simulate_shepherd(control, seed=1)
    assert np.array_equal(a["prey_pos"][0], b["prey_pos"][0])
    assert not np.array_equal(a["prey_pos"][-1], b["prey_pos"][-1])
    # a shepherd that comes closer changes nothing for the control school
    c = simulate_shepherd(replace(control, shep_distance=10.0), seed=1)
    assert not np.array_equal(b["shep_pos"], c["shep_pos"])
    assert np.array_equal(b["prey_pos"], c["prey_pos"])


def test_track_is_closed_and_regular():
    p = Params()
    path = track_points(p)
    steps = norm(np.roll(path, -1, axis=0) - path)
    assert np.allclose(steps, 1, atol=0.01)
    assert np.allclose(path.max(axis=0) - path.min(axis=0), [160, 80], atol=0.1)


def test_shepherd_goes_to_both_ends_of_a_wide_school():
    prey = np.column_stack([np.zeros(61), np.arange(-30, 31.0)])  # line across the push
    p = Params(track=True)
    target = np.array([200.0, 0.0])
    x, way, flank = np.array([-p.shep_distance, 0.0]), 0, 1
    y = []
    for _ in range(8000):
        x, way, flank = shepherd_step(x, prey[voronoi_neighbours(prey, x)], target, p, way, flank)
        y.append(x[1])
    assert max(y) > 30 and min(y) < -30  # beyond the two ends, even if the school is wide
    assert x[0] < 0  # still behind the school


def test_guess_center_of_a_ball_seen_from_one_side():
    rng = np.random.default_rng(0)
    points = 10 * unit(rng.standard_normal((20000, 3)))
    x = np.array([-1000.0, 0.0, 0.0])
    half = points[points[:, 0] < 0]  # the half sphere that faces the shepherd
    assert norm(guess_center(x, half)) < 0.2


def test_shepherd_3d_turns_around_the_push():
    rng = np.random.default_rng(0)
    prey = 5 * unit(rng.standard_normal((200, 3)))  # ball that does not move
    p = Params(dim=3)
    target = np.array([200.0, 0.0, 0.0])
    x, way, side = np.array([60.0, 1.0, 0.0]), None, np.array([0.0, 1.0, 0.0])  # wrong side
    closest, sides = np.inf, []
    for k in range(12000):
        new, way, side = shepherd_step_3d(
            x, prey[voronoi_neighbours(prey, x)], target, p, way, side
        )
        assert norm(new - x) <= p.shep_speed * p.dt + 1e-9
        x = new
        closest = min(closest, norm(prey - x).min())
        if k > 4000:
            assert x[0] < 0  # behind the school, away from the target
            sides.append(unit(x[1:]))
    assert closest > 0.8 * p.shep_distance_3d
    sides = np.array(sides)
    for angle in np.linspace(0, 2 * np.pi, 8, endpoint=False):  # it has been all around
        assert (sides @ [np.cos(angle), np.sin(angle)]).max() > np.cos(np.deg2rad(25))


def test_simulate_shepherd_3d():
    p = Params(dim=3, N=60, pred_time=5, shep_time=5, track=True)
    a, b = simulate_shepherd(p, seed=1), simulate_shepherd(p, seed=1)
    assert np.array_equal(a["prey_pos"], b["prey_pos"])
    assert a["prey_pos"].shape[1:] == (60, 3)
    path = a["path"] - a["path"].mean(axis=0)
    assert np.linalg.matrix_rank(path, tol=1e-6) == 2  # the track is in a plane
