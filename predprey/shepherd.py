"""One shepherd that drives the school to a target, after Strombom et al. (2014).

The prey follow the same rules as with the predator: the Voronoi neighbors of the shepherd
flee from it, at any distance. The shepherd catches nothing. It only knows the prey it sees (its
Voronoi neighbors) and where to take them.

Only the "drive" rule of Strombom et al. is written here (no "collect" rule). In 2D the shepherd
goes back and forth behind the school; in 3D it turns around it.
"""

import numpy as np

from .geometry import (
    cluster_labels,
    norm,
    perpendicular,
    perpendicular_part,
    turn,
    turn_towards,
    unit,
    voronoi_neighbours,
)
from .params import Params
from .simulation import equilibrate, polarization, prey_step


def track_points(p):
    """Points of the track, one per unit length: (0, 0), straight along x, then turns left."""
    a, r = p.track_straight, p.track_radius
    half = a + np.pi * r
    s = np.arange(round(2 * half)) * 2 * half / round(2 * half)
    second = s >= half
    t = np.where(second, s - half, s)
    angle = np.maximum(t - a, 0) / r
    points = np.column_stack([np.minimum(t, a) + r * np.sin(angle), r - r * np.cos(angle)])
    points[second] = np.array([a, 2 * r]) - points[second]  # half a turn around the center
    return points


def guess_center(x, seen):
    """Center of the school guessed from the prey the shepherd sees, all on its own side.

    If the school is a disk of radius r, they are on the half circle that faces the shepherd,
    whose mean is 2 r / pi in front of the center. r is half the width it sees.
    In 3D, they are on a half sphere, whose mean is r / 2 in front of the center.
    """
    center = seen.mean(axis=0)
    ahead = unit(center - x)
    if len(x) == 3:
        return center + norm(perpendicular_part(seen - center, ahead)).max() / 2 * ahead
    width = np.ptp(seen @ perpendicular(ahead))
    return center + width / np.pi * ahead


def shepherd_step(x, seen, target, p, way=0, flank=1):
    """Moves the shepherd towards the point behind the prey it sees, as seen from the target.

    seen: positions of the prey it sees, its Voronoi neighbors (Strombom et al.: the dog knows the
    whole flock). It
    goes around the prey instead of crossing the school.

    way: 1 or -1 while it goes around the prey (left or right), 0 otherwise. Returned with the new
    position and given back at the next step, so that it does not hesitate between the two while it
    is on the wrong side of the school (between the school and the target).
    flank: 1 or -1, side of the school it goes to with p.shep_weave, returned in the same way.
    """
    center = seen.mean(axis=0)
    push = unit(target - (guess_center(x, seen) if p.track else center))
    if p.shep_weave > 0:
        # aims at one end of the school it sees, then at the other: it follows the ends when the
        # school gets wider, and pushes them back inwards (Cai et al. 2023: extreme sheep seen)
        end = seen[np.argmax(-flank * (seen @ perpendicular(push)))]
        drive_point = end - p.shep_distance * turn(push, flank * p.shep_weave)
        if norm(drive_point - x) < 5:  # there: now to the other end
            flank = -flank
    else:
        drive_point = center - p.shep_distance * push
    step = drive_point - x
    r = seen - x
    d = norm(r)
    k = np.argmin(d)
    if d[k] < p.shep_distance:  # too close: go around the nearest prey, and back off
        towards = r[k] / d[k]
        if step @ towards > 0:
            # same length, but sideways: on the wrong side of the school, the shepherd must go
            # around it fast, because it pushes it away from the target in the meantime
            side = perpendicular(towards)
            wrong_side = (center - x) @ (target - center) < 0
            if way == 0 or not wrong_side:
                way = 1 if step @ side >= 0 else -1
            step = norm(step) * way * side
        else:
            way = 0
        step = step - (p.shep_distance - d[k]) * towards
    length = norm(step)
    longest = p.shep_speed * p.dt
    if length > longest:
        step = step * longest / length
    return x + step, way, flank


def shepherd_step_3d(x, seen, target, p, way, side):
    """Same as shepherd_step in 3D, where the school has ends all around the push, not only two.

    side: unit vector perpendicular to the push, towards the end of the school it aims at. Once
    there, it turns by p.shep_turn around the push. Pushed on two opposite sides only, the school
    escapes in the direction that is never pushed.
    way: unit vector, direction in which it goes around the prey, None otherwise.
    Both are returned with the new position and given back at the next step.
    """
    center = seen.mean(axis=0)
    push = unit(target - guess_center(x, seen))
    side = unit(perpendicular_part(side, push))
    end = seen[np.argmax(seen @ side)]
    drive_point = end - p.shep_distance_3d * turn_towards(push, -p.shep_weave_3d * side)
    if norm(drive_point - x) < 5:  # there: now to the next end
        side = turn_towards(side, p.shep_turn * np.cross(push, side))
    step = drive_point - x
    r = seen - x
    d = norm(r)
    k = np.argmin(d)
    if d[k] < p.shep_distance_3d:  # too close: go around the nearest prey, and back off
        towards = r[k] / d[k]
        if step @ towards > 0:
            wrong_side = (center - x) @ (target - center) < 0
            if way is None or not wrong_side:
                way = step
            way = unit(perpendicular_part(way, towards))
            step = norm(step) * way
        else:
            way = None
        step = step - (p.shep_distance_3d - d[k]) * towards
    length = norm(step)
    longest = p.shep_speed * p.dt
    if length > longest:
        step = step * longest / length
    return x + step, way, side


def simulate_shepherd(p=None, seed=None):
    """Equilibration, then driving. Returns a dict of results.

    The shepherd appears behind the school (relative to its heading). The run stops when the
    center of the school is in the target region, or after p.shep_time.
    """
    p = p or Params()
    rng = np.random.default_rng(seed)
    pos, u, alg, cluster, heading = equilibrate(p, rng)
    pos, u, alg = pos[cluster], u[cluster], alg[cluster]  # as in attack(): largest cluster only

    h = unit(heading)
    start = pos.mean(axis=0)
    if p.dim == 2:
        left = perpendicular(h)
        to_target = turn(h, p.target_angle)
        step, way, flank, distance = shepherd_step, 0, 1, p.shep_distance
    else:  # the track is in a random plane that contains the heading of the school
        left = unit(perpendicular_part(rng.standard_normal(3), h))
        to_target = turn_towards(h, p.target_angle * left)
        step, way, flank, distance = shepherd_step_3d, None, left, p.shep_distance_3d
    target = start + p.target_distance * to_target
    if p.track:  # starts at the center of the school, along its heading
        points = track_points(p)
        path = start + points[:, :1] * h + points[:, 1:] * left
        s_path, ahead = 0, round(p.track_ahead)
    x = start - (((start - pos) @ h).max() + distance) * h

    every = round(p.output / p.dt)
    frames = {"t": [], "prey_pos": [], "prey_u": [], "shep_pos": []}
    reached = False
    for s in range(round(p.shep_time / p.dt)):
        if s % every == 0:
            frames["t"].append(s * p.dt)
            frames["prey_pos"].append(pos)
            frames["prey_u"].append(u)
            frames["shep_pos"].append(x)
            if p.track:
                in_one_group = np.bincount(
                    cluster_labels(pos, p.cludist)
                ).max() >= p.min_cluster * len(pos)
                reached = in_one_group and s_path >= p.track_laps * len(path)
            else:
                reached = norm(pos.mean(axis=0) - target) < p.target_radius
            if reached:
                break
        pos, u = prey_step(pos, u, alg, p, rng, x if p.shepherd else None)
        seen = pos[voronoi_neighbours(pos, x)]
        if p.track:  # progress of the prey it sees along the track: closest point just ahead
            center = guess_center(x, seen)
            near = np.arange(s_path, s_path + ahead) % len(path)
            gap = norm(path[near] - center)
            if gap.min() < 2 * p.track_width:  # no progress while the school is off the track
                s_path += gap.argmin()
            target = path[(s_path + ahead) % len(path)]
        x, way, flank = step(x, seen, target, p, way, flank)

    result = {key: np.array(val) for key, val in frames.items()}
    result.update(
        target=target,
        path=path if p.track else None,
        laps=s_path / len(path) if p.track else None,  # progress along the track
        reached=reached,
        # fraction of the school in its largest group at the end
        cohesion=np.bincount(cluster_labels(pos, p.cludist)).max() / len(pos),
        polarization_end=polarization(u),
        seed=seed,
    )
    return result
