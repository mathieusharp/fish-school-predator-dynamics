"""One shepherd that drives the school to a target, after Strombom et al. (2014).

The prey follow the same rules as with the predator: the Voronoi neighbors of the shepherd
flee from it, at any distance. The shepherd catches nothing. 2D only for now.

Only the "drive" rule of Strombom et al. is written here (no "collect" rule yet).
"""

import numpy as np

from .geometry import cluster_labels, norm, perpendicular, turn, unit, voronoi_neighbours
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
    """
    center = seen.mean(axis=0)
    ahead = unit(center - x)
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


def simulate_shepherd(p=None, seed=None):
    """Equilibration, then driving. Returns a dict of results.

    The shepherd appears behind the school (relative to its heading). The run stops when the
    center of the school is in the target region, or after p.shep_time.
    """
    p = p or Params()
    if p.dim != 2:
        raise ValueError("the shepherd is 2D only for now")
    rng = np.random.default_rng(seed)
    pos, u, alg, cluster, heading = equilibrate(p, rng)
    pos, u, alg = pos[cluster], u[cluster], alg[cluster]  # as in attack(): largest cluster only

    h = unit(heading)
    start = pos.mean(axis=0)
    target = start + p.target_distance * turn(h, p.target_angle)
    if p.track:  # starts at the center of the school, along its heading
        points = track_points(p)
        path = start + points[:, :1] * h + points[:, 1:] * perpendicular(h)
        s_path, ahead = 0, round(p.track_ahead)
    x = start - (((start - pos) @ h).max() + p.shep_distance) * h

    every = round(p.output / p.dt)
    frames = {"t": [], "prey_pos": [], "prey_u": [], "shep_pos": []}
    reached = False
    way, flank = 0, 1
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
        pos, u = prey_step(pos, u, alg, p, rng, x)
        seen = pos[voronoi_neighbours(pos, x)]
        if p.track:  # progress of the prey it sees along the track: closest point just ahead
            center = guess_center(x, seen)
            near = np.arange(s_path, s_path + ahead) % len(path)
            gap = norm(path[near] - center)
            if gap.min() < 2 * p.track_width:  # no progress while the school is off the track
                s_path += gap.argmin()
            target = path[(s_path + ahead) % len(path)]
        x, way, flank = shepherd_step(x, seen, target, p, way, flank)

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
