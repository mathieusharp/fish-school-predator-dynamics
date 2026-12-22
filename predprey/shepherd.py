"""One shepherd that drives the school to a target, after Strombom et al. (2014).

The prey follow the same rules as with the predator: the Voronoi neighbors of the shepherd
flee from it, at any distance. The shepherd catches nothing. 2D only for now.

Only the "drive" rule of Strombom et al. is written here (no "collect" rule yet).
"""

import numpy as np

from .geometry import cluster_labels, norm, turn, unit, voronoi_neighbours
from .params import Params
from .simulation import equilibrate, polarization, prey_step


def shepherd_step(x, prey, target, p):
    """Moves the shepherd towards the point behind the prey it sees, as seen from the target.

    It only sees its Voronoi neighbors (Strombom et al.: the dog knows the whole flock). It
    slides around the prey instead of crossing the school.
    """
    seen = prey[voronoi_neighbours(prey, x)]
    center = seen.mean(axis=0)
    drive_point = center - p.shep_distance * unit(target - center)
    step = drive_point - x
    r = seen - x
    d = norm(r)
    k = np.argmin(d)
    if d[k] < p.shep_distance:  # too close: no move towards the nearest prey, and back off
        towards = r[k] / d[k]
        step = step - max(step @ towards, 0) * towards - (p.shep_distance - d[k]) * towards
    length = norm(step)
    longest = p.shep_speed * p.dt
    if length > longest:
        step = step * longest / length
    return x + step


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
    x = start - (((start - pos) @ h).max() + p.shep_distance) * h

    every = round(p.output / p.dt)
    frames = {"t": [], "prey_pos": [], "prey_u": [], "shep_pos": []}
    reached = False
    for s in range(round(p.shep_time / p.dt)):
        if s % every == 0:
            frames["t"].append(s * p.dt)
            frames["prey_pos"].append(pos)
            frames["prey_u"].append(u)
            frames["shep_pos"].append(x)
            reached = norm(pos.mean(axis=0) - target) < p.target_radius
            if reached:
                break
        pos, u = prey_step(pos, u, alg, p, rng, x)
        x = shepherd_step(x, pos, target, p)

    result = {key: np.array(val) for key, val in frames.items()}
    result.update(
        target=target,
        reached=reached,
        # fraction of the school in its largest group at the end
        cohesion=np.bincount(cluster_labels(pos, p.cludist)).max() / len(pos),
        polarization_end=polarization(u),
        seed=seed,
    )
    return result
