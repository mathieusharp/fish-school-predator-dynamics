"""Prey school attacked by one predator, after Klamser & Romanczuk (2021).

Python reimplementation of the 2D model of https://github.com/PaPeK/PredatorPrey
(src/agents_dynamics.cpp, src/agents_interact.cpp, src/swarmdyn.cpp), with the
default options of that code: open space, Voronoi interactions, initial school
ordered on concentric circles, predator following the prey it can catch.

Each agent is a position and a unit heading vector; speeds are constant.
"""

from dataclasses import replace

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist

from .geometry import (
    cluster_labels,
    delaunay_edges,
    delaunay_edges_counted,
    largest_cluster,
    norm,
    perpendicular,
    perpendicular_part,
    ray_to_alpha_shape,
    turn,
    turn_towards,
    unit,
    voronoi_neighbours,
)
from .params import Params


def init_school(p, rng):
    """Prey on concentric circles with a small random shift, all heading the same way (C++: IC=3).

    In 3D, concentric spheres with about one prey per unit area, in a random direction.
    """
    if p.dim == 3:
        pos, radius, n_done = [], 1, 0
        while n_done < p.N:
            m = min(max(4, round(4 * np.pi * radius**2)), p.N - n_done)
            # points spread evenly on the sphere (Fibonacci lattice)
            k = np.arange(m) + 0.5
            z = 1 - 2 * k / m
            phi = np.pi * (1 + 5**0.5) * k
            r_xy = np.sqrt(1 - z**2)
            shell = np.column_stack([r_xy * np.cos(phi), r_xy * np.sin(phi), z])
            pos.append(p.rep_range * radius * shell)
            n_done += m
            radius += 1
        pos = np.concatenate(pos)[rng.permutation(p.N)] + 0.8 * p.rep_range * rng.random((p.N, 3))
        u = np.tile(unit(rng.standard_normal(3)), (p.N, 1))
        return pos, u
    theta = 2 * np.pi * rng.random()
    order = rng.permutation(p.N)
    pos = np.zeros((p.N, 2))
    circle, n_circle, n_cap, k = 1, 3, 3, 0
    for i in range(p.N):
        if i == n_cap:
            circle += 1
            n_circle = int(2 * np.pi * circle)
            n_cap += n_circle
            k = 0
        angle = 2 * np.pi * k / n_circle
        pos[order[i]] = p.rep_range * circle * np.array(
            [np.cos(angle), np.sin(angle)]
        ) + 0.8 * p.rep_range * rng.random(2)
        k += 1
    u = np.tile([np.cos(theta), np.sin(theta)], (p.N, 1))
    return pos, u


def alignment_strengths(p, rng):
    """Alignment strength of each prey, around p.alg_strength (C++: heteroPopulation)."""
    mean, sig = p.alg_strength, p.alg_sigma
    if sig == 0:
        return np.full(p.N, mean)
    if mean == 0:
        mean = 0.05 * sig
    alg = rng.normal(mean, sig, p.N)
    if (alg < 0).any():
        alg[alg < 0] = 0
        if (alg.mean() - mean) / sig > 0.1:  # truncation shifted the mean too much
            alg = rng.wald(mean, mean**3 / sig**2, p.N)
    rounded, factor = np.round(alg, 1), 2
    while rounded.sum() == 0:  # keep the population heterogeneous
        rounded = np.round(alg * factor, 1)
        factor += 1
    return rounded


def move(pos, u, force, speed, dt, noise=0.0):
    """Turns the heading towards the force (only its perpendicular part counts), then moves.

    noise: random turn, one angle per agent in 2D, one vector perpendicular to u in 3D.
    """
    if u.shape[-1] == 2:
        angle = (np.sum(force * perpendicular(u), axis=-1) * dt + noise) / speed
        u = turn(u, angle)
    else:  # same rule: the turn is a vector perpendicular to u instead of a signed angle
        u = turn_towards(u, (perpendicular_part(force, u) * dt + noise) / speed)
    return pos + speed * u * dt, u


def sum_by(index, values, n):
    """Sum of the vectors values[k] for each index[k] in range(n) (faster than np.add.at)."""
    return np.column_stack([np.bincount(index, values[:, d], n) for d in range(values.shape[1])])


def surface_force(pos, surface, p):
    """Push away from the surface, as strong as the repulsion between two prey (issue #14).

    surface = (up, level): unit vertical vector and height of the surface along it.
    """
    up, level = surface
    depth = level - pos @ up
    push = np.where(depth < p.rep_range, np.tanh(-p.rep_steepness * (p.rep_range - depth)), 0.0)
    return -p.rep_strength * push[..., None] * up


def reflect(pos, u, surface):
    """Agents that crossed the surface are mirrored below it, heading included (hard wall)."""
    up, level = surface
    depth = level - pos @ up
    pos = pos + 2 * np.minimum(depth, 0)[..., None] * up
    u = np.where((depth < 0)[..., None], u - 2 * (u @ up)[..., None] * up, u)
    return pos, u


def prey_step(pos, u, alg, p, rng, pred_pos=None, surface=None):
    """One Euler step for all prey. With a predator, its Voronoi neighbours flee.

    With a surface (see surface_force), prey are pushed away from it and cannot cross it.
    """
    n, dim = pos.shape
    vel = p.speed0 * u
    points = pos if pred_pos is None else np.vstack([pos, pred_pos])
    cpp_count = p.cpp_neighbour_count and dim == 2  # no C++ code to follow in 3D
    if cpp_count:
        edges, counted = delaunay_edges_counted(points, rng)
    else:
        edges = delaunay_edges(points)
    prey_prey = edges[:, 1] < n
    i, j = edges[prey_prey].T

    r = pos[j] - pos[i]
    d = norm(r)
    # distance regulation: repulsion below rep_range, attraction above (C++: SFM_DRA)
    f_dist = -np.tanh(p.rep_steepness * (d - p.rep_range))[:, None] * r / d[:, None]
    f_alg = vel[j] - vel[i]
    both = np.concatenate([i, j])  # each edge acts on its two ends, with opposite signs
    sum_dist = sum_by(both, np.concatenate([f_dist, -f_dist]), n)
    sum_alg = sum_by(both, np.concatenate([f_alg, -f_alg]), n)

    if cpp_count:
        # C++: forces are divided by a neighbour counter increased for only one end
        # of each Voronoi edge (see delaunay_edges_counted), not by the number of neighbours
        owner = counted[prey_prey]
    else:
        owner = both  # each prey counts all its neighbours
    count = np.bincount(owner, minlength=n)[:, None]
    force = np.where(
        count > 0, (p.rep_strength * sum_dist + alg[:, None] * sum_alg) / np.maximum(count, 1), 0.0
    )

    if pred_pos is not None:
        fleeing = edges[edges[:, 1] == n, 0]
        force[fleeing] += p.flee_strength * unit(pos[fleeing] - pred_pos)
    if surface is not None:
        force += surface_force(pos, surface, p)

    if dim == 2:
        noise = np.sqrt(2 * p.Dphi * p.dt) * rng.standard_normal(n)
    else:  # each of the two directions perpendicular to the heading gets the 2D noise
        noise = perpendicular_part(np.sqrt(2 * p.Dphi * p.dt) * rng.standard_normal((n, 3)), u)
    pos, u = move(pos, u, force, p.speed0, p.dt, noise)
    if surface is not None:
        pos, u = reflect(pos, u, surface)
    return pos, u


def create_predator(pos, cluster, heading, p, rng, up=None):
    """Places the predator pred_radius away from the school, at a random angle (C++: CreatePredator).

    In 3D, the angle to the school heading is drawn as in 2D, on a random side around it.
    With a surface (up = vertical), the side is horizontal, or the predator starts straight
    below the school if p.pred_below.
    """
    if len(heading) == 2:
        direction = np.arctan2(heading[1], heading[0])
        side = 1 if rng.uniform(-p.pred_angle_noise, p.pred_angle_noise) >= 0 else -1
        angle = direction + side * (
            p.pred_angle + rng.uniform(-p.pred_angle_noise, p.pred_angle_noise)
        )
        u = -np.array([np.cos(angle), np.sin(angle)])  # pointing towards the school
    elif up is not None and p.pred_below:
        u = up.copy()  # pointing up, towards the school
    else:
        h = unit(heading)
        if up is None:
            side = unit(perpendicular_part(rng.standard_normal(3), h))
        else:  # horizontal, on a random side
            side = unit(np.cross(h, up)) * (1 if rng.random() < 0.5 else -1)
        angle = p.pred_angle + rng.uniform(-p.pred_angle_noise, p.pred_angle_noise)
        u = -turn_towards(h, angle * side)
    school = pos[cluster]
    com = school.mean(axis=0)
    x = com - u * (np.abs((school - com) @ u).max() + 1)  # surely behind the school
    dist = ray_to_alpha_shape(school, x, u, p.cludist / 2 + 0.001)
    if np.isfinite(dist):
        x = x + (dist - p.pred_radius) * u
    return x, u


def confusion_count(prey, pred_x, pred_u, targets, radius):
    """Number of prey in front of the predator within radius of each target, the target included.

    A_NV of Eq 3 of Olson et al. (2013): the predator sees all the prey in front of it, not only
    its Voronoi neighbours (no occlusion). The targets must be in front of the predator.
    """
    visible = prey[(prey - pred_x) @ pred_u > 0]
    return cKDTree(visible).query_ball_point(targets, radius, return_length=True)


def polarization(u):
    """Norm of the mean heading: 1 for a fully aligned school, about 0 for a disordered one."""
    return norm(u.mean(axis=0))


def nn_distance(pos):
    """Mean distance from each prey to its nearest neighbour: local spacing of the school."""
    d, _ = cKDTree(pos).query(pos, k=2)  # k=1 is the prey itself
    return d[:, 1].mean()


def iid(pos):
    """Inter-individual distance of the paper (inset of Fig 2C): mean distance over all pairs."""
    return pdist(pos).mean()


def equilibrate(p, rng):
    """School left alone for p.pred_time, restarted if it has split (C++: MinCluster).

    Returns pos, u, alg, the indices of the largest cluster and its heading (not normalized),
    summed over the last p.pred_memory time units.
    """
    n_memory = round((p.pred_time - p.pred_memory) / p.dt)
    n_pred = round(p.pred_time / p.dt)

    alg = alignment_strengths(p, rng)
    best = None
    for _ in range(p.max_restarts):
        pos, u = init_school(p, rng)
        heading = np.zeros(p.dim)
        for s in range(n_pred):
            if s == n_memory:
                cluster = largest_cluster(pos, p.cludist)
            if s >= n_memory:  # the predator observes the school heading before attacking
                heading += u[cluster].mean(axis=0)
            pos, u = prey_step(pos, u, alg, p, rng)
        if best is None or len(cluster) > len(best[2]):
            best = (pos, u, cluster, heading)
        if len(cluster) >= p.min_cluster * p.N:
            break
    pos, u, cluster, heading = best
    return pos, u, alg, cluster, heading


def simulate(p=None, seed=None):
    """Runs one simulation: equilibration, then attack. Returns a dict of results.

    With p.control, the same school is also attacked without fleeing (control school of
    the paper, issue #4); its kills are in result["kills_nf"].
    """
    p = p or Params()
    seq = np.random.SeedSequence(seed)
    rng = np.random.default_rng(seq)  # same stream as default_rng(seed)
    pos, u, alg, cluster, heading = equilibrate(p, rng)
    polarization_start = polarization(u[cluster])
    nn_distance_start = nn_distance(pos[cluster])
    iid_start = iid(pos[cluster])

    surface = None
    if p.surface:
        if p.dim != 3:
            raise ValueError("the surface needs dim = 3")
        # the vertical is drawn perpendicular to the school heading, so that the school swims
        # horizontally below the surface (free space has no vertical before the attack)
        up = unit(perpendicular_part(rng.standard_normal(3), unit(heading)))
        surface = (up, (pos[cluster] @ up).max() + p.surface_depth)
    pred_x, pred_u = create_predator(
        pos, cluster, heading, p, rng, None if surface is None else surface[0]
    )
    if p.control:
        twin = pos.copy(), u.copy()  # attack() moves the prey in place
    kills, frames = attack(pos, u, alg, cluster, pred_x, pred_u, p, rng, surface=surface)

    result = {key: np.array(val) for key, val in frames.items()}
    result.update(
        kills=kills,
        alg=alg,
        cluster_size=len(cluster),
        polarization_start=polarization_start,
        nn_distance_start=nn_distance_start,
        iid_start=iid_start,
        seed=seed,
        surface=surface,
    )
    if p.control:
        # C++: dummy. Same prey and predator when the predator appears, but the prey do not
        # flee (they still see the predator as a Voronoi neighbour). Its own random stream
        # leaves the attacked school unchanged, which the C++ code does not.
        twin_rng = np.random.default_rng(seq.spawn(1)[0])
        twin_p = replace(p, flee_strength=0.0)
        result["kills_nf"], _ = attack(
            *twin, alg, cluster, pred_x, pred_u, twin_p, twin_rng, record=False, surface=surface
        )
    return result


def attack(pos, u, alg, cluster, pred_x, pred_u, p, rng, record=True, surface=None):
    """Attack on the largest cluster only; the other prey are left out (C++: split_notInCluster).

    pos and u are changed in place. Returns the kills, one (time, prey index) row per
    capture, and the frames (empty lists if not record).
    """
    n_attack = round(p.attack_time / p.dt)
    every = round(p.output / p.dt)
    active = np.zeros(len(pos), dtype=bool)
    active[cluster] = True
    hunting = False
    pred_cluster = cluster
    kills = []
    frames = {"t": [], "prey_pos": [], "prey_u": [], "pred_pos": [], "pred_u": []}

    for s in range(n_attack):
        idx = np.flatnonzero(active)
        if record and s % every == 0:
            frames["t"].append(s * p.dt)
            frames["prey_pos"].append(np.where(active[:, None], pos, np.nan))
            frames["prey_u"].append(np.where(active[:, None], u, np.nan))
            frames["pred_pos"].append(pred_x)
            frames["pred_u"].append(pred_u)

        P, U = prey_step(pos[idx], u[idx], alg[idx], p, rng, pred_x, surface)
        pos[idx], u[idx] = P, U

        # the predator only sees its Voronoi neighbours in front of it
        nn = voronoi_neighbours(P, pred_x)
        nn = nn[(P[nn] - pred_x) @ pred_u > 0]
        d = norm(P[nn] - pred_x)

        # catch probability (C++: Fitness)
        in_reach = d < p.kill_range
        p_catch = (
            np.where(in_reach, (p.kill_range - d) / p.kill_range, 0.0)
            / max(in_reach.sum(), 1)
            * p.kill_rate
            * p.dt
        )
        p_success = p_catch
        if p.confusion_range > 0 and in_reach.any():
            # confusion (issue #11): many prey around the target lower the chance of a catch.
            # It changes the catch only; the predator still heads for the prey of p_catch
            p_success = p_catch.copy()
            p_success[in_reach] /= confusion_count(
                P, pred_x, pred_u, P[nn[in_reach]], p.confusion_range
            )
        caught = rng.random(len(nn)) < p_success

        # predator: approach a cluster, then hunt the prey it can catch (C++: MovePredator)
        close = d <= p.pred_circle_radius
        if not hunting and close.any():
            hunting = True
            labels = cluster_labels(P, p.cludist)
            nearest = nn[close][np.argmin(d[close])]
            pred_cluster = idx[labels == labels[nearest]]
        elif hunting and not close.any():
            hunting = False
            pred_cluster = idx[largest_cluster(P, p.cludist)]
        if hunting:
            weights = p_catch[close]
            if weights.sum() == 0:
                weights = 1 / d[close]
            target = weights @ P[nn[close]] / weights.sum()
        else:
            members = pred_cluster[active[pred_cluster]]
            target = pos[members if len(members) else idx].mean(axis=0)
        force = p.pred_strength * unit(target - pred_x)
        pred_x, pred_u = move(pred_x, pred_u, force, p.pred_speed, p.dt)
        if surface is not None:
            pred_x, pred_u = reflect(pred_x, pred_u, surface)

        for k in idx[nn[caught]]:
            kills.append((s * p.dt, k))
            active[k] = False

    return np.array(kills).reshape(-1, 2), frames
