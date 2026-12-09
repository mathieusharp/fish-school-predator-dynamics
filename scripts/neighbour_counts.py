"""Number of prey within radius 1 and 3 of a prey, in 2D and 3D, in each phase (issues #10, #11).

Usage, from the repository root:
    python3 -m scripts.neighbour_counts [n_seeds]

Explains why the confused predator (confusion_range of Params) removes the advantage of the
transition at radius 1 in 3D but not in 2D. For each phase (2D: alignment 0.3, 0.9, 1.5; 3D:
0.5, 1.75, 3.5) and seeds 0 to n_seeds - 1 (default 3), the school is equilibrated as in
simulate() (same seed, same school as run i of the sweeps when it does not split), then the
mean number of prey within radius 1 and 3 of a prey of the largest cluster is counted, the
prey itself included. All prey are counted, not only those in front of a predator. Prints one
line per run and the means per phase. About 5 min per 3D run, spread over all cores.
"""

import sys
from multiprocessing import Pool

import numpy as np
from scipy.spatial import cKDTree

from predprey.params import Params
from predprey.simulation import (
    alignment_strengths,
    init_school,
    largest_cluster,
    nn_distance,
    prey_step,
)

PHASES = {2: (0.3, 0.9, 1.5), 3: (0.5, 1.75, 3.5)}  # disordered, transition, ordered
RADII = (1.0, 3.0)


def count(args):
    dim, alg_strength, seed = args
    p = Params(dim=dim, alg_strength=alg_strength)
    rng = np.random.default_rng(seed)  # same stream as simulate()
    alg = alignment_strengths(p, rng)
    pos, u = init_school(p, rng)
    for _ in range(round(p.pred_time / p.dt)):
        pos, u = prey_step(pos, u, alg, p, rng)
    school = pos[largest_cluster(pos, p.cludist)]
    tree = cKDTree(school)
    counts = [tree.query_ball_point(school, r, return_length=True).mean() for r in RADII]
    return dim, alg_strength, seed, len(school), nn_distance(school), *counts


if __name__ == "__main__":
    n_seeds = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    jobs = [(d, a, s) for d, algs in PHASES.items() for a in algs for s in range(n_seeds)]
    with Pool() as pool:
        rows = pool.map(count, jobs)
    print("dim alg seed cluster nnd n(r<1) n(r<3)")
    for r in rows:
        print(*r[:4], *(f"{v:.3f}" for v in r[4:]))
    print("\nmeans per phase")
    for d, algs in PHASES.items():
        for a in algs:
            sel = np.array([r[4:] for r in rows if r[0] == d and r[1] == a])
            print(d, a, *(f"{v:.2f}" for v in sel.mean(axis=0)))
