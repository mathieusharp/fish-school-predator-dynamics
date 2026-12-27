"""How well one shepherd guides the school along the track, against alignment strength.

Usage, from the repository root:
    python3 -m scripts.sweep_shepherd OUT.jsonl ALG_STRENGTHS [n_runs [NAME=VALUE ...]]

ALG_STRENGTHS, NAME=VALUE and restarting an interrupted sweep: as in scripts/sweep_alignment.py.
Run i of every alignment strength uses seed i. Use one OUT.jsonl per setting, for example
one per school size (N=100, N=200) or for 3D (dim=3).

All runs last p.shep_time after the shepherd appears, even if the school goes around the track
more than once, so that they can be compared. Each line has, over the run:
    in_lane     mean fraction of the prey less than p.track_width from the track
    group       mean fraction of the prey in the largest group
    group_end   same, at the end
    length      mean length of the school (4 standard deviations along its longest axis)
    length_end  same, at the end: a school that stretches is about to split
    laps        progress along the track, in laps
    speed       mean speed of the center of the school (length of its path / time)
    polarization_start, polarization_end
"""

import json
import os
import sys
from multiprocessing import Pool

import numpy as np
from scipy.spatial import cKDTree

from predprey.geometry import cluster_labels
from predprey.params import Params
from predprey.shepherd import simulate_shepherd
from predprey.simulation import polarization
from scripts.sweep_alignment import code_version, parse_algs

SETTING = {"N": 100, "track": True, "track_laps": float("inf"), "shep_time": 600.0}


def run(args):
    alg, seed, extra = args
    p = Params(alg_strength=alg, **{**SETTING, **extra})
    r = simulate_shepherd(p, seed=seed)
    track = cKDTree(r["path"])
    in_lane, group, length = [], [], []
    for pos in r["prey_pos"][::5]:  # one frame per time unit
        in_lane.append((track.query(pos)[0] < p.track_width).mean())
        group.append(np.bincount(cluster_labels(pos, p.cludist)).max() / len(pos))
        length.append(4 * np.sqrt(np.linalg.eigvalsh(np.cov(pos.T))[-1]))
    centers = r["prey_pos"][::5].mean(axis=1)
    speed = np.linalg.norm(np.diff(centers, axis=0), axis=1).mean()
    return {
        **extra,
        "alg_strength": alg,
        "seed": seed,
        "in_lane": float(np.mean(in_lane)),
        "group": float(np.mean(group)),
        "group_end": float(r["cohesion"]),
        "length": float(np.mean(length)),
        "length_end": float(length[-1]),
        "laps": float(r["laps"]),
        "speed": float(speed),
        "polarization_start": float(polarization(r["prey_u"][0])),
        "polarization_end": float(r["polarization_end"]),
    }


if __name__ == "__main__":
    out_file, algs = sys.argv[1], parse_algs(sys.argv[2])
    n_runs = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    extra = {}
    for arg in sys.argv[4:]:
        name, value = arg.split("=", 1)
        if name not in Params.__dataclass_fields__:
            sys.exit(f"unknown parameter {name}")
        extra[name] = json.loads(value)
    done = set()
    if os.path.exists(out_file):
        for line in open(out_file):
            r = json.loads(line)
            if {
                k: r[k] for k in r if k in Params.__dataclass_fields__ and k != "alg_strength"
            } != extra:
                sys.exit(f"{out_file} was written with other parameters: use a new file")
            done.add((r["alg_strength"], r["seed"]))
    todo = [(a, s, extra) for s in range(n_runs) for a in algs if (a, s) not in done]
    version = code_version()
    print(f"{len(todo)} runs to do, {len(done)} already in {out_file}, code {version}")
    if version.endswith("-dirty"):
        print("warning: uncommitted changes, results may not be reproducible from a commit")

    os.makedirs(os.path.dirname(out_file) or ".", exist_ok=True)
    with Pool() as pool, open(out_file, "a") as f:
        for k, r in enumerate(pool.imap_unordered(run, todo), 1):
            f.write(json.dumps({**r, "commit": version}) + "\n")
            f.flush()
            print(
                f"{k}/{len(todo)}  alg {r['alg_strength']:<5} in lane {r['in_lane']:.2f}"
                f"  group {r['group']:.2f}  laps {r['laps']:.2f}",
                flush=True,
            )
