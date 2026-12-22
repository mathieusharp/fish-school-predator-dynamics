"""Animation of the shepherd that drives the school along the track (mp4, 1280x720, 30 fps).

The camera follows the school; the small map shows the whole track.
Usage, from the repository root:
    python3 -m scripts.animate_shepherd [alignment strength] [seed]
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")  # no window, only files
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FFMpegWriter, FuncAnimation
from matplotlib.collections import PolyCollection

from predprey.geometry import perpendicular, unit
from predprey.params import Params
from predprey.shepherd import simulate_shepherd

WATER, PREY, SHEPHERD, TRACK = "#0b3c5d", "#dfe9ee", "#ff8c42", "#7fb7d1"
# outline of a fish of length 1 that swims along x: body, then tail
OUTLINE = np.array(
    [[0.5, 0], [0.3, 0.1], [0.05, 0.13], [-0.3, 0.03], [-0.5, 0.14]]
    + [[-0.43, 0], [-0.5, -0.14], [-0.3, -0.03], [0.05, -0.13], [0.3, -0.1]]
)


def fish(pos, u, length):
    """Outlines of fish at the positions pos, with headings u."""
    shape = length * OUTLINE
    return pos[:, None] + shape[:, :1] * u[:, None] + shape[:, 1:] * perpendicular(u)[:, None]


def animate(r, path, every=3):
    """Saves the mp4 of the result r of simulate_shepherd, one recorded frame out of every."""
    prey, u, shep = r["prey_pos"][::every], r["prey_u"][::every], r["shep_pos"][::every]
    track = np.vstack([r["path"], r["path"][:1]])
    n = len(prey)
    # smooth camera: running mean over about 2 s of video
    kernel = np.ones(61) / 61
    middle = (prey.mean(axis=1) + shep) / 2
    camera = np.column_stack(
        [np.convolve(np.pad(m, 30, mode="edge"), kernel, mode="valid") for m in middle.T]
    )
    move = np.gradient(shep, axis=0)
    move[np.linalg.norm(move, axis=1) < 1e-9] = [1, 0]
    heading = unit(move)

    fig = plt.figure(figsize=(12.8, 7.2), dpi=100, facecolor=WATER)
    ax = fig.add_axes([0, 0, 1, 1])
    small = fig.add_axes([0.01, 0.62, 0.2, 0.36])
    for a in (ax, small):
        a.set_aspect("equal")
        a.axis("off")
        a.plot(*track.T, "--", color=TRACK, lw=1.5 if a is ax else 0.8)
    school = ax.add_collection(PolyCollection(fish(prey[0], u[0], 1.6), color=PREY, lw=0))
    dog = ax.add_collection(PolyCollection(fish(shep[:1], heading[:1], 5), color=SHEPHERD, lw=0))
    dots = small.scatter(*prey[0].T, s=0.3, color=PREY)
    (dog_dot,) = small.plot(*shep[0], "o", ms=4, color=SHEPHERD)
    everything = np.vstack([prey.reshape(-1, 2), shep, track])
    small.set_xlim(everything[:, 0].min(), everything[:, 0].max())
    small.set_ylim(everything[:, 1].min(), everything[:, 1].max())

    def update(f):
        school.set_verts(fish(prey[f], u[f], 1.6))
        dog.set_verts(fish(shep[f : f + 1], heading[f : f + 1], 5))
        dots.set_offsets(prey[f])
        dog_dot.set_data(shep[f, :1], shep[f, 1:])
        x, y = camera[f]
        ax.set_xlim(x - 64, x + 64)
        ax.set_ylim(y - 36, y + 36)

    FuncAnimation(fig, update, frames=n).save(
        path, writer=FFMpegWriter(fps=30), savefig_kwargs={"facecolor": WATER}
    )
    plt.close(fig)


if __name__ == "__main__":
    alg = float(sys.argv[1]) if len(sys.argv) > 1 else 0.9
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    os.makedirs("results", exist_ok=True)
    result = simulate_shepherd(Params(alg_strength=alg, track=True, shep_time=900), seed=seed)
    animate(result, "results/shepherd.mp4")
