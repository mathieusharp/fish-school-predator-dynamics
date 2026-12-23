"""Animation of the 3D shepherd (mp4, 1280x720, 30 fps): the camera follows the school.

Far prey are smaller and darker. The small views show the whole track from above, and the school
seen from behind along the track, where the shepherd turns around it.
Usage, from the repository root:
    python3 -m scripts.animate_shepherd_3d [alignment strength] [seed] [N]
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")  # no window, only files
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FFMpegWriter, FuncAnimation
from matplotlib.collections import PolyCollection
from matplotlib.colors import to_rgb

from predprey.geometry import norm, unit
from predprey.params import Params
from predprey.shepherd import simulate_shepherd
from scripts.animate_shepherd import OUTLINE, PREY, SHEPHERD, TRACK, WATER


def smooth(x, half):
    """Running mean over 2 * half + 1 frames."""
    kernel = np.ones(2 * half + 1) / (2 * half + 1)
    return np.column_stack(
        [np.convolve(np.pad(c, half, mode="edge"), kernel, mode="valid") for c in x.T]
    )


def project(points, center, view, distance):
    """Perspective: 2D position, scale and depth of points. view: right, up, forward (rows)."""
    q = (points - center) @ view.T
    scale = distance / np.maximum(distance + q[..., 2], 0.1 * distance)
    return q[..., :2] * scale[..., None], scale, q[..., 2]


def fish(xy, scale, u2, length):
    """Outlines of fish; u2 is the projected heading, shorter when the fish swims along the view."""
    side = np.column_stack([-u2[:, 1], u2[:, 0]]) / np.maximum(norm(u2), 1e-9)[:, None]
    shape = length * OUTLINE
    size = scale[:, None, None]
    return xy[:, None] + size * (shape[:, :1] * u2[:, None] + shape[:, 1:] * side[:, None])


def animate_3d(r, path, every=3, half_width=42):
    """Saves the mp4 of the result r of simulate_shepherd, one recorded frame out of every."""
    prey, u, shep = r["prey_pos"][::every], r["prey_u"][::every], r["shep_pos"][::every]
    track = r["path"]
    n = len(prey)
    com = prey.mean(axis=1)
    camera = smooth(0.75 * com + 0.25 * shep, 30)
    a, b = unit(track[len(track) // 8] - track[0]), track[len(track) // 2] - track[0]
    b = unit(b - (b @ a) * a)
    up = np.cross(a, b)  # normal to the plane of the track
    move = np.gradient(shep, axis=0)
    move[norm(move) < 1e-9] = a
    heading = unit(move)
    closed = np.vstack([track, track[:1]])
    water, light = np.array(to_rgb(WATER)), np.array(to_rgb(PREY))

    fig = plt.figure(figsize=(12.8, 7.2), dpi=100, facecolor=WATER)
    ax = fig.add_axes([0, 0, 1, 1])
    top = fig.add_axes([0.01, 0.62, 0.2, 0.32])
    behind = fig.add_axes([0.8, 0.62, 0.19, 0.32])
    for x in (ax, top, behind):
        x.set_aspect("equal")
        x.axis("off")
    ax.set_xlim(-half_width, half_width)
    ax.set_ylim(-half_width * 9 / 16, half_width * 9 / 16)
    (line,) = ax.plot([], [], "--", color=TRACK, lw=1.5)
    school = ax.add_collection(PolyCollection([], lw=0))
    dog = ax.add_collection(PolyCollection([], color=SHEPHERD, lw=0))

    plane = np.array([a, b])
    top.plot(*((closed - track[0]) @ plane.T).T, "--", color=TRACK, lw=0.8)
    dots = top.scatter([], [], s=0.4, color=PREY)
    (dot,) = top.plot([], [], "o", ms=4, color=SHEPHERD)
    flat = np.vstack([closed, shep, com]) @ plane.T - track[0] @ plane.T
    top.set_xlim(flat[:, 0].min() - 8, flat[:, 0].max() + 8)
    top.set_ylim(flat[:, 1].min() - 8, flat[:, 1].max() + 8)
    top.set_title("from above", color=TRACK, fontsize=9)

    dots_b = behind.scatter([], [], s=1.5, color=PREY)
    (trail,) = behind.plot([], [], color=SHEPHERD, lw=0.8, alpha=0.6)
    (dot_b,) = behind.plot([], [], "o", ms=5, color=SHEPHERD)
    behind.set_xlim(-38, 38)
    behind.set_ylim(-38, 38)
    behind.set_title("from behind", color=TRACK, fontsize=9)
    drift = smooth(np.gradient(com, axis=0), 45)
    right_b = unit(np.cross(drift, up))

    def update(f):
        azimuth = np.deg2rad(-60 + 80 * f / n)  # the camera slowly turns around the school
        elevation = np.deg2rad(28)
        flat_dir = np.cos(azimuth) * a + np.sin(azimuth) * b
        forward = np.cos(elevation) * flat_dir - np.sin(elevation) * up
        right = unit(np.cross(forward, up))
        view = np.array([right, np.cross(right, forward), forward])
        distance = 130

        xy, _, depth = project(closed, camera[f], view, distance)
        line.set_data(*np.where(depth[:, None] > -0.8 * distance, xy, np.nan).T)
        xy, scale, depth = project(prey[f], camera[f], view, distance)
        order = np.argsort(-depth)
        school.set_verts(fish(xy, scale, u[f] @ view[:2].T, 1.2)[order])
        far = np.clip((depth - depth.min()) / max(np.ptp(depth), 1e-9), 0, 1)[:, None]
        school.set_facecolor((light * (1 - 0.6 * far) + water * 0.6 * far)[order])
        xy, scale, _ = project(shep[f : f + 1], camera[f], view, distance)
        dog.set_verts(fish(xy, scale, heading[f : f + 1] @ view[:2].T, 4.5))

        dots.set_offsets((prey[f] - track[0]) @ plane.T)
        dot.set_data(*((shep[f : f + 1] - track[0]) @ plane.T).T)
        axes_b = np.array([right_b[f], up])
        dots_b.set_offsets((prey[f] - com[f]) @ axes_b.T)
        last = slice(max(0, f - 60), f + 1)
        trail.set_data(*((shep[last] - com[last]) @ axes_b.T).T)
        dot_b.set_data(*((shep[f : f + 1] - com[f]) @ axes_b.T).T)

    FuncAnimation(fig, update, frames=n).save(
        path, writer=FFMpegWriter(fps=30), savefig_kwargs={"facecolor": WATER}
    )
    plt.close(fig)


if __name__ == "__main__":
    alg = float(sys.argv[1]) if len(sys.argv) > 1 else 1.75
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    n_prey = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    p = Params(dim=3, N=n_prey, alg_strength=alg, track=True, shep_time=900)
    os.makedirs("results", exist_ok=True)
    animate_3d(simulate_shepherd(p, seed=seed), "results/shepherd_3d.mp4")
