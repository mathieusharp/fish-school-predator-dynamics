"""Animation of one run : gif for the README, mp4 for the video (1280x720, 30 fps).

Prey as arrows, predator in red, caught prey disappear.
Usage, from the repository root:
    python3 -m scripts.animate [dim]

dim is 2 (default) or 3 (issue #10). In 3D the files are results/run_3d.gif and .mp4.
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")  # no window, only files
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FFMpegWriter, FuncAnimation, PillowWriter

from predprey.params import Params
from predprey.simulation import simulate

if len(sys.argv) > 1:
    dim = int(sys.argv[1])
else:
    dim = 2

if dim == 3:
    suffix = "_3d"
else:
    suffix = ""

# r = simulate(Params(dim=dim, N=100, pred_time=20, attack_time=20), seed=1)  # small run, testing
r = simulate(Params(dim=dim), seed=1)  # full run

P, U = r["prey_pos"], r["prey_u"]  # shape (frames, N, dim) and NaN if prey is caught
X, V = r["pred_pos"], r["pred_u"]  # shape (frames, dim)

if dim == 3:
    kw = {"projection": "3d"}
else:
    kw = {}
fig, ax = plt.subplots(figsize=(12.8, 7.2), dpi=100, subplot_kw=kw)  # 1280*720
if dim == 3:
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
if dim == 2:
    ax.set_aspect("equal")

n_frames = len(P)
prey_length, pred_length = 1.5, 3.0

if dim == 3:
    prey = pred = None
else:
    prey = ax.quiver(
        P[0, :, 0], P[0, :, 1], U[0, :, 0], U[0, :, 1], color="black", scale=60
    )  # x,y,u,v for every prey
    pred = ax.quiver(X[0, 0], X[0, 1], V[0, 0], V[0, 1], color="red", scale=40)  # x,y,u,v for pred


def draw_3d(f):
    """Draws the arrows of frame f, after removing those of the previous one.

    A 3D quiver is a Line3DCollection: it only keeps the line segments of each arrow and has
    no set_UVC, so the arrows cannot be moved and are drawn again at every frame.
    """
    global prey, pred
    if prey is not None:
        prey.remove()
        pred.remove()
    prey = ax.quiver(
        P[f, :, 0],
        P[f, :, 1],
        P[f, :, 2],
        U[f, :, 0],
        U[f, :, 1],
        U[f, :, 2],
        color="black",
        length=prey_length,
    )  # x,y,z,u,v,w for every prey
    pred = ax.quiver(
        X[f, 0], X[f, 1], X[f, 2], V[f, 0], V[f, 1], V[f, 2], color="red", length=pred_length
    )


def update(f):
    """Moves the arrows to frame f and zooms so that all prey and the predator stay in view"""
    if dim == 3:
        draw_3d(f)
    else:
        prey.set_offsets(P[f])
        prey.set_UVC(U[f, :, 0], U[f, :, 1])
        pred.set_offsets(X[f])
        pred.set_UVC(V[f, 0], V[f, 1])
    low = np.minimum(np.nanmin(P[f], axis=0), X[f])
    high = np.maximum(np.nanmax(P[f], axis=0), X[f])
    center = (low + high) / 2
    if dim == 3:
        half = max(6, *(high - low) / 2) + 2
        ax.set_xlim(center[0] - half, center[0] + half)
        ax.set_ylim(center[1] - half, center[1] + half)
        ax.set_zlim(center[2] - half, center[2] + half)
        ax.set_box_aspect((1, 1, 1), zoom=1.15)
        ax.view_init(elev=18, azim=-85 + 50 * f / n_frames)
    else:
        half_width = max(25, (high[0] - low[0]) / 2, (high[1] - low[1]) / 2 * 16 / 9) + 5
        ax.set_xlim(center[0] - half_width, center[0] + half_width)
        ax.set_ylim(
            center[1] - half_width * 9 / 16, center[1] + half_width * 9 / 16
        )  # for a 16:9 screen
    return prey, pred


anim = FuncAnimation(fig, update, frames=n_frames)
os.makedirs("results", exist_ok=True)
anim.save(f"results/run{suffix}.gif", writer=PillowWriter(fps=15), dpi=40)
anim.save(f"results/run{suffix}.mp4", writer=FFMpegWriter(fps=30))
