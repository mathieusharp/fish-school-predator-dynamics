"""Figure of the shepherd sweep: how the alignment strength changes the guiding of the school.

Usage, from the repository root:
    python3 -m scripts.plot_shepherd [--speed] OUT.png [LABEL=]SWEEP.jsonl [[LABEL=]SWEEP2.jsonl ...]

Each SWEEP.jsonl is written by scripts/sweep_shepherd.py; its default label is the school size. Bars are 95 %
confidence intervals over runs. A school has split if its largest group holds less than 90 % of
the prey at the end. With --speed, the first panel is the speed of the school instead of the laps,
to compare with the control school without shepherd. Three sweeps at most.
"""

import json
import os
import sys
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import binomtest  # noqa: E402

from predprey.params import Params  # noqa: E402
from scripts.plot_sweep import BLUE, INK, MUTED, ORANGE, PAPER_TRANSITION, SURFACE, style  # noqa: E402
from scripts.sweep_shepherd import SETTING  # noqa: E402


def mean_ci(values):
    half = 1.96 * np.std(values, ddof=1) / len(values) ** 0.5
    return np.mean(values), half, half


def split_ci(values):
    n_split = int(np.sum(np.array(values) < Params.min_cluster))
    ci = binomtest(n_split, len(values)).proportion_ci(method="wilson")
    share = n_split / len(values)
    return share, max(share - ci.low, 0), max(ci.high - share, 0)


TRANSITION_3D = 1.75  # 400 prey, no shepherd

GREEN = "#009e73"  # third sweep
PANELS = [
    ("laps", mean_ci, "Laps done"),
    ("in_lane", mean_ci, "Fraction of prey in the lane"),
    ("group_end", split_ci, "Fraction of runs where\nthe school splits"),
]

if __name__ == "__main__":
    args = sys.argv[1:]
    if args[0] == "--speed":
        args = args[1:]
        PANELS[0] = ("speed", mean_ci, "Speed of the school")
    out_file, sweeps = args[0], args[1:]
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.4), facecolor=SURFACE)
    transition = PAPER_TRANSITION
    for sweep, color, marker, shift in zip(
        sweeps, (BLUE, ORANGE, GREEN), "os^", (-0.012, 0.012, 0), strict=False
    ):
        label, _, path = sweep.rpartition("=")
        runs = defaultdict(list)
        for line in open(path):
            r = json.loads(line)
            runs[r["alg_strength"]].append(r)
        algs = np.array(sorted(runs))
        label = label or f"{r.get('N', SETTING['N'])} prey"
        if r.get("dim", 2) == 3:
            transition = TRANSITION_3D
        for ax, (key, summary, _) in zip(axes, PANELS, strict=True):
            y, low, high = np.array([summary([r[key] for r in runs[a]]) for a in algs]).T
            ax.errorbar(
                algs + shift, y, [low, high], color=color, marker=marker, ms=5, lw=1.8,
                elinewidth=1, label=label,
            )  # fmt: skip
    for ax, (_, _, ylabel) in zip(axes, PANELS, strict=True):
        style(ax, ylabel)
        ax.axvline(transition, color=MUTED, lw=1, ls=":")
        ax.set_xlabel("Alignment strength", color=MUTED)
        ax.set_ylim(0, None)
    axes[1].set_ylim(0, 1.02)
    axes[2].set_ylim(-0.02, 1)
    axes[2].text(transition + 0.04, 0.93, "order transition\n(400 prey, no shepherd)",
                 color=MUTED, fontsize=7.5, va="center")  # fmt: skip
    axes[0].legend(frameon=False, labelcolor=INK, fontsize=8, loc="lower right")
    fig.tight_layout()
    os.makedirs(os.path.dirname(out_file) or ".", exist_ok=True)
    fig.savefig(out_file, dpi=200)
