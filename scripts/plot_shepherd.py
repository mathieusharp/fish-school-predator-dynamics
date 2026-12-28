"""Figure of the shepherd sweep: how the alignment strength changes the guiding of the school.

Usage, from the repository root:
    python3 -m scripts.plot_shepherd [--speed] OUT.png [LABEL=]SWEEP.jsonl [[LABEL=]SWEEP2.jsonl ...]

Each SWEEP.jsonl is written by scripts/sweep_shepherd.py; its default label is the
school size. Bands are 95 % confidence intervals over runs. A school has split if its largest group holds less than 90 % of
the prey at the end. With --speed, the first panel is the speed of the school instead of the laps,
to compare with the control school without shepherd. Same style as the
figures of the reports; a .pdf is also written next to OUT.png.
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
from scripts.plot_sweep import PAPER_TRANSITION  # noqa: E402

# same style as the figures of the reports (importing report_figures also sets its fonts)
from scripts.plot_sweeps import COLORS  # noqa: E402
from scripts.report_figures import GRID, INK, MAGENTA  # noqa: E402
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

PANELS = [
    ("laps", mean_ci, "Laps done", "laps"),
    ("in_lane", mean_ci, "Prey in the lane", "fraction"),
    ("group_end", split_ci, "Runs where the school splits", "fraction"),
]

if __name__ == "__main__":
    args = sys.argv[1:]
    if args[0] == "--speed":
        args = args[1:]
        PANELS[0] = ("speed", mean_ci, "Speed of the school", "speed")
    out_file, sweeps = args[0], args[1:]
    fig, axes = plt.subplots(3, 1, figsize=(2.7, 3.6), sharex=True)
    dim = 2
    for sweep, color in zip(sweeps, COLORS, strict=False):
        label, _, path = sweep.rpartition("=")
        runs = defaultdict(list)
        for line in open(path):
            r = json.loads(line)
            runs[r["alg_strength"]].append(r)
        algs = np.array(sorted(runs))
        label = label or f"{r.get('N', SETTING['N'])} prey"
        dim = r.get("dim", 2)
        for ax, (key, summary, _, _) in zip(axes, PANELS, strict=True):
            y, low, high = np.array([summary([r[key] for r in runs[a]]) for a in algs]).T
            ax.plot(algs, y, color=color, marker="o", ms=2.5, lw=1.5, label=label)
            ax.fill_between(algs, y - low, y + high, color=color, alpha=0.18, lw=0)
    transition = TRANSITION_3D if dim == 3 else PAPER_TRANSITION
    for ax, (_, _, title, ylabel) in zip(axes, PANELS, strict=True):
        ax.set_title(title, loc="left", color=INK, fontweight="bold")
        ax.set_ylabel(ylabel)
        ax.grid(axis="y", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.axvline(transition, color=MAGENTA, lw=1, ls="-.", zorder=0)
    axes[0].set_ylim(0, None)
    axes[1].set_ylim(0, 1.05)
    axes[2].set_ylim(-0.015, 0.5)  # splits are rare: same zoomed scale on all the figures
    axes[2].text(
        transition,
        0.95,
        "transition ",
        color=MAGENTA,
        transform=axes[2].get_xaxis_transform(),
        ha="right",
        va="top",
    )
    axes[2].set_xlabel(r"alignment strength $\mu_\mathrm{alg}$")
    # in the last panel, above the curves, where it is empty
    axes[2].legend(
        *axes[0].get_legend_handles_labels(),
        loc="upper right",
        frameon=False,
        fontsize=6,
        handlelength=1.2,
        handletextpad=0.4,
        labelspacing=0.2,
        borderaxespad=0.2,
    )
    fig.suptitle(f"{dim}D", color=INK, fontweight="bold", fontsize=9)
    fig.tight_layout(pad=0.3)
    os.makedirs(os.path.dirname(out_file) or ".", exist_ok=True)
    fig.savefig(out_file, dpi=200)
    fig.savefig(os.path.splitext(out_file)[0] + ".pdf")
