"""Figure comparing several alignment sweeps, e.g. without surface, with surface, attack from below.

Usage, from the repository root:
    python3 -m scripts.plot_sweeps [--relative] [--title=TITLE] OUT.png LABEL=SWEEP.jsonl [...]

Each SWEEP.jsonl is written by scripts/sweep_alignment.py. The figure shows, against alignment
strength, the capture rate (mean, band +- standard error), the escape ratio R_esc (bootstrap over
runs, only for sweeps with the control school) and the polarization when the predator appears.
A table of the same numbers is printed. With --relative, each capture rate curve is divided by
its mean over the alignment strengths, to compare the shapes of sweeps whose levels differ (for
example the confused predator of issue #11, which catches about half as many prey).
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

# same style as the figures of report 1 (importing report_figures also sets its fonts)
from scripts.plot_sweep import escape_ratio, load  # noqa: E402
from scripts.report_figures import GRID, INK, MAGENTA, MUTED, curve  # noqa: E402

# Okabe-Ito palette (colour-blind safe)
COLORS = ["#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7"]

if __name__ == "__main__":
    args = sys.argv[1:]
    relative = args[0] == "--relative"
    if relative:
        args = args[1:]
    fig_title = args.pop(0).split("=", 1)[1] if args[0].startswith("--title=") else None
    out = args[0]
    sweeps = [arg.split("=", 1) for arg in args[1:]]
    fig, axes = plt.subplots(3, 1, figsize=(2.7, 3.6), sharex=True)
    for (label, path), color in zip(sweeps, COLORS, strict=False):
        data = load(path)
        algs = np.array(sorted(data["capture_rate"]))
        rate = [np.array(data["capture_rate"][a]) for a in algs]
        pol = [np.array(data["polarization_start"][a]) for a in algs]
        mean = np.array([r.mean() for r in rate])
        se = np.array([r.std(ddof=1) / np.sqrt(len(r)) for r in rate])
        scale = mean.mean() if relative else 1.0
        curve(axes[0], algs, mean / scale, se / scale, color, label=label)
        axes[2].plot(algs, [p.mean() for p in pol], color=color, marker="o", ms=2.5, lw=1.5)
        print(
            f"\n{label} ({path})\nalg   | runs | capture rate      | R_esc           | polarization"
        )
        paired = all(len(data["capture_rate_nf"][a]) == len(data["capture_rate"][a]) for a in algs)
        esc = []
        for a, r, m, s, p in zip(algs, rate, mean, se, pol, strict=True):
            e = escape_ratio(r, np.array(data["capture_rate_nf"][a])) if paired else (np.nan,) * 2
            esc.append(e)
            print(
                f"{a:<5} | {len(r):4} | {m:.4f} ± {s:.4f} | {e[0]:6.3f} ± {e[1]:.3f} | {p.mean():.3f}"
            )
        if paired:
            esc = np.array(esc)
            curve(axes[1], algs, esc[:, 0], esc[:, 1], color)
        print(f"lowest capture rate at {algs[np.argmin(mean)]}")
        if label == sweeps[0][0]:
            # transition of the first sweep: maximum of chi, i.e. of the variance of Phi
            transition = algs[np.argmax([p.var() for p in pol])]
    panels = [
        ("Capture rate", r"$\gamma_c$ / mean" if relative else r"$\gamma_c$ (± s.e.)"),
        ("Escape ratio", r"$R_\mathrm{esc}$"),
        ("Polarization", r"$\Phi$"),
    ]
    for ax, (title, ylabel) in zip(axes, panels, strict=True):
        ax.set_title(title, loc="left", color=INK, fontweight="bold")
        ax.set_ylabel(ylabel)
        ax.grid(axis="y", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.axvline(transition, color=MAGENTA, lw=1, ls="-.", zorder=0)
    if relative:
        axes[0].axhline(1, color=MUTED, lw=0.8)
    axes[1].axhline(0, color=MUTED, lw=0.8)
    axes[2].text(
        transition,
        0.95,
        "χ max ",
        color=MAGENTA,
        transform=axes[2].get_xaxis_transform(),
        ha="right",
        va="top",
    )
    axes[2].set_xlabel(r"alignment strength $\mu_\mathrm{alg}$")
    # in the polarization panel, below the curve, where it is empty
    axes[2].legend(
        *axes[0].get_legend_handles_labels(),
        loc="lower right",
        frameon=False,
        fontsize=6,
        handlelength=1.2,
        handletextpad=0.4,
        labelspacing=0.2,
        borderaxespad=0.2,
    )
    if fig_title:
        fig.suptitle(fig_title, color=INK, fontweight="bold", fontsize=9)
    fig.tight_layout(pad=0.3)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    fig.savefig(out, dpi=200)
    print(f"\nsaved {out}")
