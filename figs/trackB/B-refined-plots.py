"""Plot the Track B bulk size comparison and local disorder-grid refinements."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

FIG_DIR = Path(__file__).resolve().parent
ROOT = FIG_DIR.parents[1]
sys.path.insert(0, str(ROOT))
from trackB.plot_results import COLORS, DATA_DIR, LABELS, panel, save, statistics, typical_curve


def read_points(suite, kind, mass, width, *, periodic=False):
    boundary = "pbc" if periodic else "open"
    path = DATA_DIR / f"B_{suite}_g_{kind}_m{mass:g}_E0_M{width}_L{3 * width}_{boundary}.npz"
    with np.load(path, allow_pickle=False) as dataset:
        metadata = json.loads(str(dataset["metadata"]))
        if metadata["suite"] != suite or not np.all(dataset["done"]):
            raise ValueError(f"Wrong suite or incomplete sweep: {path.name}")
        points = {}
        for index, point in enumerate(metadata["points"]):
            w, n = point["strength"], point["count"]
            expected_device = (kind, mass, width, 3 * width, 0, periodic)
            actual_device = tuple(
                point[key] for key in ("kind", "mass", "width", "length", "energy", "periodic_y")
            )
            values = dataset["g"][index, :n]
            logs = dataset["log_g"][index, :n]
            if (actual_device != expected_device or dataset["n"][index] != n
                    or not np.isclose(dataset["w"][index], w, rtol=0, atol=1e-12)
                    or not np.allclose(values, np.exp(logs), rtol=1e-14, atol=0)):
                raise ValueError(f"Point or conductance metadata mismatch: {path.name}")
            points[round(w, 10)] = dict(n=n, **statistics(values, logs))
        return points


def bulk_size_plot():
    widths = (20, 40, 60, 80)
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.35), layout="constrained")
    for letter, kind, ax in zip("ab", ("sigma0", "sigmaz"), axes):
        panel(ax, f"({letter})  {LABELS[kind]} disorder")
        color = COLORS[kind]
        for suite, periodic, label, linestyle, face in (
            ("size", False, "Open strip", "-", color),
            ("bulk_size", True, "Cylinder", "--", "white"),
        ):
            rows = [
                read_points(suite, kind, 2.2, width, periodic=periodic)[8.5]
                for width in widths
            ]
            if any(row["n"] != 160 or not np.isfinite(row["log_sem"]) for row in rows):
                raise ValueError(f"Unmatched realization count or non-finite uncertainty: {suite}, {kind}")
            typical_curve(
                ax, rows, widths, color=color, label=label, linestyle=linestyle,
                marker="o" if not periodic else "s", markerfacecolor=face,
            )
        ax.set(xlabel="Transverse size $M$", ylabel=r"$g_{\mathrm{typ}}$", xticks=widths)
        ax.margins(x=0.075, y=0.14)
    axes[0].set_yscale("log")
    axes[1].yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
    axes[0].legend(loc="upper right")
    save(fig, "bulk-scaling", preview=True)


def draw_refined_cut(ax, *, kind, mass, w_limits, expected_n):
    old_suite = "main" if mass == 2.2 else "topological_side"
    original = read_points(old_suite, kind, mass, width=40)
    additional = read_points("refinement", kind, mass, width=40)
    if set(original) & set(additional):
        raise ValueError(f"Duplicate existing and added grid points for {kind}, mass {mass}")
    merged = original | additional
    lo, hi = (round(10 * edge) for edge in w_limits)
    missing = {k / 10 for k in range(lo, hi + 1)} - set(merged)
    if missing:
        raise ValueError(f"Missing grid points {sorted(missing)} for {kind}, mass {mass}")
    w = np.array(sorted(key for key in merged if w_limits[0] <= key <= w_limits[1]))
    means = np.array([merged[key]["mean"] for key in w])
    sems = np.array([merged[key]["sem"] for key in w])
    if any(merged[key]["n"] != expected_n for key in w):
        raise ValueError(f"Unexpected realization count for {kind}, mass {mass}")
    color = COLORS[kind]
    marker = {"sigma0": "o", "sigmaz": "s", "sigmax": "^"}[kind]
    ax.errorbar(w, means, yerr=sems, capsize=1.7, elinewidth=0.8,
                linewidth=1.12, color=color, zorder=2)
    old = np.array([key in original for key in w], dtype=bool)
    for select, face, size in ((old, "white", 4.0), (~old, color, 3.5)):
        ax.plot(w[select], means[select], linestyle="none", marker=marker,
                color=color, markerfacecolor=face, markeredgewidth=0.85,
                markersize=size, zorder=3)


def refinement_plot():
    fig, axes = plt.subplots(1, 3, figsize=(6.8, 2.55), sharey=True, layout="constrained")
    setup = (
        ("(a)  Plateau onset, $m=2.2$", (2.2, 3.2), (2.2, 2.4, 2.6, 2.8, 3.0, 3.2),
         2.2, ("sigma0", "sigmaz"), 200),
        ("(b)  High-$W$ flank, $m=2.2$", (5.4, 6.8), (5.4, 5.7, 6.0, 6.3, 6.6),
         2.2, ("sigma0", "sigmaz"), 200),
        ("(c)  $\\sigma_x$ disorder, $m=1.8$", (1.8, 2.6), (1.8, 2.0, 2.2, 2.4, 2.6),
         1.8, ("sigmax",), 100),
    )
    for ax, (title, limits, ticks, mass, kinds, n) in zip(axes, setup):
        panel(ax, title)
        ax.axhline(1, linestyle=":", color="0.6", linewidth=0.8)
        for kind in kinds:
            draw_refined_cut(ax, kind=kind, mass=mass, w_limits=limits, expected_n=n)
        x_pad = 0.04 * (limits[1] - limits[0])
        ax.set(xlim=(limits[0] - x_pad, limits[1] + x_pad), xticks=ticks,
               ylim=(-0.065, 1.085), yticks=np.linspace(0, 1, 6))
    axes[0].set_ylabel(r"$\langle g\rangle$")
    axes[1].set_xlabel("Disorder width $W$")
    axes[0].legend(
        [Line2D([], [], color=COLORS[kind], linewidth=1.2) for kind in ("sigma0", "sigmaz")],
        [LABELS[kind] for kind in ("sigma0", "sigmaz")],
        loc="upper left", bbox_to_anchor=(0.02, 0.92), ncol=2,
    )
    provenance = [
        Line2D([], [], marker="o", linestyle="none", color="0.25", markerfacecolor=face, markersize=4)
        for face in ("white", "0.25")
    ]
    fig.legend(provenance, ("Existing samples", "Added grid points"),
               loc="outside lower center", ncol=2)
    save(fig, "grid-refinement", preview=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", choices=("all", "bulk", "refinement"), default="all")
    selection = parser.parse_args().plot
    plt.style.use(ROOT / "trackB" / "t04_transport.mplstyle")
    if selection in ("all", "bulk"):
        bulk_size_plot()
    if selection in ("all", "refinement"):
        refinement_plot()


if __name__ == "__main__":
    main()
