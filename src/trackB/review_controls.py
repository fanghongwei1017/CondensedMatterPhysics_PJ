"""Plot the transverse-width and reverse-transition checks for Track B."""

from __future__ import annotations

from .plot_results import COLORS, LABELS, ROOT, line, mean_curve, panel, read_ensembles, save, typical_curve

import matplotlib.pyplot as plt
import numpy as np


def cylinder_check(ax, rows, kind: str) -> None:
    for width, marker, linestyle in ((40, "o", "-"), (41, "s", "--")):
        ensemble, strengths = line(rows, "review_cylinder", "strength", kind=kind, width=width)
        typical_curve(
            ax, ensemble, strengths, marker=marker, linestyle=linestyle,
            color=COLORS[kind], label=f"$M={width}$",
            markerfacecolor="white" if width == 41 else COLORS[kind],
        )
    ax.set(xlim=(2.27, 2.73), yscale="log", ylim=(1e-8, 1.5))
    ax.set_xticks([2.3, 2.4, 2.5, 2.6, 2.7])
    ax.set_yticks([1e-8, 1e-6, 1e-4, 1e-2, 1])
    ax.legend(loc="best", handlelength=2)


def reverse_check(ax, rows) -> None:
    ensemble_80, strengths = line(rows, "review_reverse", "strength", kind="sigmax", width=80)
    ensemble_40 = {
        row["strength"]: row for row in rows
        if row["suite"] in ("topological_side", "refinement")
        and row["width"] == 40 and row["kind"] == "sigmax"
    }
    for width, ensemble, marker, linestyle in (
        (40, [ensemble_40[float(w)] for w in strengths], "o", "-"),
        (80, ensemble_80, "s", "--"),
    ):
        mean_curve(
            ax, ensemble, strengths, marker=marker, linestyle=linestyle,
            color=COLORS["sigmax"], label=f"$M={width}$",
            markerfacecolor="white" if width == 80 else COLORS["sigmax"],
        )
    ax.set(xlim=(1.97, 2.53), ylim=(-0.025, 1.05))
    ax.set_xticks(np.arange(20, 26) / 10)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.legend(loc="upper right", handlelength=2)


def main() -> None:
    suites = ("review_cylinder", "review_reverse", "topological_side", "refinement")
    rows, _ = read_ensembles(suites)
    with plt.style.context(ROOT / "src" / "trackB" / "t04_transport.mplstyle"):
        fig, axes = plt.subplots(1, 3, figsize=(6.8, 2.18), layout="constrained")
        for index, kind in enumerate(("sigma0", "sigmaz")):
            ax = axes[index]
            panel(ax, f"({chr(97 + index)})  {LABELS[kind]} cylinder, $m=2.2$")
            cylinder_check(ax, rows, kind)
        panel(axes[2], f"(c)  {LABELS['sigmax']} strip, $m=1.8$")
        reverse_check(axes[2], rows)
        for ax in axes:
            ax.set_xlabel("Disorder width $W$")
        axes[1].tick_params(labelleft=False)
        axes[0].set_ylabel(r"Typical conductance $g_{\mathrm{typ}}$")
        axes[2].set_ylabel(r"Mean conductance $\langle g\rangle$")
        save(fig, "review-controls", preview=True)


if __name__ == "__main__":
    main()
