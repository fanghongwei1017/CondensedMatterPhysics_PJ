#!/usr/bin/env python3
"""Literature benchmark: bulk-averaged Chern marker for m = -1 with s0 disorder.

Curves for different sizes should cross near the published transition W_c = 6.01 +- 0.02
(arXiv:2606.03426, same model and the same definition of W).
Reads data/C/C_marker_s0_m-1_E0_L<L>.npz; computes nothing new.

    python figs/C/marker_benchmark.py       # -> figs/C/marker_benchmark.pdf
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "trackC"))

import matplotlib.pyplot as plt  # noqa: E402

from tc import collecting, plotting as P  # noqa: E402

M = -1.0
WC_REF, WC_ERR = 6.01, 0.02


def draw(data_dir=P.DATA_C, m=M):
    P.use_style()
    fams = P.find(data_dir, "marker", "s0", m)
    if not fams:
        raise SystemExit(f"no benchmark files (s0, m = {m:g}) in {data_dir}")
    fig, ax = plt.subplots(figsize=(P.COLUMN, 2.5), layout="constrained")
    ax.axvspan(WC_REF - WC_ERR, WC_REF + WC_ERR, color=P.GREY, alpha=0.35, lw=0, zorder=0)
    shades = P.size_shades("s0", fams.keys(), lightest=0.65)
    used = []
    for L, (params, arr) in fams.items():
        mean, sem = collecting.mean_sem(arr["cbar"])
        P.errorbar(ax, arr["W"], mean, sem, "s0", color=shades[L], label=f"$L={L}$")
        used.append((params, arr))
    ax.set_xlabel(r"disorder strength $W$")
    ax.set_ylabel(r"bulk marker $\bar c$")
    ax.set_ylim(-0.05, 1.08)
    ax.margins(x=0.04)
    ax.legend(loc="lower left", title=rf"$m={m:g}$, $D=${P.LABELS['s0']}", alignment="left",
              handletextpad=0.5, labelspacing=0.3)
    ax.text(WC_REF + 0.1, 1.04, r"published $W_c=6.01(2)$", fontsize=7, color=P.GREY, va="top", ha="left")
    note = P.samples_note(used)
    if note:
        ax.text(0.965, 0.80, note, transform=ax.transAxes, ha="right", va="top", fontsize=7, color=P.GREY)
    return fig


if __name__ == "__main__":
    data_dir, out = P.standard_args(__doc__, "marker_benchmark")
    P.save(draw(data_dir), out)
