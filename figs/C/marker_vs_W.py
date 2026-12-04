#!/usr/bin/env python3
"""Bulk-averaged local Chern marker against disorder strength, m = 2.2 (trivial side), E_F = 0.

(a) s0 disorder for all available sizes, with sx at the largest size as the trivial reference;
(b) sz disorder for all available sizes.
Reads data/C/C_marker_<kind>_m2.2_E0_L<L>.npz; computes nothing new.

    python figs/C/marker_vs_W.py            # -> figs/C/marker_vs_W.pdf
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "trackC"))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from tc import collecting, plotting as P  # noqa: E402

M = 2.2
W_MAX = 8.5  # W = 10, 12, 15 are in the data files but not drawn here; that regime is covered by spectral_strong.py


def draw(data_dir=P.DATA_C, m=M):
    P.use_style()
    fam = {kind: P.find(data_dir, "marker", kind, m) for kind in ("s0", "sz", "sx")}
    if not fam["s0"] and not fam["sz"]:
        raise SystemExit(f"no marker files for m = {m:g} in {data_dir}")
    fig, axes = plt.subplots(2, 1, figsize=(P.COLUMN, 3.9), sharex=True, layout="constrained")
    fig.get_layout_engine().set(h_pad=0.02, hspace=0.0)
    used = []
    for ax, kind, tag in zip(axes, ("s0", "sz"), ("(a)", "(b)")):
        ax.axhline(0.0, color=P.GREY, lw=0.5, ls=(0, (1, 2)), zorder=0)
        ax.axhline(-1.0, color=P.GREY, lw=0.5, ls=(0, (1, 2)), zorder=0)
        shades = P.size_shades(kind, fam[kind].keys())
        for L, (params, arr) in fam[kind].items():
            keep = arr["W"] <= W_MAX
            mean, sem = collecting.mean_sem(arr["cbar"])
            P.errorbar(ax, arr["W"][keep], mean[keep], sem[keep], kind, color=shades[L], label=f"$L={L}$")
            used.append((params, arr))
        if kind == "s0" and fam["sx"]:
            L, (params, arr) = max(fam["sx"].items())
            keep = arr["W"] <= W_MAX
            mean, sem = collecting.mean_sem(arr["cbar"])
            P.errorbar(ax, arr["W"][keep], mean[keep], sem[keep], "sx", label=f"{P.LABELS['sx']}, $L={L}$")
            used.append((params, arr))
        ax.set_ylabel(r"bulk marker $\bar c$")
        ax.set_ylim(-1.12, 0.14)
        ax.set_yticks([-1.0, -0.5, 0.0])
        P.panel_label(ax, f"{tag} $D=${P.LABELS[kind]}", loc="lower left")
        ax.legend(loc="lower right", handletextpad=0.5, labelspacing=0.3)
    axes[1].set_xlabel(r"disorder strength $W$")
    axes[1].set_xlim(-0.2, W_MAX + 0.2)
    axes[1].set_xticks(np.arange(0, W_MAX + 0.01, 1.0))
    note = P.samples_note(used)
    if note:
        axes[0].text(0.035, 0.17, note, transform=axes[0].transAxes, ha="left", va="bottom", fontsize=7, color=P.GREY)
    return fig


if __name__ == "__main__":
    data_dir, out = P.standard_args(__doc__, "marker_vs_W")
    P.save(draw(data_dir), out)
