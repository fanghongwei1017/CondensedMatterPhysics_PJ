#!/usr/bin/env python3
"""Bulk-averaged local Chern marker against disorder strength, m = 2.2 (trivial side), E_F = 0.

(a) s0 disorder for all available sizes, with sx at the largest size as the trivial reference;
(b) sz disorder for all available sizes.
The best plateau value at the largest size is printed in each panel (mean and standard error).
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
W_MAX = 10.0  # W = 12, 15 are in the data files but not drawn: the marker has vanished there (see the text)
X_NOTE = 4.55  # horizontal position of the printed plateau value: the middle of the well


def draw(data_dir=P.DATA_C, m=M):
    P.use_style()
    fam = {kind: P.find(data_dir, "marker", kind, m) for kind in ("s0", "sz", "sx")}
    if not fam["s0"] and not fam["sz"]:
        raise SystemExit(f"no marker files for m = {m:g} in {data_dir}")
    fig, axes = plt.subplots(2, 1, figsize=(P.COLUMN, 3.9), sharex=True, layout="constrained")
    fig.get_layout_engine().set(h_pad=0.02, hspace=0.0)
    used = []
    for ax, kind, tag, y_note in zip(axes, ("s0", "sz"), ("(a)", "(b)"), (-0.42, -0.50)):
        ax.axhline(0.0, color=P.GREY, lw=0.5, ls=(0, (1, 2)), zorder=0)
        ax.axhline(-1.0, color=P.GREY, lw=0.5, ls=(0, (1, 2)), zorder=0)
        shades = P.size_shades(kind, fam[kind].keys())
        for L, (params, arr) in fam[kind].items():
            keep = arr["W"] <= W_MAX
            mean, sem = collecting.mean_sem(arr["cbar"])
            P.errorbar(ax, arr["W"][keep], mean[keep], sem[keep], kind, color=shades[L], label=f"$L={L}$")
            used.append((params, arr))
        if fam[kind]:  # headline number: the best plateau value at the largest size
            L, (params, arr) = max(fam[kind].items())
            mean, sem = collecting.mean_sem(arr["cbar"])
            i = int(np.nanargmin(mean))
            ax.text(X_NOTE, y_note, rf"$\bar c={P.value_err(mean[i], sem[i])}$" + f"\n$L={L}$, $W={arr['W'][i]:g}$",
                    ha="center", va="center", fontsize=7, color=P.COLORS[kind], linespacing=1.25)
        if kind == "s0" and fam["sx"]:
            L, (params, arr) = max(fam["sx"].items())
            keep = arr["W"] <= W_MAX
            mean, sem = collecting.mean_sem(arr["cbar"])
            P.errorbar(ax, arr["W"][keep], mean[keep], sem[keep], "sx", label=f"{P.LABELS['sx']}, $L={L}$")
            used.append((params, arr))
        ax.set_ylabel(r"bulk marker $\bar c$")
        ax.set_ylim(-1.14, 0.34)
        ax.set_yticks([-1.0, -0.5, 0.0])
        P.panel_label(ax, f"{tag} $D=${P.LABELS[kind]}", loc="upper left")
        ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.105), handletextpad=0.5, labelspacing=0.3)
    axes[1].set_xlabel(r"disorder strength $W$")
    axes[1].set_xlim(-0.25, W_MAX + 0.25)
    axes[1].set_xticks(np.arange(0, W_MAX + 0.01, 1.0))
    note = P.samples_note(used)
    if note:
        axes[0].text(0.965, 0.95, note, transform=axes[0].transAxes, ha="right", va="top", fontsize=7, color=P.GREY)
    return fig


if __name__ == "__main__":
    data_dir, out = P.standard_args(__doc__, "marker_vs_W")
    P.save(draw(data_dir), out)
