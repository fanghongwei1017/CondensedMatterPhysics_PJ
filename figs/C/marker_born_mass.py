#!/usr/bin/env python3
"""Weak disorder: the disorder-averaged marker follows the clean marker at the Born-renormalised mass.

Horizontal axis: first-order Born mass  mbar = m - s_D (W^2/12) I(m),  I(m) = <d_z/|d|^2>_BZ,
with s_D = +1 for disorder that commutes with sigma_z (s0, sz: the mass decreases) and
s_D = -1 for disorder that anticommutes with it (sx, sy: the mass increases); m = 2.2.
Vertical axis: -cbar at L = 24 (the size available for all four disorder types), log scale.
Line: the clean model at mass mbar (data/C/C_marker_clean_m1.9-3_E0_L24.npz from
trackC/run_clean_scan.py). No parameter is fitted.
Reads data/C/C_marker_<kind>_m2.2_E0_L24.npz; computes only the integral I(m).

    python figs/C/marker_born_mass.py       # -> figs/C/marker_born_mass.pdf
"""
import glob
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "trackC"))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from tc import analysis, collecting, plotting as P  # noqa: E402

M, L = 2.2, 24
SIGN = {"s0": +1, "sz": +1, "sx": -1, "sy": -1}
SIZE = {"s0": 2.9, "sz": 3.9, "sx": 2.9, "sy": 4.6}   # markers of types that share a mass are nested, not hidden
X_LIM = (1.925, 2.56)


def draw(data_dir=P.DATA_C):
    P.use_style()
    clean = glob.glob(os.path.join(data_dir, f"C_marker_clean_m*_E0_L{L}.npz"))
    if not clean:
        raise SystemExit(f"no clean scan for L = {L} in {data_dir}: run trackC/run_clean_scan.py")
    _, c = collecting.load(clean[0])
    I = analysis.born_integral(M)
    mass = lambda kind, W: M - SIGN[kind] * W ** 2 / 12.0 * I

    fig, ax = plt.subplots(figsize=(P.COLUMN, 2.75), layout="constrained")
    inside = (c["m"] >= X_LIM[0]) & (c["m"] <= X_LIM[1])
    ax.plot(c["m"][inside], -c["cbar"][inside], color="k", lw=0.9, marker="none", label="clean, mass $\\bar m$", zorder=1)
    ax.axvline(2.0, color=P.GREY, lw=0.5, ls=(0, (1, 2)), zorder=0)
    for kind in ("sz", "s0", "sy", "sx"):
        fams = P.find(data_dir, "marker", kind, M)
        if L not in fams:
            continue
        arr = fams[L][1]
        mean, sem = collecting.mean_sem(arr["cbar"])
        x = mass(kind, arr["W"])
        keep = (arr["W"] > 0) & (x > X_LIM[0]) & (x < X_LIM[1]) & (mean < 0)
        P.errorbar(ax, x[keep], -mean[keep], sem[keep], kind, linewidth=0, markersize=SIZE[kind], label=P.LABELS[kind],
                   zorder=3 if kind in ("s0", "sx") else 2)
    ax.set_yscale("log")
    ax.set_ylim(8e-5, 0.9)
    ax.set_xlim(*X_LIM)
    ax.set_xlabel(r"first-order Born mass $\bar m$")
    ax.set_ylabel(r"bulk marker $-\bar c$")
    handles, labels = ax.get_legend_handles_labels()
    order = [labels.index(k) for k in ("clean, mass $\\bar m$", P.LABELS["s0"], P.LABELS["sz"], P.LABELS["sx"], P.LABELS["sy"]) if k in labels]
    ax.legend([handles[i] for i in order], [labels[i] for i in order], loc="lower left", bbox_to_anchor=(0.135, 0.0),
              handletextpad=0.5, labelspacing=0.3)
    ax.text(0.965, 0.95, f"$m={M:g}$, $L={L}$\n50 samples per point", transform=ax.transAxes, ha="right", va="top", fontsize=7,
            color=P.GREY, linespacing=1.3)
    ax.text(2.0, 0.55, r" $\bar m=2$", fontsize=7, color=P.GREY, ha="left", va="center")

    # top axis: the disorder strength that gives each mass (left of m: s0, sz; right of m: sx, sy)
    top = ax.secondary_xaxis("top")
    ticks = [(mass("s0", w), f"{w:g}") for w in (2.5, 2.0, 1.0)] + [(M, "0")] + [(mass("sx", w), f"{w:g}") for w in (1.0, 2.0, 3.0)]
    top.set_xticks([t for t, _ in ticks], [s for _, s in ticks])
    top.set_xlabel(rf"$W$ for {P.LABELS['s0']}, {P.LABELS['sz']} $\leftarrow$ $\,|\,$ $\rightarrow$ $W$ for {P.LABELS['sx']}, {P.LABELS['sy']}", labelpad=3)
    top.tick_params(direction="in", length=3)
    ax.tick_params(top=False, which="both")
    return fig


if __name__ == "__main__":
    data_dir, out = P.standard_args(__doc__, "marker_born_mass")
    P.save(draw(data_dir), out)
