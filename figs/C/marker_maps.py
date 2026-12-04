#!/usr/bin/env python3
"""Real-space maps of the local Chern marker c(r) for single disorder realisations, m = 2.2.

Three cases at the largest available size: s0 inside the plateau, sx at the same strength
(stays trivial), s0 beyond the plateau. The colour scale is centred on zero and clipped;
the boundary rows, which compensate the bulk (the marker sums to zero), exceed it.
Reads data/C/C_marker_<kind>_m2.2_E0_L<L>.npz; computes nothing new.

    python figs/C/marker_maps.py            # -> figs/C/marker_maps.pdf
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "trackC"))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from tc import marker, plotting as P  # noqa: E402

M = 2.2
CASES = [("s0", 4.0), ("sx", 4.0), ("s0", 7.0)]  # (disorder type, W)
CLIP = 2.0


def draw(data_dir=P.DATA_C, m=M, cases=CASES, sample=0):
    P.use_style()
    fig, axes = plt.subplots(1, len(cases), figsize=(P.COLUMN, 1.5), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.02, wspace=0.0)
    im = None
    for ax, (kind, W), tag in zip(axes, cases, "abc"):
        fams = P.find(data_dir, "marker", kind, m)
        if not fams:
            raise SystemExit(f"no marker files for {kind}, m = {m:g} in {data_dir}")
        L, (params, arr) = max(fams.items())
        iW = int(np.argmin(np.abs(arr["W"] - W)))
        if abs(arr["W"][iW] - W) > 1e-9:
            raise SystemExit(f"W = {W:g} is not in the {kind} data")
        cmap = arr["cmap_samples"][iW, sample]
        cbar = marker.bulk_average(cmap.astype(float))
        im = ax.imshow(cmap.T, origin="lower", cmap="RdBu_r", vmin=-CLIP, vmax=CLIP, interpolation="nearest")
        a = marker.bulk_margin(L)
        ax.plot([a - 0.5, L - a - 0.5, L - a - 0.5, a - 0.5, a - 0.5],
                [a - 0.5, a - 0.5, L - a - 0.5, L - a - 0.5, a - 0.5], color="k", lw=0.5, ls=(0, (2, 2)), marker="none")
        ax.set_xticks([]), ax.set_yticks([])
        ax.set_title(f"({tag}) {P.LABELS[kind]}, $W={W:g}$", pad=3)
        value = "0.00" if abs(cbar) < 0.005 else f"{cbar:+.2f}"
        ax.set_xlabel(rf"$\bar c={value}$", labelpad=2)
    cb = fig.colorbar(im, ax=list(axes), location="right", shrink=0.86, aspect=14, pad=0.02, extend="both",
                      ticks=[-CLIP, -1, 0, 1, CLIP])
    cb.set_label(r"$c(\mathbf{r})$", labelpad=1)
    cb.ax.tick_params(length=2)
    cb.outline.set_linewidth(0.5)
    return fig


if __name__ == "__main__":
    data_dir, out = P.standard_args(__doc__, "marker_maps")
    P.save(draw(data_dir), out)
