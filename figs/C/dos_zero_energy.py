#!/usr/bin/env python3
"""Density of states close to E_F = 0 for s0 and sz disorder, m = 2.2, periodic samples, one disorder strength.

rho(E) per state on fixed logarithmic bins of |E| for the three sizes. Filled symbols: bins above
the mean level spacing of that size, where the histogram measures the bulk density; open symbols:
bins below it, which hold the statistics of the lowest one or two levels of a finite sample.
The line is a weighted fit rho = a + b ln|E| through the filled symbols of all sizes
(tc.analysis.dos_log_fit). A density that keeps rising towards E = 0 on this axis is the
zero-energy enhancement of class D (sz); class A (s0) has no structure at E = 0.
Reads data/C/C_spec_<kind>_m2.2_E0_L<L>pbc.npz; computes nothing new from Hamiltonians.

    python figs/C/dos_zero_energy.py        # -> figs/C/dos_zero_energy.pdf
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "trackC"))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from tc import analysis, plotting as P  # noqa: E402

M = 2.2
W_SHOWN = 8.0
E_MIN = 1.0e-4   # bins below this hold too few levels to be drawn


def draw(data_dir=P.DATA_C, m=M, w=W_SHOWN):
    P.use_style()
    fig, axes = plt.subplots(1, 2, figsize=(P.COLUMN, 2.35), sharey=True, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.02, wspace=0.0)
    drawn = 0
    for ax, kind, tag in zip(axes, ("s0", "sz"), ("(a)", "(b)")):
        fams = P.find(data_dir, "spec", kind, m, pbc=True)
        if not fams:
            continue
        curves = analysis.dos_curves(fams, w)
        fit = analysis.dos_log_fit(curves)
        shades = P.size_shades(kind, curves.keys())
        for L, c in curves.items():
            shown = np.isfinite(c["rho"]) & (c["E"] >= E_MIN)
            for sel, hollow in ((shown & c["bulk"], False), (shown & ~c["bulk"], True)):
                if sel.any():
                    P.errorbar(ax, c["E"][sel], c["rho"][sel], c["err"][sel], kind, color=shades[L], linewidth=0,
                               label=None if hollow else f"$L={L}$", **({"markerfacecolor": "white"} if hollow else {}))
            drawn += 1
        xs = np.geomspace(fit["E_lo"], fit["E_hi"], 50)
        ax.plot(xs, fit["intercept"] + fit["slope"] * np.log(xs), color="k", lw=0.8, marker="none", zorder=5)
        ax.text(0.5, 0.80, r"$\mathrm{d}\rho/\mathrm{d}\,\ln|E|$" + "\n" + rf"$={P.value_err(fit['slope'], fit['err'])}$",
                transform=ax.transAxes, ha="center", va="top", fontsize=7, linespacing=1.3)
        ax.set_xscale("log")
        ax.set_xlim(E_MIN * 0.75, 0.075)
        ax.set_xticks([1e-4, 1e-3, 1e-2])
        ax.set_xlabel(r"energy $|E|$")
        ax.set_title(f"{tag} $D=${P.LABELS[kind]}, $W={w:g}$", pad=3)
        ax.legend(loc="upper right", handletextpad=0.3, labelspacing=0.3, borderaxespad=0.3)
    if not drawn:
        raise SystemExit(f"no spectral files for m = {m:g} in {data_dir}")
    axes[0].set_ylabel(r"density of states $\rho$")
    axes[0].set_ylim(0.0, 1.05)
    axes[0].text(0.05, 0.50, "open symbols:\nbelow one\nlevel spacing", transform=axes[0].transAxes, ha="left", va="top", fontsize=7,
                 color=P.GREY, linespacing=1.3)
    return fig


if __name__ == "__main__":
    data_dir, out = P.standard_args(__doc__, "dos_zero_energy")
    P.save(draw(data_dir), out)
