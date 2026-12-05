#!/usr/bin/env python3
"""Literature benchmark: bulk-averaged Chern marker for m = -1 with s0 disorder.

(a) Curves for different sizes cross near the published transition W_c = 6.01 +- 0.02
    (arXiv:2606.03426, same model and the same definition of W).
(b) The same data against the scaling variable (W - W_c) L^(1/nu), with W_c from the
    one-parameter scaling fit of tc.analysis.benchmark_fit (nu fixed, cubic scaling function,
    points with 5 <= W <= 7); open symbols lie outside the fitted window.
Reads data/C/C_marker_s0_m-1_E0_L<L>.npz. The fit is a weighted least-squares fit of the
plotted means; nothing is recomputed from Hamiltonians.

    python figs/C/marker_benchmark.py       # -> figs/C/marker_benchmark.pdf
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "trackC"))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from tc import analysis, collecting, plotting as P  # noqa: E402

M = -1.0
WC_REF, WC_ERR = analysis.WC_PUBLISHED


def draw(data_dir=P.DATA_C, m=M):
    P.use_style()
    fams = P.find(data_dir, "marker", "s0", m)
    if not fams:
        raise SystemExit(f"no benchmark files (s0, m = {m:g}) in {data_dir}")
    fit = analysis.benchmark_fit(data_dir)
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(P.COLUMN, 4.5), layout="constrained")
    fig.get_layout_engine().set(h_pad=0.03, hspace=0.02)
    shades = P.size_shades("s0", fams.keys(), lightest=0.65)

    # (a) raw curves
    ax.axvspan(WC_REF - WC_ERR, WC_REF + WC_ERR, color=P.GREY, alpha=0.35, lw=0, zorder=0)
    used = []
    for L, (params, arr) in fams.items():
        mean, sem = collecting.mean_sem(arr["cbar"])
        P.errorbar(ax, arr["W"], mean, sem, "s0", color=shades[L], label=f"$L={L}$")
        used.append((params, arr))
    ax.set_xlabel(r"disorder strength $W$")
    ax.set_ylabel(r"bulk marker $\bar c$")
    ax.set_ylim(-0.05, 1.19)
    ax.set_yticks(np.arange(0.0, 1.01, 0.2))
    ax.margins(x=0.05)
    ax.legend(loc="lower left", title=rf"$m={m:g}$, $D=${P.LABELS['s0']}", alignment="left",
              handletextpad=0.5, labelspacing=0.3)
    ax.text(WC_REF + 0.12, 1.13, rf"published $W_c={P.value_err(WC_REF, WC_ERR)}$", fontsize=7, color=P.GREY, va="top", ha="left")
    y_fit = 0.86
    ax.errorbar([fit["wc"]], [y_fit], xerr=[fit["sd"]], color=P.COLORS["s0"], marker="D", markersize=2.6, lw=0,
                elinewidth=0.9, capsize=1.8, capthick=0.9)
    ax.text(fit["wc"] + fit["sd"] + 0.1, y_fit, rf"scaling fit: $W_c={P.value_err(fit['wc'], fit['sd'])}$", fontsize=7,
            color=P.COLORS["s0"], va="center", ha="left")
    counts = {L: int(arr["nsamp"].min()) for L, (params, arr) in fams.items()}
    common = max(set(counts.values()), key=list(counts.values()).count)
    note = f"{common} samples per point"
    odd = [f"$L={L}$: {n}" for L, n in counts.items() if n != common]
    if odd:
        note += "\n(" + ", ".join(odd) + ")"
    ax.text(0.965, 0.60, note, transform=ax.transAxes, ha="right", va="center", fontsize=7, color=P.GREY, linespacing=1.3)
    P.panel_label(ax, "(a)", loc="upper left")

    # (b) scaling collapse
    wlo, whi = fit["window"]
    for L, (params, arr) in fams.items():
        mean, sem = collecting.mean_sem(arr["cbar"])
        x = (arr["W"] - fit["wc"]) * L ** (1.0 / fit["nu"])
        inside = (arr["W"] >= wlo - 1e-9) & (arr["W"] <= whi + 1e-9) & (L in fit["sizes"])
        P.errorbar(ax2, x[inside], mean[inside], sem[inside], "s0", color=shades[L], linewidth=0, label=f"$L={L}$")
        P.errorbar(ax2, x[~inside], mean[~inside], sem[~inside], "s0", color=shades[L], linewidth=0, markerfacecolor="white")
    xs = np.linspace((wlo - fit["wc"]) * max(fams) ** (1.0 / fit["nu"]), (whi - fit["wc"]) * max(fams) ** (1.0 / fit["nu"]), 200)
    ax2.plot(xs, np.polynomial.polynomial.polyval(xs, fit["coef"]), color="k", lw=0.8, marker="none", zorder=5)
    ax2.set_xlabel(r"scaling variable $(W-W_c)\,L^{1/\nu}$")
    ax2.set_ylabel(r"bulk marker $\bar c$")
    ax2.set_ylim(-0.05, 1.08)
    ax2.margins(x=0.04)
    ax2.text(0.965, 0.95, rf"$\nu={fit['nu']:g}$ (fixed)" + "\n" + rf"$\chi^2/\mathrm{{dof}}={fit['chi2']:.1f}/{fit['dof']}$" + "\n"
             + "open symbols: not fitted", transform=ax2.transAxes, ha="right", va="top", fontsize=7, color=P.GREY, linespacing=1.3)
    P.panel_label(ax2, "(b)", loc="lower left")
    return fig


if __name__ == "__main__":
    data_dir, out = P.standard_args(__doc__, "marker_benchmark")
    P.save(draw(data_dir), out)
