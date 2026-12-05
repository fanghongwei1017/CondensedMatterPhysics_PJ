#!/usr/bin/env python3
"""Localisation diagnostics of the states nearest E_F = 0 for s0 and sz disorder, m = 2.2, periodic samples.

(a) Mean level-spacing ratio <r> of the levels closest to E_F: 0.386 for localised states
    (Poisson), 0.600 for extended states without time-reversal symmetry (GUE). For sz the
    spectrum is symmetric about zero and only the positive levels are used.
(b) Effective exponent D2 of the typical inverse participation ratio, exp<ln IPR> ~ L^-D2,
    from the three sizes, using only states inside an energy window common to all sizes
    (tc.analysis.ipr_exponent). D2 = 0 for localised states; error bars are bootstrap errors.
Below W = 3.5 E_F lies in a gap and the nearest levels are band-edge states, so the axis starts there.
Reads data/C/C_spec_<kind>_m2.2_E0_L<L>pbc.npz; computes nothing new from Hamiltonians.

    python figs/C/spectral_strong.py        # -> figs/C/spectral_strong.pdf
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "trackC"))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from tc import analysis, plotting as P, spectral  # noqa: E402

M = 2.2
W_MIN = 3.5


def draw(data_dir=P.DATA_C, m=M):
    P.use_style()
    fam = {kind: P.find(data_dir, "spec", kind, m, pbc=True) for kind in ("s0", "sz")}
    if not fam["s0"] and not fam["sz"]:
        raise SystemExit(f"no spectral files for m = {m:g} in {data_dir}")
    fig, (ax_r, ax_d) = plt.subplots(2, 1, figsize=(P.COLUMN, 4.3), sharex=True, layout="constrained")
    fig.get_layout_engine().set(h_pad=0.02, hspace=0.0)
    used, w_hi = [], W_MIN
    for kind in ("s0", "sz"):
        if not fam[kind]:
            continue
        shades = P.size_shades(kind, fam[kind].keys())
        for L, (params, arr) in fam[kind].items():
            keep = arr["W"] >= W_MIN
            w_hi = max(w_hi, arr["W"][keep].max())
            r, r_err = analysis.ratio_stats(arr["evals"][keep], symmetric=(kind == "sz"))
            P.errorbar(ax_r, arr["W"][keep], r, r_err, kind, color=shades[L], label=f"{P.LABELS[kind]}, {L}")
            used.append((params, arr))
        rows = [row for row in analysis.ipr_exponent_table(fam[kind], kind) if row["W"] >= W_MIN]
        P.errorbar(ax_d, [row["W"] for row in rows], [row["D2"] for row in rows], [row["err"] for row in rows], kind,
                   label=P.LABELS[kind])
    for value, name, x, dx, dy, ha, va in ((spectral.R_GUE, "GUE", 1.0, -4, 2, "right", "bottom"),
                                           (spectral.R_POISSON, "Poisson", 0.0, 4, -2, "left", "top")):
        ax_r.axhline(value, color=P.GREY, lw=0.5, ls=(0, (1, 2)), zorder=0)
        ax_r.annotate(name, xy=(x, value), xycoords=("axes fraction", "data"), xytext=(dx, dy),
                      textcoords="offset points", ha=ha, va=va, fontsize=7, color=P.GREY)
    ax_r.set_ylabel(r"level-spacing ratio $\langle r\rangle$")
    ax_r.set_ylim(0.335, 0.735)
    ax_r.set_yticks([0.4, 0.5, 0.6])
    handles, labels = ax_r.get_legend_handles_labels()
    n = len(fam["s0"])  # one row per disorder type: the legend fills columns first
    order = [j for i in range(n) for j in (i, i + n) if j < len(handles)] if len(handles) == 2 * n else list(range(len(handles)))
    leg = ax_r.legend([handles[j] for j in order], [labels[j] for j in order], loc="upper center", ncol=max(n, 1),
                      columnspacing=0.9, handletextpad=0.4, labelspacing=0.3, handlelength=1.3,
                      title="disorder type, $L$", borderaxespad=0.5)
    leg.get_title().set_fontsize(7)
    ax_d.axhline(0.0, color=P.GREY, lw=0.5, ls=(0, (1, 2)), zorder=0)
    ax_d.set_ylabel(r"IPR exponent $D_2$")
    ax_d.set_ylim(-0.3, 1.95)
    ax_d.set_yticks([0.0, 0.5, 1.0, 1.5], ["0", "0.5", "1.0", "1.5"])
    ax_d.set_xlabel(r"disorder strength $W$")
    ax_d.set_xlim(W_MIN - 0.6, w_hi + 0.6)
    ax_d.set_xticks(np.arange(4, w_hi + 0.1, 2))
    ax_d.legend(loc="upper right", handletextpad=0.5, labelspacing=0.3)
    P.panel_label(ax_r, "(a)", loc="upper left")
    P.panel_label(ax_d, "(b)", loc="upper left")
    note = P.samples_note(used)
    ax_d.text(0.965, 0.60, (note + "\n" if note else "") + "$D_2=0$: localised states", transform=ax_d.transAxes, ha="right",
              va="top", fontsize=7, color=P.GREY, linespacing=1.3)
    return fig


if __name__ == "__main__":
    data_dir, out = P.standard_args(__doc__, "spectral_strong")
    P.save(draw(data_dir), out)
