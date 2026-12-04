#!/usr/bin/env python3
"""Localisation diagnostics of the states at E_F = 0 for s0 and sz disorder, m = 2.2, periodic samples.

(a) mean level-spacing ratio <r> of the levels closest to E_F: 0.386 for localised states
    (Poisson), 0.600 for extended states without time-reversal symmetry (GUE). For sz the
    spectrum is symmetric about zero and only the positive levels are used.
(b) typical inverse participation ratio exp<ln IPR>: independent of L for localised states,
    decreasing with L for extended ones.
Reads data/C/C_spec_<kind>_m2.2_E0_L<L>pbc.npz; computes nothing new.

    python figs/C/spectral_strong.py        # -> figs/C/spectral_strong.pdf
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "trackC"))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from tc import collecting, plotting as P, spectral  # noqa: E402

M = 2.2
W_MIN = 3.0  # below this E_F lies in a clean gap and the nearest levels are band-edge states


def ratio_stats(evals, symmetric):
    """<r> per W with its standard error over samples (ratios are averaged within a sample first)."""
    mean, sem = [], []
    for per_w in evals:
        r = [spectral.gap_ratios(e, symmetric=symmetric).mean() for e in per_w if np.isfinite(e).all()]
        r = np.array(r)
        mean.append(r.mean() if r.size else np.nan)
        sem.append(r.std(ddof=1) / np.sqrt(r.size) if r.size > 1 else np.nan)
    return np.array(mean), np.array(sem)


def ipr_stats(ipr):
    """Typical IPR exp<ln IPR> per W; error from the spread of the per-sample means of ln IPR."""
    done = np.isfinite(ipr).all(axis=2)                                  # (nW, samples)
    logs = np.where(done, np.log(np.where(done[..., None], ipr, 1.0)).mean(axis=2), np.nan)
    mean, sem = collecting.mean_sem(logs)
    return np.exp(mean), np.exp(mean) * sem


def draw(data_dir=P.DATA_C, m=M):
    P.use_style()
    fam = {kind: P.find(data_dir, "spec", kind, m, pbc=True) for kind in ("s0", "sz")}
    if not fam["s0"] and not fam["sz"]:
        raise SystemExit(f"no spectral files for m = {m:g} in {data_dir}")
    fig, (ax_r, ax_i) = plt.subplots(2, 1, figsize=(P.COLUMN, 4.1), sharex=True, layout="constrained")
    fig.get_layout_engine().set(h_pad=0.02, hspace=0.0)
    used, w_hi = [], W_MIN
    for kind in ("s0", "sz"):
        shades = P.size_shades(kind, fam[kind].keys())
        for L, (params, arr) in fam[kind].items():
            keep = arr["W"] >= W_MIN
            W = arr["W"][keep]
            w_hi = max(w_hi, W.max())
            label = f"{P.LABELS[kind]}, $L={L}$"
            r, r_err = ratio_stats(arr["evals"][keep], symmetric=(kind == "sz"))
            P.errorbar(ax_r, W, r, r_err, kind, color=shades[L], label=label)
            t, t_err = ipr_stats(arr["ipr"][keep])
            P.errorbar(ax_i, W, t, t_err, kind, color=shades[L], label=label)
            used.append((params, arr))
    for value, name, dy, va in ((spectral.R_GUE, "GUE", 2, "bottom"), (spectral.R_POISSON, "Poisson", -2, "top")):
        ax_r.axhline(value, color=P.GREY, lw=0.5, ls=(0, (1, 2)), zorder=0)
        ax_r.annotate(name, xy=(1.0, value), xycoords=("axes fraction", "data"), xytext=(-4, dy),
                      textcoords="offset points", ha="right", va=va, fontsize=7, color=P.GREY)
    ax_r.set_ylabel(r"level-spacing ratio $\langle r\rangle$")
    ax_r.set_ylim(0.33, 0.66)
    ax_i.set_yscale("log")
    ax_i.set_ylabel(r"typical IPR")
    ax_i.set_xlabel(r"disorder strength $W$")
    ax_i.set_xlim(W_MIN - 0.5, w_hi + 0.16 * (w_hi - W_MIN))  # room for the GUE / Poisson labels
    P.panel_label(ax_r, "(a)", loc="upper left")
    P.panel_label(ax_i, "(b)", loc="upper left")
    ax_i.legend(loc="lower right", ncol=2, columnspacing=1.0, handletextpad=0.5, labelspacing=0.3)
    note = P.samples_note(used)
    if note:
        ax_r.text(0.035, 0.05, note, transform=ax_r.transAxes, ha="left", va="bottom", fontsize=7, color=P.GREY)
    return fig


if __name__ == "__main__":
    data_dir, out = P.standard_args(__doc__, "spectral_strong")
    P.save(draw(data_dir), out)
