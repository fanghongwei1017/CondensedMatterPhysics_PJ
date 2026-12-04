#!/usr/bin/env python3
"""Density of states close to E_F = 0 for s0 and sz disorder, m = 2.2, periodic samples (largest size).

rho(E) per state, from the levels closest to E_F of every sample, against |E| on a logarithmic
axis. A density that keeps rising towards E = 0 on this axis is the logarithmic enhancement
expected for a class-D (sz) metal; class A (s0) has no such structure at E = 0.
Reads data/C/C_spec_<kind>_m2.2_E0_L<L>pbc.npz; computes nothing new.

    python figs/C/dos_zero_energy.py        # -> figs/C/dos_zero_energy.pdf
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "trackC"))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from tc import plotting as P, spectral  # noqa: E402

M = 2.2
W_LIST = (7.0, 9.0, 12.0)
NBINS = 8


def draw(data_dir=P.DATA_C, m=M, w_list=W_LIST):
    P.use_style()
    fig, axes = plt.subplots(1, 2, figsize=(P.COLUMN, 2.2), sharey=True, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.02, wspace=0.0)
    used, drawn = [], 0
    for ax, kind, tag in zip(axes, ("s0", "sz"), ("(a)", "(b)")):
        fams = P.find(data_dir, "spec", kind, m, pbc=True)
        if not fams:
            continue
        L, (params, arr) = max(fams.items())
        ws = [w for w in w_list if np.any(np.isclose(arr["W"], w))]
        shades = dict(zip(ws, [P.shade(P.COLORS[kind], t) for t in np.linspace(0.55, 0.0, max(len(ws), 1))]))
        for w in ws:
            iW = int(np.argmin(np.abs(arr["W"] - w)))
            ev = arr["evals"][iW]
            ev = ev[np.isfinite(ev).all(axis=1)]
            if ev.shape[0] < 2:
                continue
            centres, rho, err, e_cut = spectral.dos_near_fermi(ev, n_states=2 * L * L, nbins=NBINS)
            lower = np.minimum(err, rho)  # the density cannot be negative
            P.errorbar(ax, centres, rho, np.vstack([lower, err]), kind, color=shades[w], label=f"$W={w:g}$")
            drawn += 1
        used.append((params, arr))
        ax.set_xscale("log")
        ax.margins(x=0.07)
        ax.set_xlabel(r"$|E|$")
        ax.set_title(f"{tag} $D=${P.LABELS[kind]}, $L={L}$", pad=3)
        ax.legend(loc="best", handletextpad=0.5, labelspacing=0.3)
    if not drawn:
        raise SystemExit(f"no spectral files for m = {m:g} in {data_dir}")
    axes[0].set_ylabel(r"density of states $\rho(E)$")
    top = axes[0].get_ylim()[1]
    axes[0].set_ylim(-0.03 * top, top)
    return fig


if __name__ == "__main__":
    data_dir, out = P.standard_args(__doc__, "dos_zero_energy")
    P.save(draw(data_dir), out)
