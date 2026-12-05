"""Plot the transport, bulk marker (Track C formal L=40, 50 samples), and SCBA data in the manuscript overview."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


ROOT = Path(__file__).resolve().parents[2]
KINDS = (
    ("sigma0", "s0", r"(a)  Scalar, $D=\sigma_0$"),
    ("sigmaz", "sz", r"(b)  Mass, $D=\sigma_z$"),
    ("sigmax", "sx", r"(c)  Orbital mixing, $D=\sigma_x$"),
)


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def load_trackc_marker(short_kind, size=40, w_max=8.5):
    path = ROOT / "data/C" / f"C_marker_{short_kind}_m2.2_E0_L{size}.npz"
    arr = np.load(path)
    W = np.asarray(arr["W"], dtype=float)
    cbar = np.asarray(arr["cbar"], dtype=float)
    mask = W <= w_max + 1e-9
    ws, means, sems = [], [], []
    for w, row in zip(W[mask], cbar[mask]):
        valid = row[~np.isnan(row)]
        if w == 0 and len(valid) == 1:
            ws.append(float(w))
            means.append(float(-valid[0]))
            sems.append(0.0)
        else:
            if len(valid) < 50:
                raise ValueError(f"Expected >=50 samples for {short_kind} at W={w}, got {len(valid)}")
            ws.append(float(w))
            means.append(float(-np.mean(valid)))
            sems.append(float(np.std(valid, ddof=1) / np.sqrt(len(valid))))
    return np.array(ws), np.array(means), np.array(sems)


def make_figure():
    transport = read_csv(ROOT / "data/trackB/B_summary.csv")
    grid = read_csv(ROOT / "data/trackB/B_review_scba_grid.csv")
    inversion = float(next(row for row in grid if row["nk"] == "800")["w_mass"])
    plt.style.use(ROOT / "src" / "trackB" / "t04_transport.mplstyle")
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "stix"})
    fig, axes = plt.subplots(1, 3, figsize=(7, 2.45), sharey=True)
    fig.subplots_adjust(left=0.096, right=0.985, top=0.865, bottom=0.33, wspace=0.18)
    g_color, c_color = "#1d5c88", "#ad5424"
    for ax, (kind, short_kind, title) in zip(axes, KINDS):
        g = sorted((row for row in transport
                    if row["kind"] == kind and int(row["width"]) == 80
                    and int(row["length"]) == 240 and row["periodic_y"] == "False"
                    and float(row["energy"]) == 0 and float(row["mass"]) == 2.2
                    and (row["suite"] == "main" or
                         (row["suite"] == "size" and float(row["strength"]) == 8.5))),
                   key=lambda row: float(row["strength"]))
        if not g:
            raise ValueError(f"Incomplete transport ensemble for {kind}.")
        widths, c_means, c_sems = load_trackc_marker(short_kind, size=40, w_max=8.5)
        ax.set_title(title, loc="left", fontsize=9.3, pad=4)
        ax.axhline(1, color="#c9c9c9", linewidth=0.7, zorder=0)
        if kind in ("sigma0", "sigmaz"):
            ax.axvline(inversion, color="0.4", lw=0.95, ls="--", zorder=0)
        ax.errorbar([float(row["strength"]) for row in g], [float(row["mean"]) for row in g],
                    yerr=[float(row["sem"]) for row in g], fmt="o-", color=g_color,
                    lw=1.0, ms=2.35, capsize=1.2, capthick=0.7, zorder=2)
        ax.errorbar(widths, c_means, yerr=c_sems,
                    fmt="D-", color=c_color, lw=0.85,
                    mfc="white", mew=0.85, ms=3.1, elinewidth=0.9, capsize=1.6, zorder=3)
        ax.set(xlim=(-0.25, 8.8), xticks=(0, 2, 4, 6, 8), ylim=(-0.07, 1.10),
               yticks=(0, 0.25, 0.5, 0.75, 1), xlabel=r"Disorder width $W$")
    axes[0].set_ylabel(r"$\langle g\rangle$, $-\langle\bar{c}\rangle$")
    legend = [Line2D([], [], color=g_color, marker="o", ms=3, lw=1.0,
                     label=r"Strip $\langle g\rangle$ ($80\times240$)"),
              Line2D([], [], color=c_color, marker="D", ms=3.5, mfc="white", lw=0.85,
                     label=r"Bulk $-\langle\bar{c}\rangle$ ($40\times40$)"),
              Line2D([], [], color="0.4", ls="--", lw=0.95,
                     label=r"SCBA mass inversion $W_*$")]
    fig.legend(handles=legend, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.01),
               columnspacing=2, handlelength=1.8, fontsize=8, frameon=False)
    target = ROOT / "figs/bulk/overview.pdf"
    target.parent.mkdir(exist_ok=True, parents=True)
    fig.savefig(target)
    plt.close(fig)


if __name__ == "__main__":
    make_figure()
