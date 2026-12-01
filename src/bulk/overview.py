"""Plot the transport, bulk marker, and SCBA data in the manuscript overview."""
import csv
from pathlib import Path
from statistics import mean, stdev

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


ROOT = Path(__file__).resolve().parents[2]
KINDS = ("sigma0", "sigmaz", "sigmax")


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def make_figure():
    transport = read_csv(ROOT / "data/trackB/B_summary.csv")
    markers = read_csv(ROOT / "data/bulk/marker_samples.csv")
    grid = read_csv(ROOT / "data/trackB/B_review_scba_grid.csv")
    inversion = float(next(row for row in grid if row["nk"] == "800")["w_mass"])
    plt.style.use(ROOT / "src" / "trackB" / "t04_transport.mplstyle")
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "stix"})
    fig, axes = plt.subplots(1, 3, figsize=(7, 2.45), sharey=True)
    fig.subplots_adjust(left=0.096, right=0.985, top=0.865, bottom=0.33, wspace=0.18)
    titles = (r"(a)  Scalar, $D=\sigma_0$", r"(b)  Mass, $D=\sigma_z$",
              r"(c)  Orbital mixing, $D=\sigma_x$")
    g_color, c_color = "#1d5c88", "#ad5424"
    for ax, kind, title in zip(axes, KINDS, titles):
        g = sorted((row for row in transport
                    if row["kind"] == kind and int(row["width"]) == 80
                    and int(row["length"]) == 240 and row["periodic_y"] == "False"
                    and float(row["energy"]) == 0 and float(row["mass"]) == 2.2
                    and (row["suite"] == "main" or
                         (row["suite"] == "size" and float(row["strength"]) == 8.5))),
                   key=lambda row: float(row["strength"]))
        c = {}
        for row in markers:
            w = float(row["W"])
            if (int(row["L"]) == 24 and float(row["m"]) == 2.2
                    and (w == 0 or row["channel"] == kind)):
                c.setdefault(w, []).append(float(row["mean"]))
        if (not g or sorted(c) != [0, 2, 3, 4, 5, 6, 8.5]
                or any(len(values) != 8 for w, values in c.items() if w)):
            raise ValueError(f"Incomplete disorder ensembles for {kind}.")
        ax.set_title(title, loc="left", fontsize=9.3, pad=4)
        ax.axhline(1, color="#c9c9c9", linewidth=0.7, zorder=0)
        if kind in ("sigma0", "sigmaz"):
            ax.axvline(inversion, color="0.4", lw=0.95, ls="--", zorder=0)
        ax.errorbar([float(row["strength"]) for row in g], [float(row["mean"]) for row in g],
                    yerr=[float(row["sem"]) for row in g], fmt="o-", color=g_color,
                    lw=1.0, ms=2.35, capsize=1.2, capthick=0.7, zorder=2)
        widths = sorted(c)
        ax.errorbar(widths, [-mean(c[w]) for w in widths],
                    yerr=[stdev(c[w]) / len(c[w])**0.5 if w else 0.0 for w in widths],
                    fmt="D", color=c_color,
                    mfc="white", mew=0.9, ms=3.7, elinewidth=1.0, capsize=2.4, zorder=3)
        ax.set(xlim=(-0.25, 8.8), xticks=(0, 2, 4, 6, 8), ylim=(-0.07, 1.10),
               yticks=(0, 0.25, 0.5, 0.75, 1), xlabel=r"Disorder width $W$")
    axes[0].set_ylabel(r"$\langle g\rangle$, $-\langle\bar{c}\rangle$")
    legend = [Line2D([], [], color=g_color, marker="o", ms=3, lw=1.0,
                     label=r"Strip $\langle g\rangle$ ($80\times240$)"),
              Line2D([], [], color=c_color, marker="D", ms=4, mfc="white", ls="none",
                     label=r"Bulk $-\langle\bar{c}\rangle$ ($24\times24$)"),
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
