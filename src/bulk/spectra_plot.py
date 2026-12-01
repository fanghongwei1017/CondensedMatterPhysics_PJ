"""Summarize sample-to-sample fluctuations of the low-energy torus spectra."""
from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "bulk"
FIGURES = ROOT / "figs" / "bulk"
SIZES = (16, 24, 32)
WIDTHS = (0.005, 0.02, 0.05, 0.08)
EDGES = np.array([0, 0.005, 0.01, 0.02, 0.04, 0.06, 0.08])
COLORS = {"sigma0": "#245c90", "sigmaz": "#ac491c"}
CHANNEL_LABEL = {"sigma0": r"$\sigma_0$", "sigmaz": r"$\sigma_z$"}
MARKERS = {"sigma0": "o", "sigmaz": "s"}


def estimates(path, side):
    data = np.genfromtxt(path, names=True, delimiter=",")
    values = []
    for realization in np.unique(data["sample"]):
        rows = data[data["sample"] == realization]
        abs_e = np.abs(rows["energy"])
        counts = [(abs_e < halfwidth).sum()/(2*halfwidth*side**2) for halfwidth in WIDTHS]
        counts.extend(np.histogram(abs_e, bins=EDGES)[0]/(2*np.diff(EDGES)*side**2))
        closest = np.argmin(abs_e)
        values.append([*counts, rows["ipr"][closest], abs_e[closest]])
    array = np.array(values)
    names = [f"rho_{width:g}" for width in WIDTHS]
    names += [f"bin_{lo:g}_{hi:g}" for lo, hi in zip(EDGES[:-1], EDGES[1:])]
    names += ["nearest_ipr", "nearest_abs_E"]
    return dict(zip(names, zip(array.mean(axis=0), array.std(axis=0, ddof=1)/np.sqrt(len(array))))), len(array)


def main():
    stats = {}
    with (DATA / "spectra_summary.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["L", "W", "D", "observable", "mean", "sem", "samples"])
        for width in (4, 5, 8.5):
            for channel in COLORS:
                for side in SIZES:
                    path = DATA / f"spectra_L{side}_W{width:g}_{channel}.csv"
                    properties, count = estimates(path, side)
                    for name, (mean, sem) in properties.items():
                        stats[width,channel,side,name] = (mean,sem)
                        writer.writerow([side, width, channel, name, mean, sem, count])

    plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix",
                         "font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                         "xtick.direction": "in", "ytick.direction": "in", "pdf.fonttype": 42})
    fig, axes = plt.subplots(2, 2, figsize=(6.8,4.9), layout="constrained")
    ax = axes[0,0]
    for width, linestyle in ((4, "--"), (5, "-")):
        for channel, color in COLORS.items():
            mean, sem = np.array([stats[width,channel,L,"rho_0.02"] for L in SIZES]).T
            ax.errorbar(SIZES, mean, yerr=sem, marker=MARKERS[channel], color=color,
                        ms=4, lw=1.1, linestyle=linestyle, capsize=2)
    ax.set(xlabel=r"$L$", ylabel=r"$\rho_{0.02}(0)$", xticks=SIZES, ylim=(-0.008,0.16))
    ax.legend([Line2D([0],[0],c="0.3",ls="--"),Line2D([0],[0],c="0.3",ls="-")],
              ["$W=4$","$W=5$"], frameon=False, loc="center right", fontsize=9)

    ax = axes[0,1]
    centers = (EDGES[:-1] + EDGES[1:])/2
    for channel,color in COLORS.items():
        mean, sem = np.array([stats[8.5,channel,32,f"bin_{lo:g}_{hi:g}"]
                              for lo,hi in zip(EDGES[:-1],EDGES[1:])]).T
        ax.errorbar(centers, mean, xerr=np.diff(EDGES)/2, yerr=sem, marker=MARKERS[channel],
                    c=color, ms=4, lw=0.9, ls="none", capsize=2, label=CHANNEL_LABEL[channel])
    ax.set(xlabel=r"$|E|$", ylabel=r"$\rho_{\rm sym}(|E|)$", ylim=(0.12,0.67),
           xticks=[0,0.02,0.04,0.06,0.08])
    ax.legend(frameon=False, loc="upper right", fontsize=9, ncol=2, columnspacing=0.8)
    for width, ax in zip((5,8.5), axes[1]):
        for channel,color in COLORS.items():
            mean,sem = np.array([stats[width,channel,L,"nearest_ipr"] for L in SIZES]).T
            ax.errorbar(SIZES, mean, yerr=sem, c=color, marker=MARKERS[channel], ms=4,
                        ls="-", lw=1, capsize=2)
        ax.set(xlabel=r"$L$", ylabel=r"$\langle P_2\rangle$", xticks=SIZES, ylim=(0,None))
    labels = ["(a)", "(b)  $W=8.5$, $L=32$", "(c)  $W=5$", "(d)  $W=8.5$"]
    for ax, label in zip(axes.ravel(), labels):
        ax.set_title(label, loc="left", fontsize=10)
        ax.tick_params(labelsize=9)
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES/"spectra_torus.pdf", bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)


if __name__ == "__main__":
    main()
