"""Generate unified PRB-formatted Track B figures using team notation G (e^2/h)."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
FIG_DIR = ROOT / "figs" / "trackB"
sys.path.insert(0, str(ROOT))

from src.trackB.plot_results import (
    ADDITIONS,
    COLORS,
    DATA_DIR,
    KINDS,
    LABELS,
    MARKERS,
    ORIGINAL_SUITES,
    SPECTRUM,
    line,
    mean_curve,
    read_ensembles,
    typical_curve,
)


def setup_style() -> None:
    plt.style.use(Path(__file__).with_name("t04_transport.mplstyle"))
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "stix",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.labelsize": 9.0,
            "axes.titlesize": 9.0,
            "legend.fontsize": 7.3,
        }
    )


def save_both(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{stem}.pdf")
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=240)
    plt.close(fig)


def read_csv_rows(name: str) -> list[dict]:
    with (DATA_DIR / name).open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def build_fig1_merge_template(rows: list[dict]) -> None:
    """Three-column master merge figure template (sigma_0, sigma_z, sigma_x) with B data plotted."""
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.35), sharey=True, layout="constrained")
    titles = [
        r"(a)  $D=\sigma_0$ ($[D,\sigma_z]=0$, Class A)",
        r"(b)  $D=\sigma_z$ ($[D,\sigma_z]=0$, Class D)",
        r"(c)  $D=\sigma_x$ ($\{D,\sigma_z\}=0$, Class A)",
    ]
    for ax, kind, title in zip(axes, ("sigma0", "sigmaz", "sigmax"), titles):
        ax.set_title(title, loc="left", fontsize=8.3, pad=3)
        ax.axhline(1.0, ls=":", color="0.6", lw=0.8)
        if kind in ("sigma0", "sigmaz"):
            ax.axvline(2.497, ls="--", color="#555555", lw=0.95)
        ens, w = line(rows, "main", "strength", width=80, kind=kind)
        mean_curve(
            ax,
            ens,
            w,
            color=COLORS[kind],
            marker="o" if kind == "sigma0" else ("s" if kind == "sigmaz" else "^"),
            label=r"$\langle G\rangle$, $80\times 240$ (Track B)",
        )
        ax.set(xlabel="Disorder width $W$", xlim=(-0.15, 8.15), ylim=(-0.05, 1.08))
    axes[0].set_ylabel(r"$\langle G\rangle\ (e^2/h)$  /  $|\bar{c}|$")
    # Put shared legend in panel (c) where y > 0.15 is completely empty
    axes[2].plot([], [], ls="--", color="#555555", lw=0.95, label=r"Born $\bar{m}=2$ (Track A)")
    axes[2].plot([], [], ls="-.", color="#222222", lw=1.0, marker="d", mfc="white", ms=3.2, label=r"$|\bar{c}|$ slot (Track C)")
    axes[2].legend(loc="center", bbox_to_anchor=(0.50, 0.56), fontsize=6.9)
    save_both(fig, "prb_fig1_merge_B")


def build_weak_disorder_fig(rows: list[dict], add_rows: list[dict]) -> None:
    """Section III.B main 2x2 figure: 4-channel G(W), size/std convergence, m=1.8 + sigma_x, orbital D_A."""
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.65), layout="constrained")

    # (a) Four Pauli channels at M=80, L=240, m=2.2, E_F=0
    ax = axes[0, 0]
    ax.set_title(r"(a)  Four Pauli channels ($m=2.2,\ M=80,\ L=240$)", loc="left", pad=3)
    ax.axhline(1.0, ls=":", color="0.6", lw=0.8)
    ax.axvline(2.497, ls="--", color="0.45", lw=0.9)
    for kind, mk in zip(KINDS, MARKERS):
        ens, w = line(rows, "main", "strength", width=80, kind=kind)
        mean_curve(ax, ens, w, color=COLORS[kind], marker=mk, label=LABELS[kind])
    ax.set(xlabel="Disorder width $W$", ylabel=r"$\langle G\rangle\ (e^2/h)$", xlim=(-0.15, 8.15), ylim=(-0.05, 1.08))
    ax.legend(ncol=2, loc="upper left")

    # (b) Finite-size convergence (M=40, 60, 80) for sigma_0 + fluctuation std(G) on twin axis
    ax = axes[0, 1]
    ax.set_title(r"(b)  Size convergence & $\mathrm{std}(G)$ ($D=\sigma_0,\ L=3M$)", loc="left", pad=3)
    ax.axhline(1.0, ls=":", color="0.6", lw=0.8)
    shades = ("#7aa6c2", "#3478a8", "#0d3f66")
    for width, col, mk in zip((40, 60, 80), shades, ("^", "s", "o")):
        ens, w = line(rows, "main", "strength", width=width, kind="sigma0")
        mean_curve(ax, ens, w, color=col, marker=mk, label=f"$M={width}$")
    ens80, w80 = line(rows, "main", "strength", width=80, kind="sigma0")
    ax.plot(w80, [r["sd"] for r in ens80], ls="--", lw=1.05, color="#b22222", label=r"$\mathrm{std}(G)$ ($M=80$)")
    ax.set(xlabel="Disorder width $W$", ylabel=r"$\langle G\rangle,\ \mathrm{std}(G)\ (e^2/h)$", xlim=(1.8, 7.6), ylim=(-0.05, 1.08))
    ax.legend(loc="center", bbox_to_anchor=(0.45, 0.56), fontsize=6.9)

    # (c) Reverse prediction on topological side m=1.8
    ax = axes[1, 0]
    ax.set_title(r"(c)  Clean topological side ($m=1.8,\ E_F=0$)", loc="left", pad=3)
    ax.axhline(1.0, ls=":", color="0.6", lw=0.8)
    ax.axvline(2.497, ls="--", color="0.45", lw=0.9, label=r"$W_*=2.50$")
    for kind, mk in zip(("sigma0", "sigmaz"), ("o", "s")):
        ens, w = line(rows, "topological_side", "strength", kind=kind)
        mean_curve(ax, ens, w, color=COLORS[kind], marker=mk, label=f"{LABELS[kind]} ($M=40$)")
    # Merge dense refinement for sigmax M=40 and review_controls M=80
    ens_sx40, w_sx40 = line(rows, "topological_side", "strength", kind="sigmax")
    ens_sx_ref = [r for r in add_rows if r["suite"] == "refinement" and r["kind"] == "sigmax" and r["mass"] == 1.8]
    merged_40 = {r["strength"]: r for r in ens_sx40 + ens_sx_ref}
    w40_sorted = np.array(sorted(merged_40))
    mean_curve(ax, [merged_40[k] for k in w40_sorted], w40_sorted, color=COLORS["sigmax"], marker="^", label=r"$\sigma_x$ ($M=40$)")
    ctrl_rows = [
        r for r in read_csv_rows("B_review_summary.csv")
        if r["suite"] == "review_reverse" and r["kind"] == "sigmax" and int(r["width"]) == 80
    ]
    if ctrl_rows:
        ctrl_rows.sort(key=lambda r: float(r["strength"]))
        ax.errorbar(
            [float(r["strength"]) for r in ctrl_rows],
            [float(r["mean"]) for r in ctrl_rows],
            yerr=[float(r["sem"]) for r in ctrl_rows],
            ls="--",
            marker="v",
            mfc="white",
            ms=3.2,
            lw=1.05,
            capsize=1.6,
            color="#0b533b",
            label=r"$\sigma_x$ ($M=80$)",
        )
    ax.set(xlabel="Disorder width $W$", ylabel=r"$\langle G\rangle\ (e^2/h)$", xlim=(-0.15, 5.2), ylim=(-0.05, 1.08))
    ax.legend(loc="center right", fontsize=6.8)

    # (d) Orbital-selective disorder D_A = (sigma_0 + sigma_z)/2
    ax = axes[1, 1]
    ax.set_title(r"(d)  Orbital-selective $D_A=\mathrm{diag}(1,0)$ ($m=2.2$)", loc="left", pad=3)
    ax.axhline(1.0, ls=":", color="0.6", lw=0.8)
    for energy, mk, col, ls in ((0.0, "o", "#535b70", "--"), (-0.3, "s", "#218775", "-")):
        ens, w = line(rows, "orbital", "strength", energy=energy)
        # Filter to W >= 2.5 or show full range with proper ylim; at W <= 2, E_F=-0.3 is in clean valence band
        sub_mask = w >= 2.0
        mean_curve(ax, [e for e, m in zip(ens, sub_mask) if m], w[sub_mask], color=col, marker=mk, linestyle=ls, label=f"$E_F={energy:g}$")
    ax.set(xlabel="Disorder width $W$", ylabel=r"$\langle G\rangle\ (e^2/h)$", xlim=(1.8, 8.15), ylim=(-0.05, 1.38))
    ax.legend(loc="upper right")

    save_both(fig, "prb_B_main_weak")


def build_edge_topology_fig(rows: list[dict]) -> None:
    """Section IV.B 2x2 figure: strip vs cylinder, bidirectional bond current, winding Q, L=1920 scaling."""
    topo = json.loads((DATA_DIR / "B_topology_proof.json").read_text(encoding="utf-8"))
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.65), layout="constrained")

    # (a) Paired open strip vs periodic cylinder at M=40, L=120
    ax = axes[0, 0]
    ax.set_title(r"(a)  Strip vs. cylinder ($M=40,\ L=120$)", loc="left", pad=3)
    ax.axhline(1.0, ls=":", color="0.6", lw=0.8)
    for kind, mk in zip(("sigma0", "sigmaz"), ("o", "s")):
        ens_o, w_o = line(rows, "main", "strength", width=40, kind=kind)
        ens_c, w_c = line(rows, "cylinder", "strength", width=40, kind=kind)
        mean_curve(ax, ens_o, w_o, color=COLORS[kind], marker=mk, linestyle="-", label=f"{LABELS[kind]} strip")
        mean_curve(
            ax, ens_c, w_c, color=COLORS[kind], marker=mk, mfc="white", linestyle="--", label=f"{LABELS[kind]} cyl."
        )
    ax.set(xlabel="Disorder width $W$", ylabel=r"$\langle G\rangle\ (e^2/h)$", xlim=(0.0, 8.1), ylim=(-0.05, 1.08))
    ax.legend(loc="center", bbox_to_anchor=(0.45, 0.50), fontsize=6.6, frameon=True, facecolor="white", framealpha=0.88, edgecolor="none")

    # (b) Bidirectional bond current profile at W=4, sigma_z
    ax = axes[0, 1]
    ax.set_title(r"(b)  Chiral edge selection ($W=4,\ D=\sigma_z$)", loc="left", pad=3)
    cur = topo["bidirectional_current"]
    ax.plot(range(len(cur["profile_left"])), cur["profile_left"], "o-", ms=2.6, lw=1.05, color=COLORS["sigmaz"], label="Left lead inj. ($+x$)")
    ax.plot(range(len(cur["profile_right"])), cur["profile_right"], "s-", ms=2.6, lw=1.05, color=COLORS["sigma0"], label="Right lead inj. ($-x$)")
    ax.axhline(0.0, ls=":", color="0.6", lw=0.8)
    ax.set(xlabel="Transverse row $y$", ylabel=r"Mean bond current $\bar{J}_x(y)$", xticks=(0, 10, 20, 30, 39))
    ax.legend(loc="upper center", fontsize=7.0)

    # (c) Reflection-matrix winding number <Q>(W) on M=L=32 and 16
    ax = axes[1, 0]
    ax.set_title(r"(c)  Scattering winding $\langle Q\rangle$ ($M=L$)", loc="left", pad=3)
    ax.axhline(-1.0, ls=":", color="0.6", lw=0.8)
    ax.axhline(-0.5, ls="-.", color="0.65", lw=0.75)
    for kind, mk, ls_16 in (("sigma0", "o", ":"), ("sigmaz", "s", "--")):
        for sz, ls_cur, mfc in ((16, ls_16, "white"), (32, "-", COLORS[kind])):
            w_rows = sorted(
                (r for r in topo["winding_scan"] if r["kind"] == kind and r["size"] == sz),
                key=lambda r: r["strength"],
            )
            ax.errorbar(
                [r["strength"] for r in w_rows],
                [r["mean_q"] for r in w_rows],
                yerr=[r["sem_q"] for r in w_rows],
                color=COLORS[kind],
                marker=mk,
                mfc=mfc,
                ls=ls_cur,
                lw=1.05,
                ms=3.2,
                capsize=1.5,
                label=f"{LABELS[kind]}, $M={sz}$",
            )
    ax.set(xlabel="Disorder width $W$", ylabel=r"Mean winding $\langle Q\rangle$", xlim=(2.18, 4.05), ylim=(-1.08, 0.08))
    ax.legend(ncol=2, loc="upper right", fontsize=6.7)

    # (d) Long-strip length scaling at fixed M=40, W=4 up to L=1920
    ax = axes[1, 1]
    ax.set_title(r"(d)  Long-strip scaling ($M=40,\ W=4$)", loc="left", pad=3)
    ax.axhline(1.0, ls=":", color="0.6", lw=0.8)
    for kind, mk in (("sigma0", "o"), ("sigmaz", "s")):
        l_rows = sorted(
            (r for r in topo["length_scaling"] if r["kind"] == kind and r["strength"] == 4),
            key=lambda r: r["length"],
        )
        lengths = [r["length"] for r in l_rows]
        typ = np.array([r["typical"] for r in l_rows])
        lse = np.array([r["log_sem"] for r in l_rows])
        yerr = [typ * (1.0 - np.exp(-lse)), typ * np.expm1(lse)]
        ax.errorbar(lengths, typ, yerr=yerr, color=COLORS[kind], marker=mk, ms=3.6, lw=1.2, capsize=2.0, label=LABELS[kind])
    ax.set(
        xscale="log",
        xlabel="Strip length $L$",
        ylabel=r"$G_{\mathrm{typ}}\ (e^2/h)$",
        xticks=(40, 120, 360, 960, 1920),
        xticklabels=("40", "120", "360", "960", "1920"),
        ylim=(0.45, 1.05),
    )
    ax.minorticks_off()
    ax.legend(loc="lower left")

    save_both(fig, "prb_B_edge_topology")


def build_strong_disorder_fig(rows: list[dict], add_rows: list[dict]) -> None:
    """Section V.A 2x2 figure: W=8.5 strip vs cyl, Class D growth W<=12, ultra-strong W>=13, E_F sensitivity."""
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.65), layout="constrained")
    widths = (20, 40, 60, 80)

    # (a) W=8.5 paired strip vs cylinder (Class A decay vs Class D bulk transmission)
    ax = axes[0, 0]
    ax.set_title(r"(a)  Class A vs. D at $W=8.5,\ E_F=0$", loc="left", pad=3)
    for kind, mk in (("sigma0", "o"), ("sigmaz", "s")):
        ens_strip, w_s = line(rows, "size", "width", kind=kind, strength=8.5)
        ens_cyl = sorted(
            (r for r in add_rows if r["suite"] == "bulk_size" and r["kind"] == kind and r["strength"] == 8.5),
            key=lambda r: r["width"],
        )
        typical_curve(ax, ens_strip, w_s, color=COLORS[kind], marker=mk, ls="-", label=f"{LABELS[kind]} strip")
        typical_curve(
            ax, ens_cyl, [r["width"] for r in ens_cyl], color=COLORS[kind], marker=mk, mfc="white", ls="--", label=f"{LABELS[kind]} cyl."
        )
    ax.set(xlabel="Transverse size $M$ ($L=3M$)", ylabel=r"$G_{\mathrm{typ}}\ (e^2/h)$", yscale="log", xticks=widths)
    ax.legend(ncol=2, loc="center right", fontsize=6.7)

    # (b) Random-mass sigma_z size scaling across 6 <= W <= 12
    ax = axes[0, 1]
    ax.set_title(r"(b)  Random mass, $6\leq W\leq 12$", loc="left", pad=3)
    for wv, mk, col in zip((6, 7, 8.5, 10, 12), MARKERS, SPECTRUM):
        ens, ws = line(rows, "size", "width", kind="sigmaz", strength=wv)
        typical_curve(ax, ens, ws, color=col, marker=mk, label=f"$W={wv:g}$")
    ax.set(xlabel="Transverse size $M$ ($L=3M$)", ylabel=r"$G_{\mathrm{typ}}\ (e^2/h)$", yscale="log", xticks=widths)
    ax.legend(ncol=2, loc="center left", bbox_to_anchor=(0.02, 0.42), fontsize=6.7)

    # (c) Random-mass sigma_z ultra-strong localization (11 <= W <= 15)
    ax = axes[1, 0]
    ax.set_title(r"(c)  Random mass, $11\leq W\leq 15$", loc="left", pad=3)
    for wv, mk, col in zip((11, 13, 14, 15), ("o", "s", "^", "D"), ("#218775", "#bc5627", "#963e86", "#535b70")):
        ens, ws = line(rows, "strong_tail", "width", strength=wv)
        typical_curve(ax, ens, ws, color=col, marker=mk, label=f"$W={wv:g}$")
    ax.set(xlabel="Transverse size $M$ ($L=3M$)", ylabel=r"$G_{\mathrm{typ}}\ (e^2/h)$", yscale="log", xticks=widths)
    ax.legend(ncol=2, loc="lower left", fontsize=6.9)

    # (d) Fermi-energy sensitivity on 60 x 180 strips
    ax = axes[1, 1]
    ax.set_title(r"(d)  $E_F$ sensitivity ($60\times 180$ strips)", loc="left", pad=3)
    for wv, ls_cur, mfc_mode in ((7.0, "--", "white"), (8.5, "-", "full")):
        for kind, mk in (("sigma0", "o"), ("sigmaz", "s")):
            ens, ef = line(rows, "energy", "energy", kind=kind, strength=wv)
            mfc = "white" if mfc_mode == "white" else COLORS[kind]
            typical_curve(
                ax, ens, np.arange(len(ef)), color=COLORS[kind], marker=mk, mfc=mfc, ls=ls_cur, label=f"{LABELS[kind]}, $W={wv:g}$"
            )
    ax.set(
        xlabel="Fermi energy $E_F$",
        ylabel=r"$G_{\mathrm{typ}}\ (e^2/h)$",
        yscale="log",
        xticks=range(5),
        xticklabels=("0", r"$10^{-4}$", r"$10^{-3}$", r"$10^{-2}$", "0.05"),
    )
    ax.legend(ncol=2, loc="center left", bbox_to_anchor=(0.02, 0.35), fontsize=6.6)

    save_both(fig, "prb_B_strong_scaling")


def build_appendix_benchmarks(rows: list[dict]) -> None:
    """Appendix B 1x3 figure: m=-1 IQH benchmark, even/odd cylinder k_y=pi quantization, Wang class-D benchmark."""
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.35), layout="constrained")

    # (a) m = -1 scalar disorder benchmark
    ax = axes[0]
    ax.set_title(r"(a)  $m=-1$, $\sigma_0$ benchmark", loc="left", fontsize=8.5, pad=3)
    for width, col, mk in zip((30, 50, 70), SPECTRUM, MARKERS):
        ens, w = line(rows, "reference", "strength", width=width)
        mean_curve(ax, ens, w, color=col, marker=mk, label=f"$M=L={width}$")
    ax.axvline(6.01, ls=":", color="#444444", lw=1.0, label=r"$W_c=6.01$")
    ax.set(xlabel="Disorder width $W$", ylabel=r"$\langle G\rangle\ (e^2/h)$", ylim=(0.0, 0.70))
    ax.legend(ncol=2, loc="upper center", fontsize=6.3)

    # (b) Even M=40 vs odd M=41 cylinder near W_* = 2.50
    ax = axes[1]
    ax.set_title(r"(b)  Even/odd cylinder ($m=2.2$)", loc="left", fontsize=8.5, pad=3)
    rev_cyl = [r for r in read_csv_rows("B_review_summary.csv") if r["suite"] == "review_cylinder"]
    for kind, col in (("sigma0", COLORS["sigma0"]), ("sigmaz", COLORS["sigmaz"])):
        for mw, ls_c, mk, mfc in ((40, "-", "o", col), (41, "--", "s", "white")):
            sub = sorted(
                (r for r in rev_cyl if r["kind"] == kind and int(r["width"]) == mw),
                key=lambda r: float(r["strength"]),
            )
            w_arr = np.array([float(r["strength"]) for r in sub])
            typ_arr = np.array([float(r["typical"]) for r in sub])
            ax.plot(w_arr, typ_arr, ls=ls_c, marker=mk, mfc=mfc, ms=2.8, lw=1.0, color=col, label=f"{LABELS[kind]}, $M={mw}$")
    ax.set(xlabel="Disorder width $W$", ylabel=r"$G_{\mathrm{typ}}\ (e^2/h)$", yscale="log", ylim=(1e-8, 2.0))
    ax.legend(ncol=2, loc="center", fontsize=6.4)

    # (c) Wang et al. (2021) thermal metal benchmark
    ax = axes[2]
    ax.set_title(r"(c)  Class-D $p+ip$ benchmark", loc="left", fontsize=8.5, pad=3)
    ens_tm, w_tm = line(rows, "wang", "width", mu_over_t=1, strength=10)
    mean_curve(ax, ens_tm, w_tm, color=SPECTRUM[0], marker="o", label=r"$\mu/t=1,\ W_{\mathrm{Wang}}=10$")
    ax.set(
        xlabel="Cylinder size $M=L$",
        ylabel=r"$\langle G_{\mathrm{th}}\rangle\ (\pi^2 k_B^2 T/6h)$",
        xticks=(16, 32, 48, 64),
        ylim=(1.12, 1.45),
    )
    ax.legend(loc="upper left", fontsize=6.8)

    save_both(fig, "prb_B_app_benchmarks")


def main() -> None:
    setup_style()
    rows, _ = read_ensembles(ORIGINAL_SUITES)
    add_rows, _ = read_ensembles(ADDITIONS)
    build_fig1_merge_template(rows)
    build_weak_disorder_fig(rows, add_rows)
    build_edge_topology_fig(rows)
    build_strong_disorder_fig(rows, add_rows)
    build_appendix_benchmarks(rows)
    print("Successfully built all 5 unified PRB Track B figure sets in figs/trackB/.")


if __name__ == "__main__":
    main()
