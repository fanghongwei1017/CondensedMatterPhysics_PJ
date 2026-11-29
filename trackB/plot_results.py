"""Aggregate B-module realizations and regenerate its PRB-size figures."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .run_sweeps import ADDITIONS, CORE, EXTRAS, plan

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "trackB"
FIG_DIR = ROOT / "figs" / "trackB"
KINDS = ("sigma0", "sigmaz", "sigmax", "sigmay")
COLORS = dict(zip(KINDS, ("#1766a8", "#c46113", "#19815e", "#8452a3")))
LABELS = dict(zip(KINDS, (r"$\sigma_0$", r"$\sigma_z$", r"$\sigma_x$", r"$\sigma_y$")))
MARKERS = ("o", "s", "^", "D", "v", "P")
SPECTRUM = ("#1766a8", "#218775", "#a77511", "#bc5627", "#963e86", "#535b70")
PRB_COLUMN = 3.375
ORIGINAL_SUITES = (*CORE, *EXTRAS, "wang")


def statistics(values: np.ndarray, logs: np.ndarray) -> dict:
    if not np.all(np.isfinite(values)) or np.any(values < 0) or np.any(np.isnan(logs)):
        raise ValueError("Found invalid conductances in a completed ensemble.")
    n = len(values)
    sd = 0.0 if np.all(values == values[0]) else values.std(ddof=1)
    finite_logs = np.isfinite(logs).all()
    log_mean = logs.mean()
    if finite_logs:
        log_sem = 0.0 if np.all(logs == logs[0]) else logs.std(ddof=1) / np.sqrt(n)
    else:
        log_sem = np.nan
    return dict(
        mean=values.mean(), sd=sd, sem=sd / np.sqrt(n), median=np.median(values),
        typical=np.exp(log_mean), log_mean=log_mean, log_sem=log_sem,
    )


def read_ensembles(suites: tuple[str, ...] = ORIGINAL_SUITES) -> tuple[list[dict], dict]:
    rows, samples = [], {}
    for path in sorted(DATA_DIR.glob("B_*.npz")):
        with np.load(path, allow_pickle=False) as dataset:
            if "done" not in dataset:  # A wave-intensity image uses a different schema.
                continue
            metadata = json.loads(str(dataset["metadata"]))
            suite = metadata["suite"]
            if suite not in suites:
                continue
            if not np.all(dataset["done"]):
                raise ValueError(f"Incomplete dataset: {path.name}")
            for index, point in enumerate(metadata["points"]):
                n = point["count"]
                if dataset["n"][index] != n or dataset["w"][index] != point["strength"]:
                    raise ValueError(f"Mismatched dataset metadata: {path.name}")
                values, logs = dataset["g"][index, :n], dataset["log_g"][index, :n]
                if not np.array_equal(values, np.exp(logs)) and not np.allclose(values, np.exp(logs), rtol=1e-14, atol=0):
                    raise ValueError(f"Mismatched g and log_g: {path.name}")
                row = dict(suite=suite, file=path.name, unit=metadata["unit"], **point, **statistics(values, logs))
                if suite in ADDITIONS:
                    row["sparse_fallbacks"] = int(dataset["sparse_fallbacks"][index])
                rows.append(row)
                key = (suite, point["kind"], point["width"], point["strength"], point["energy"])
                if suite in ("main", "cylinder", "energy"):
                    samples[key] = values
    return rows, samples


def line(rows: list[dict], suite: str, axis: str, **selection) -> tuple[list[dict], np.ndarray]:
    selected = sorted(
        (row for row in rows if row["suite"] == suite and all(row[k] == v for k, v in selection.items())),
        key=lambda row: row[axis],
    )
    if not selected:
        raise ValueError(f"No matching dataset for {suite}: {selection}")
    return selected, np.array([row[axis] for row in selected])


def mean_curve(ax, ensemble: list[dict], x, *, stat: str = "mean", **style):
    y = [row[stat] for row in ensemble]
    error = [row["sem"] for row in ensemble] if stat == "mean" else None
    return ax.errorbar(x, y, yerr=error, linewidth=1.1, markersize=2.6, capsize=1.6, **style)


def typical_curve(ax, ensemble: list[dict], x, **style):
    log_means = np.array([row["log_mean"] for row in ensemble])
    log_errors = np.array([row["log_sem"] for row in ensemble])
    y = np.exp(log_means)
    error = (y * (-np.expm1(-log_errors)), y * np.expm1(log_errors))
    return ax.errorbar(x, y, yerr=error, linewidth=1.1, markersize=3, capsize=2, **style)


def column(height: float, panels: int = 1, *, shared_y: bool = False):
    return plt.subplots(
        panels, 1, figsize=(PRB_COLUMN, height), sharex=(panels > 1), sharey=shared_y,
        layout="constrained", squeeze=False,
    )


def panel(ax, text: str) -> None:
    ax.set_title(text, loc="left", pad=3, fontsize=8.5)


def save(fig, name: str, *, preview: bool = False):
    fig.savefig(FIG_DIR / f"B-{name}.pdf")
    if preview:
        fig.savefig(FIG_DIR / f"B-{name}.png", dpi=235)
    plt.close(fig)


def reference_plot(rows):
    fig, axes = column(2.35)
    ax = axes.item()
    for width, color, marker in zip((30, 50, 70), SPECTRUM, MARKERS):
        ensemble, w = line(rows, "reference", "strength", width=width)
        mean_curve(ax, ensemble, w, marker=marker, color=color, label=f"$M=L={width}$")
    ax.axvline(6.01, linestyle=":", color="#555555", linewidth=1, label="Published $W_c$")
    ax.set(xlabel="Disorder width $W$", ylabel=r"$\langle g\rangle$", ylim=(0, 0.62))
    ax.legend(ncol=2, loc="upper left")
    save(fig, "reference")


def main_plot(rows, *, fluctuations: bool = False):
    fig, axes = column(4.8, 3, shared_y=True)
    for i, (width, ax) in enumerate(zip((40, 60, 80), axes.flat)):
        panel(ax, f"({chr(97 + i)})  $M={width}$, $L={3 * width}$")
        if not fluctuations:
            ax.axhline(1, linestyle=":", color="0.55", linewidth=0.9)
        for kind, marker in zip(KINDS, MARKERS):
            ensemble, w = line(rows, "main", "strength", width=width, kind=kind)
            mean_curve(ax, ensemble, w, stat="sd" if fluctuations else "mean",
                       color=COLORS[kind], label=LABELS[kind], marker=marker)
    axes[0, 0].legend(loc="upper left", ncol=2)
    axes[1, 0].set_ylabel(r"Standard deviation of $g$" if fluctuations else r"$\langle g\rangle$")
    axes[-1, 0].set(xlabel="Disorder width $W$", xlim=(-0.1, 8.1))
    save(fig, "fluctuations" if fluctuations else "main", preview=not fluctuations)


def boundary_plot(rows):
    fig, axes = column(3.55, 2, shared_y=True)
    for i, (kind, ax) in enumerate(zip(KINDS[:2], axes.flat)):
        panel(ax, f"({chr(97 + i)})  {LABELS[kind]} disorder")
        ax.axhline(1, linestyle=":", color="0.55", linewidth=0.9)
        for suite, label, marker, style in (("main", "Open strip", "o", "-"), ("cylinder", "Cylinder", "s", "--")):
            ensemble, w = line(rows, suite, "strength", width=40, kind=kind)
            color = COLORS[kind] if suite == "main" else "#444a55"
            mean_curve(ax, ensemble, w, label=label, color=color, marker=marker, linestyle=style)
        ax.set_ylabel(r"$\langle g\rangle$")
    axes[0, 0].legend(loc="upper left")
    axes[-1, 0].set(xlabel="Disorder width $W$", xlim=(-0.1, 8.1))
    save(fig, "boundary", preview=True)


def size_plot(rows):
    fig, axes = column(4.35, 2)
    for i, (kind, ax) in enumerate(zip(KINDS[:2], axes.flat)):
        panel(ax, f"({chr(97 + i)})  {LABELS[kind]} disorder")
        for w, marker, color in zip((6, 7, 8, 8.5, 10, 12), MARKERS, SPECTRUM):
            ensemble, widths = line(rows, "size", "width", kind=kind, strength=w)
            typical_curve(ax, ensemble, widths, label=f"{w:g}", color=color, marker=marker)
        ax.set(ylabel=r"$g_{\mathrm{typ}}$", yscale="log")
    axes[0, 0].legend(title="$W$", ncol=3, loc="lower left")
    axes[-1, 0].set(xlabel="Strip width $M$ at $L=3M$", xticks=(20, 40, 60, 80))
    save(fig, "size", preview=True)


def energy_plot(rows):
    fig, axes = column(4.7, 3, shared_y=True)
    for i, (w, ax) in enumerate(zip((6, 7, 8.5), axes.flat)):
        panel(ax, f"({chr(97 + i)})  $W={w:g}$")
        for kind, marker in zip(KINDS[:2], MARKERS):
            ensemble, energy = line(rows, "energy", "energy", kind=kind, strength=w)
            typical_curve(ax, ensemble, np.arange(len(energy)), label=LABELS[kind],
                          color=COLORS[kind], marker=marker)
        ax.set_yscale("log")
    axes[0, 0].legend(loc="lower left", ncol=2)
    axes[1, 0].set_ylabel(r"$g_{\mathrm{typ}}$")
    axes[-1, 0].set(xlabel="$E_F$ (sampled values)", xticks=range(5),
                    xticklabels=("0", r"$10^{-4}$", r"$10^{-3}$", r"$10^{-2}$", "0.05"))
    save(fig, "energy", preview=True)


def tail_plot(rows):
    fig, axes = column(2.6)
    ax = axes.item()
    for w, marker, color in zip((11, 13, 14, 15), MARKERS, SPECTRUM):
        ensemble, widths = line(rows, "strong_tail", "width", strength=w)
        typical_curve(ax, ensemble, widths, label=f"{w:g}", color=color, marker=marker)
    ax.set(xlabel="Strip width $M$ at $L=3M$", ylabel=r"$g_{\mathrm{typ}}$", yscale="log", xticks=(20, 40, 60, 80))
    ax.legend(title="$W$", loc="lower left", ncol=2)
    save(fig, "strong-tail")


def tuning_plot(rows):
    fig, axes = column(3.9, 2, shared_y=True)
    first, second = axes.flat
    panel(first, "(a)  Clean topological side, $m=1.8$")
    panel(second, "(b)  Disorder on orbital A, $m=2.2$")
    for ax in (first, second):
        ax.axhline(1, linestyle=":", color="0.55", linewidth=0.9)
        ax.set_ylabel(r"$\langle g\rangle$")
    for kind, marker in zip(KINDS[:3], MARKERS):
        ensemble, w = line(rows, "topological_side", "strength", kind=kind)
        mean_curve(first, ensemble, w, color=COLORS[kind], marker=marker, label=LABELS[kind])
    for energy, marker, color in zip((0, -0.3), MARKERS, SPECTRUM):
        ensemble, w = line(rows, "orbital", "strength", energy=energy)
        mean_curve(second, ensemble, w, color=color, marker=marker, label=f"$E_F={energy:g}$")
    first.legend(ncol=3, loc="lower left")
    second.legend(ncol=2, loc="upper left")
    second.set(xlabel="Disorder width $W$", xlim=(-0.1, 8.1))
    save(fig, "tuning", preview=True)


def map_plot(rows):
    fig, axes = column(4.15, 2)
    masses = np.array((1.8, 2, 2.2, 2.4, 2.6))
    edges = np.arange(1.7, 2.8, 0.2)
    for i, (kind, ax) in enumerate(zip(KINDS[:2], axes.flat)):
        panel(ax, f"({chr(97 + i)})  {LABELS[kind]} disorder")
        matrix = np.array([[r["mean"] for r in line(rows, "map", "strength", mass=m, kind=kind)[0]] for m in masses])
        image = ax.pcolormesh(np.arange(-0.5, 9), edges, matrix, vmin=0, vmax=1.05, cmap="viridis")
        ax.set(ylabel="$m$", yticks=masses)
    axes[-1, 0].set_xlabel("Disorder width $W$")
    fig.colorbar(image, ax=list(axes.flat), label=r"$\langle g\rangle$", extend="max", pad=0.025)
    save(fig, "map")


def wang_plot(rows):
    fig, axes = column(3.9, 2)
    first, second = axes.flat
    panel(first, "(a)  Published thermal-metal example")
    panel(second, r"(b)  Cut at $\mu/t=3$")
    ensemble, widths = line(rows, "wang", "width", mu_over_t=1, strength=10)
    mean_curve(first, ensemble, widths, color=SPECTRUM[0], marker="o", label=r"$\mu/t=1$, $W_{\rm paper}=10$")
    first.legend(loc="upper left")
    for w, marker, color in zip((6, 12, 24), MARKERS, SPECTRUM[1:]):
        ensemble, widths = line(rows, "wang", "width", mu_over_t=3, strength=w)
        mean_curve(second, ensemble, widths, color=color, marker=marker, label=f"{w:g}")
    second.legend(title=r"$W_{\rm paper}$", loc="lower left", ncol=3)
    first.set_ylabel(r"$\langle g_{\rm th}\rangle$")
    second.set(xlabel="Cylinder size $M=L$", ylabel=r"$\langle g_{\rm th}\rangle$", yscale="log", xticks=(16, 32, 48, 64))
    save(fig, "wang")


def write_summary(rows, samples):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with (DATA_DIR / "B_summary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    with (DATA_DIR / "B_paired_boundaries.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("D", "M", "L", "W", "N", "mean_open_minus_cylinder", "paired_sem"))
        for row in rows:
            if row["suite"] != "cylinder":
                continue
            kind, width, w, energy = (row[k] for k in ("kind", "width", "strength", "energy"))
            a, b = (samples[(suite, kind, width, w, energy)] for suite in ("main", "cylinder"))
            delta = a - b
            writer.writerow((kind, width, row["length"], w, len(delta), delta.mean(), delta.std(ddof=1) / np.sqrt(len(delta))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--additions-only", action="store_true",
        help="summarize the added ensembles without redrawing the original figures",
    )
    args = parser.parse_args()
    suites = ADDITIONS if args.additions_only else ORIGINAL_SUITES
    rows, samples = read_ensembles(suites)
    missing = set(suites) - {row["suite"] for row in rows}
    if missing:
        raise SystemExit(f"Missing B suites: {sorted(missing)}.")
    if args.additions_only:
        planned = plan()
        expected_count = sum(len(planned[suite]) for suite in suites)
        if len(rows) != expected_count:
            raise SystemExit(f"Expected {expected_count} added parameter points, found {len(rows)}.")
        with (DATA_DIR / "B_scan_additions.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        print(f"Saved statistics for {len(rows)} added parameter points.")
        return
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.style.use(Path(__file__).with_name("t04_transport.mplstyle"))
    write_summary(rows, samples)
    reference_plot(rows)
    main_plot(rows)
    main_plot(rows, fluctuations=True)
    boundary_plot(rows)
    size_plot(rows)
    energy_plot(rows)
    tail_plot(rows)
    tuning_plot(rows)
    map_plot(rows)
    wang_plot(rows)
    print(f"Saved 10 figure PDFs and statistics for {len(rows)} parameter points.")


if __name__ == "__main__":
    main()
