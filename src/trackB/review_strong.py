"""Reanalyze strong-disorder transport from archived realization arrays.

Run at the project root with python -m src.trackB.review_strong.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator, NullLocator

from .plot_results import COLORS, DATA_DIR, LABELS, mean_curve, panel, save, statistics, typical_curve

WIDTHS = (20, 40, 60, 80)
SIZE_STRENGTHS = (6, 7, 8, 8.5, 10, 12)
TAIL_STRENGTHS = (11, 13, 14, 15)
ENERGIES = (0, 1e-4, 1e-3, 1e-2, 0.05)
ENERGY_STRENGTHS = (6, 7, 8.5)
N_BOOT = 8192
SEED = 70215
STRENGTH_COLORS = (
    "#354059", "#1766a8", "#078488", "#19815e", "#a56812", "#c44e52",
    "#884596", "#604b2d", "#a54956", "#674784",
)
STRENGTH_MARKS = ("o", "s", "^", "D", "v", "P", "X", "o", "s", "^")


def ensembles(suite, width, kind, *, periodic=False, energy=0):
    boundary = "pbc" if periodic else "open"
    path = DATA_DIR / f"B_{suite}_g_{kind}_m2.2_E{energy:g}_M{width}_L{3 * width}_{boundary}.npz"
    with np.load(path, allow_pickle=False) as dataset:
        metadata = json.loads(str(dataset["metadata"]))
        if metadata["suite"] != suite or not dataset["done"].all():
            raise ValueError(f"Unexpected suite or incomplete sweep: {path.name}")
        rows = {}
        for i, point in enumerate(metadata["points"]):
            n = int(dataset["n"][i])
            w = float(dataset["w"][i])
            actual = tuple(point[key] for key in
                           ("width", "length", "mass", "kind", "periodic_y", "energy", "count", "strength"))
            if actual != (width, 3 * width, 2.2, kind, periodic, energy, n, w):
                raise ValueError(f"Unexpected point metadata: {path.name}, row {i}")
            g = dataset["g"][i, :n]
            logs = dataset["log_g"][i, :n]
            if not np.isfinite(logs).all() or not np.allclose(g, np.exp(logs), rtol=1e-14, atol=0):
                raise ValueError(f"Inconsistent g and log(g): {path.name}, row {i}")
            rows[w] = dict(
                **point, suite=suite, file=path.name, seed=metadata["seed"],
                realization=dataset["realization"][:n], g=g, logs=logs,
            )
    return rows


def summarize(row, rng):
    g, logs = row["g"], row["logs"]
    values = {k: v for k, v in row.items() if k not in ("g", "logs", "realization", "seed")}
    values.update(statistics(g, logs))
    values["max_g"] = g.max()
    values["log_variance"] = logs.var(ddof=1)
    indices = rng.integers(0, len(logs), (N_BOOT, len(logs)))
    values["log_variance_boot_sem"] = logs[indices].var(axis=1, ddof=1).std(ddof=1)
    return values


def shared_indices(rows):
    baseline = rows[0]
    if any(row["seed"] != baseline["seed"] or row["kind"] != baseline["kind"]
           or row["strength"] != baseline["strength"]
           or not np.array_equal(row["realization"], baseline["realization"]) for row in rows):
        raise ValueError("Expected realizations with shared disorder-stream indices.")


def mean_log_size_fit(rows, rng):
    values = np.stack([row["g"] for row in rows])
    y = values.mean(axis=1)
    se = values.std(axis=1, ddof=1) / np.sqrt(values.shape[1])
    x = np.log(np.array([row["width"] for row in rows]) / 40)
    design = np.column_stack((np.ones_like(x), x))
    weighted_transpose = design.T / se**2
    covariance = np.linalg.inv(weighted_transpose @ design)
    coeff = covariance @ weighted_transpose
    intercept, slope = coeff @ y
    shared_indices(rows)
    indices = rng.integers(0, values.shape[1], (N_BOOT, values.shape[1]))
    slopes = coeff[1] @ values[:, indices].mean(axis=2)
    lo, hi = np.quantile(slopes, [0.025, 0.975])
    return dict(
        kind=rows[0]["kind"], strength=rows[0]["strength"], periodic_y=rows[0]["periodic_y"],
        min_width=rows[0]["width"], max_width=rows[-1]["width"], sizes=len(rows),
        count_per_size=values.shape[1], intercept_at_M40=intercept, slope=slope,
        slope_sem=np.sqrt(covariance[1, 1]), slope_boot_sem=slopes.std(ddof=1),
        slope_boot_95_low=lo, slope_boot_95_high=hi,
        chi2=np.sum(((y - design @ np.array([intercept, slope])) / se) ** 2),
        dof=len(rows) - 2,
    )


def write_table(name, rows):
    path = DATA_DIR / ("B_review_strong_" + name + ".csv")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as handle:
        output = csv.DictWriter(handle, fieldnames=fields)
        output.writeheader()
        output.writerows(rows)


def full_mass_plot(mass):
    fig, axes = plt.subplots(2, 2, figsize=(6.8, 4.7), layout="constrained")
    groups = (sorted((*SIZE_STRENGTHS, 11)), (13, 14, 15))
    styles = dict(zip((*groups[0], *groups[1]), zip(STRENGTH_COLORS, STRENGTH_MARKS)))
    names = ("$6\\leq W\\leq12$", "$13\\leq W\\leq15$")
    for column, (group, name) in enumerate(zip(groups, names)):
        top, bottom = axes[:, column]
        panel(top, f"({chr(97 + column)})  {name}")
        panel(bottom, f"({chr(99 + column)})  {name}")
        for w in group:
            series = [mass[w, width] for width in WIDTHS]
            color, marker = styles[w]
            typical_curve(top, series, WIDTHS, marker=marker, color=color, label=f"{w:g}")
            bottom.errorbar(
                WIDTHS, [row["log_variance"] for row in series],
                yerr=[row["log_variance_boot_sem"] for row in series], color=color,
                marker=marker, linewidth=1.1, elinewidth=0.8, markersize=3, capsize=1.7,
            )
        top.set(yscale="log", xticks=WIDTHS)
        bottom.set(xticks=WIDTHS)
        bottom.margins(x=0.08)
        top.margins(x=0.08)
    for ax, columns in zip(axes[0], (4, 3)):
        ax.legend(title="$W$", ncol=columns, loc="upper center", bbox_to_anchor=(0.5, -0.025),
                  columnspacing=1.05)
    axes[0, 0].set_ylabel(r"$g_{\mathrm{typ}}$")
    axes[1, 0].set(yscale="log", ylabel=r"$\mathrm{Var}(\ln g)$")
    axes[1, 1].set_ylim(bottom=0)
    for ax in axes[0]:
        ax.tick_params(labelbottom=False)
    for ax in axes[1]:
        ax.set_xlabel("Transverse size $M$")
    save(fig, "review-strong", preview=True)


def fit_and_cylinder_plot(scaling, fits, cylinder):
    fig, (left, right) = plt.subplots(1, 2, figsize=(6.8, 2.55), layout="constrained")
    panel(left, r"(a)  $\sigma_z$, $W=8.5$")
    panel(right, r"(b)  $\sigma_0$, cylinder with $M=40$")
    for periodic, label, linestyle, marker, face in (
        (False, "Open strip", "-", "o", COLORS["sigmaz"]),
        (True, "Cylinder", "--", "s", "white"),
    ):
        color = COLORS["sigmaz"] if not periodic else "#333d53"
        rows = [scaling[periodic, width] for width in WIDTHS]
        fit = fits[periodic, 20]
        fitted_widths = np.geomspace(WIDTHS[0], WIDTHS[-1], 80)
        left.plot(
            fitted_widths, fit["intercept_at_M40"] + fit["slope"] * np.log(fitted_widths / 40),
            color=color, linestyle=linestyle, linewidth=1.0,
        )
        mean_curve(left, rows, WIDTHS, label=label, color=color, linestyle="none", marker=marker,
                   markerfacecolor=face, zorder=3)
    left.set(xscale="log", xlabel="Transverse size $M$ (log scale)", ylabel=r"$\langle g\rangle$")
    left.xaxis.set_major_locator(FixedLocator(WIDTHS))
    left.xaxis.set_major_formatter(FuncFormatter(lambda v, pos: f"{v:g}"))
    left.xaxis.set_minor_locator(NullLocator())
    left.yaxis.set_major_locator(MaxNLocator(nbins=5))
    left.legend(loc="lower right")
    w = sorted(cylinder)
    rows = [cylinder[key] for key in w]
    right.errorbar(w, [r["mean"] for r in rows], yerr=[r["sem"] for r in rows],
                   color=COLORS["sigma0"], label=r"$\langle g\rangle$", marker="o",
                   markersize=3.6, linewidth=1.1, capsize=1.7)
    typical_curve(right, rows, w, marker="s", color="#333d53", label=r"$g_{\rm typ}$",
                  linestyle="--", markerfacecolor="white")
    right.set(xlabel="Disorder width $W$", ylabel=r"$g$", ylim=(0, 0.108))
    right.xaxis.set_major_locator(FixedLocator((5.75, 6.25, 6.75, 7.5, 8)))
    right.legend(loc="upper left")
    save(fig, "review-strong-fit", preview=True)


def energy_plot(energy):
    fig, axes = plt.subplots(1, 3, figsize=(6.8, 2.6), layout="constrained")
    for letter, w, ax in zip("abc", ENERGY_STRENGTHS, axes):
        panel(ax, f"({letter})  $W={w:g}$")
        for kind, marker in (("sigma0", "o"), ("sigmaz", "s")):
            rows = [energy[kind, w, e] for e in ENERGIES]
            typical_curve(ax, rows, ENERGIES, marker=marker, color=COLORS[kind], label=LABELS[kind])
        ax.set_xscale("symlog", linthresh=1e-4)
        ax.set(xlim=(-1.6e-5, 0.085), yscale="log")
        ax.xaxis.set_major_locator(FixedLocator(ENERGIES))
        ax.set_xticklabels(("0", "$10^{-4}$", "$10^{-3}$", "$10^{-2}$", "0.05"), fontsize=7.4)
        ax.xaxis.set_minor_locator(NullLocator())
    axes[0].set_ylim(0.24, 1.0)
    axes[0].yaxis.set_major_locator(FixedLocator((0.3, 0.5, 0.7, 1.0)))
    axes[0].yaxis.set_major_formatter(FuncFormatter(lambda v, pos: f"{v:g}"))
    axes[0].yaxis.set_minor_locator(NullLocator())
    axes[1].set_ylim(0.018, 0.55)
    axes[1].yaxis.set_major_locator(FixedLocator((0.02, 0.05, 0.1, 0.2, 0.4)))
    axes[1].yaxis.set_major_formatter(FuncFormatter(lambda v, pos: f"{v:g}"))
    axes[1].yaxis.set_minor_locator(NullLocator())
    axes[2].set_ylim(1e-6, 1)
    axes[2].yaxis.set_minor_locator(NullLocator())
    axes[0].set_ylabel(r"$g_{\mathrm{typ}}$")
    axes[0].legend(loc="upper right", ncol=2)
    axes[1].set_xlabel("Fermi energy $E_F$")
    save(fig, "review-energy", preview=True)


def main():
    rng = np.random.default_rng(SEED)
    size = {}
    tail = {}
    bulk = {}
    for width in WIDTHS:
        size.update({(w, width): row for w, row in ensembles("size", width, "sigmaz").items()})
        tail.update({(w, width): row for w, row in ensembles("strong_tail", width, "sigmaz").items()})
        bulk[width] = ensembles("bulk_size", width, "sigmaz", periodic=True)[8.5]
    if {w for w, _ in size} != set(SIZE_STRENGTHS) or {w for w, _ in tail} != set(TAIL_STRENGTHS):
        raise ValueError("Unexpected disorder widths in the size or strong-tail data.")
    mass = {key: summarize(row, rng) for key, row in sorted((size | tail).items())}
    cyl = {w: summarize(row, rng) for w, row in
           ensembles("cylinder", 40, "sigma0", periodic=True).items() if w >= 5.75}
    scaling = {(False, width): mass[8.5, width] for width in WIDTHS}
    scaling.update({(True, width): summarize(row, rng) for width, row in bulk.items()})
    fits = {}
    for periodic, rows in ((False, [size[8.5, width] for width in WIDTHS]),
                           (True, list(bulk.values()))):
        fits[periodic, 20] = mean_log_size_fit(rows, rng)
        fits[periodic, 40] = mean_log_size_fit(rows[1:], rng)
    energy = {}
    for kind in ("sigma0", "sigmaz"):
        values = {e: ensembles("energy", 60, kind, energy=e) for e in ENERGIES}
        for w in ENERGY_STRENGTHS:
            baseline = values[0][w]
            for e in ENERGIES:
                row = values[e][w]
                shared_indices([baseline, row])
                delta = row["logs"] - baseline["logs"]
                result = summarize(row, rng)
                result["paired_log_ratio_to_E0"] = delta.mean()
                result["paired_log_ratio_sem"] = delta.std(ddof=1) / np.sqrt(len(delta))
                energy[kind, w, e] = result
    write_table("scaling", [*mass.values(), *(scaling[True, width] for width in WIDTHS)])
    write_table("fits", list(fits.values()))
    write_table("cylinder", list(cyl.values()))
    write_table("energy", list(energy.values()))
    plt.style.use(Path(__file__).with_name("t04_transport.mplstyle"))
    full_mass_plot(mass)
    fit_and_cylinder_plot(scaling, fits, cyl)
    energy_plot(energy)
    for result in fits.values():
        print(result)


if __name__ == "__main__":
    main()
