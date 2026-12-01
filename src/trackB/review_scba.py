"""Recompute the zero-energy SCBA and compare it with Track B ensembles.

Run from the workspace root with python -m src.trackB.review_scba.
"""

from __future__ import annotations

import csv
import json
from functools import lru_cache
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from .plot_results import COLORS, DATA_DIR, FIG_DIR, LABELS, read_ensembles

ETA_REFERENCE = 1e-8
WIDTH_MARKERS = {40: "o", 60: "s", 80: "^"}
MASS_AND_SIGN = {"sigma0": (2.2, 1), "sigmaz": (2.2, 1), "sigmax": (1.8, -1)}


def bz_integrals(mass: float, rate: float, *, nk: int | None = None) -> tuple[float, float]:
    """Return I=<d_z/(rate²+|d|²)> and J=<1/(rate²+|d|²)>.

    At fixed k_x the denominator is A+B cos(k_y), so k_y is integrated
    analytically. With nk=None, adaptive quadrature takes the continuous
    k_x limit. An optional two-dimensional midpoint grid checks that limit.
    """
    if nk is not None:
        k = -np.pi + (2 * np.arange(nk) + 1) * np.pi / nk
        cosine = np.cos(k)
        sine_squared = np.sin(k) ** 2
        dz = mass + cosine[:, None] + cosine[None, :]
        inverse = 1 / (rate**2 + sine_squared[:, None] + sine_squared[None, :] + dz**2)
        return float(np.mean(dz * inverse)), float(np.mean(inverse))

    def integrands(q: float) -> tuple[float, float]:
        # q = pi - k_x. Using sin(q/2) preserves accuracy at the M valley.
        a_minus_one = mass - 2 + 2 * np.sin(q / 2) ** 2
        a_plus_one = a_minus_one + 2
        a = a_minus_one + 1
        base = rate**2 + np.sin(q) ** 2
        discriminant = np.sqrt((base + a_minus_one**2) * (base + a_plus_one**2))
        a_shift = base + a_minus_one * a_plus_one
        # This form avoids subtracting two nearly equal numbers at criticality.
        i_numerator = a * (a_shift + discriminant) / (a_shift + 2 + discriminant)
        return i_numerator / discriminant, 1 / discriminant

    i = quad(lambda q: integrands(q)[0], 0, np.pi, epsabs=1e-10, limit=220)[0] / np.pi
    if mass == 2 and rate == 0:
        return i, np.inf
    j = quad(lambda q: integrands(q)[1], 0, np.pi, epsabs=1e-10, limit=220)[0] / np.pi
    return i, j


@lru_cache(maxsize=None)
def solve_scba(
    w: float, bare_mass: float, sign: int, eta: float, *, nk: int | None = None
) -> tuple[float, float]:
    """Solve E=0 on the retarded branch, returning (m_bar, -Im Sigma_0)."""
    beta = w**2 / 12
    if beta == 0:
        return bare_mass, 0.0
    if eta <= 0:
        raise ValueError("Use positive eta to select the retarded branch.")

    def rate_for_mass(mass: float) -> float:
        def residual(rate: float) -> float:
            _, j = bz_integrals(mass, rate, nk=nk)
            return rate * (1 - beta * j) - eta

        return brentq(residual, eta, 2 * eta + np.sqrt(beta), xtol=1e-13)

    def mass_residual(mass: float) -> float:
        i, _ = bz_integrals(mass, rate_for_mass(mass), nk=nk)
        return mass - bare_mass + sign * beta * i

    mass = brentq(mass_residual, 0.8, 3.2, xtol=1e-11)
    return mass, rate_for_mass(mass) - eta


def branch_landmarks(nk: int | None = None) -> dict[str, float]:
    """Find the common real-branch crossing and the adjoining rate onsets."""
    i_at_two, _ = bz_integrals(2, 0, nk=nk)
    w_mass = np.sqrt(12 * 0.2 / i_at_two)

    def instability(mass: float, m: float, sign: int) -> float:
        i, j = bz_integrals(mass, 0, nk=nk)
        return mass - m + sign * i / j

    def threshold(m: float, sign: int, bracket: tuple[float, float]):
        a, b = bracket
        if instability(a, m, sign) * instability(b, m, sign) > 0:
            return None, None
        mass = brentq(instability, a, b, args=(m, sign), xtol=1e-13)
        _, j = bz_integrals(mass, 0, nk=nk)
        return mass, np.sqrt(12 / j)

    upper_mass, upper_w = threshold(2.2, 1, (1.15, 1.6))
    landmarks = dict(i_at_two=i_at_two, w_mass=w_mass, upper_mass=upper_mass, upper_w=upper_w)
    for label, m, sign, side in (
        ("commuting_below", 2.2, 1, (2.0, 2.002)),
        ("commuting_above", 2.2, 1, (1.998, 2.0)),
        ("anticommuting_below", 1.8, -1, (1.998, 2.0)),
        ("anticommuting_above", 1.8, -1, (2.0, 2.002)),
    ):
        mass, w = threshold(m, sign, side)
        landmarks.update({f"{label}_mass": mass, f"{label}_w": w})
    return landmarks


def read_transport() -> list[dict]:
    # The supplementary sweep may still be running. Include it once complete.
    suites = ("main", "refinement", "topological_side")
    extra = sorted(DATA_DIR.glob("B_review_reverse_*.npz"))
    for path in extra:
        with np.load(path, allow_pickle=False) as data:
            if data["done"].all():
                suites += ("review_reverse",)
    rows, _ = read_ensembles(suites)
    selected = {}
    for row in rows:
        kind = row["kind"]
        if kind not in MASS_AND_SIGN or row["width"] not in WIDTH_MARKERS:
            continue
        mass, sign = MASS_AND_SIGN[kind]
        if (row["mass"] != mass or row["energy"] != 0 or row["periodic_y"]
                or row["length"] != 3 * row["width"]):
            continue
        w = row["strength"]
        if not (2.5 <= w <= 3.75 if sign == 1 else 1.5 <= w <= 2.5):
            continue
        key = kind, row["width"], w
        # The suites use the same seeds for overlapping points. Keep a single
        # record for those points rather than treating them as independent.
        if key in selected and selected[key]["count"] >= row["count"]:
            continue
        m_bar, gamma = solve_scba(w, mass, sign, ETA_REFERENCE)
        if not 0 < m_bar < 2:
            continue
        x = row["width"] * (2 - m_bar)
        selected[key] = {k: row[k] for k in ("file", "kind", "mass", "width", "length", "strength", "count", "mean", "sem")}
        selected[key].update(m_bar=m_bar, gamma=gamma, x=x)
    return sorted(selected.values(), key=lambda row: (row["kind"], row["width"], row["x"]))


def collapse_residuals(rows: list[dict]) -> list[dict]:
    """Interpolate the M=40 curve at comparable x; do not extrapolate."""
    residuals = []
    for row in rows:
        kind, width, x = row["kind"], row["width"], row["x"]
        if not 0.5 <= x <= 4.5:
            continue
        if width == 40 and kind != "sigmax":
            continue
        comparison = kind if width != 40 else "sigmaz"
        reference = [r for r in rows if r["kind"] == comparison and r["width"] == 40]
        coordinates = np.array([r["x"] for r in reference])
        if not coordinates[0] <= x <= coordinates[-1]:
            continue
        right = min(np.searchsorted(coordinates, x, side="right"), len(coordinates) - 1)
        a, b = reference[right - 1], reference[right]
        t = (x - a["x"]) / (b["x"] - a["x"])
        predicted = (1 - t) * a["mean"] + t * b["mean"]
        sampling_sem = np.hypot(row["sem"], np.hypot((1 - t) * a["sem"], t * b["sem"]))
        residuals.append(dict(
            kind=kind, width=width, comparison=comparison, x=x, w=row["strength"],
            observed=row["mean"], interpolated=predicted, difference=row["mean"] - predicted,
            sampling_sem=sampling_sem,
        ))
    return residuals


def plateau_transport() -> list[dict]:
    rows, _ = read_ensembles(("main", "refinement"))
    return [
        row for row in rows if row["suite"] == "main" and row["kind"] in ("sigma0", "sigmaz")
        and row["width"] in (40, 80) and 4.25 <= row["strength"] <= 6.25
    ]


def make_plot(
    landmarks: dict[str, float], rows: list[dict], plateau: list[dict],
    mass_curves: dict[str, list[tuple[float, float, float]]],
    rate_curves: dict[float, list[tuple[float, float, float]]],
) -> None:
    plt.style.use(Path(__file__).with_name("t04_transport.mplstyle"))
    plt.rcParams.update({"font.family": "serif", "font.serif": ["STIXGeneral"], "mathtext.fontset": "stix"})
    fig, axes = plt.subplots(2, 2, figsize=(6.95, 4.7), layout="constrained")
    mass_ax, rate_ax, scaling_ax, plateau_ax = axes.flat
    for ax, title in zip(axes.flat, (
        "(a) Effective mass", "(b) Scattering rate", "(c) Edge conductance scaling",
        "(d) Conductance across the SCBA rate onset",
    )):
        ax.set_title(title, loc="left", pad=4)

    for group, label in (("sigma0", r"$\sigma_0,\sigma_z$ ($m=2.2$)"), ("sigmax", r"$\sigma_x$ ($m=1.8$)")):
        w, m, _ = np.asarray(mass_curves[group]).T
        mass_ax.plot(w, m, color=COLORS[group], label=label, lw=1.4)
    mass_ax.axvline(landmarks["w_mass"], color="0.4", lw=1, ls=":")
    mass_ax.axhline(2, color="0.4", lw=0.8, ls="--")
    mass_ax.set(xlabel="Disorder width $W$", ylabel=r"$\bar m$", xlim=(0, 3.6))
    mass_ax.legend(loc="upper center")

    for (eta, points), color in zip(rate_curves.items(), ("#8061a1", "#5b8099", "#1766a8")):
        w, _, gamma = np.asarray(points).T
        exponent = int(np.log10(eta))
        rate_ax.plot(w, gamma, color=color, lw=1.15, label=rf"$\eta=10^{{{exponent}}}$")
    rate_ax.axvline(landmarks["upper_w"], color="0.25", lw=1, ls="--")
    rate_ax.set(xlabel="Disorder width $W$", ylabel=r"$-\mathrm{Im}\,\Sigma_0$ ($\sigma_0,\sigma_z$)", yscale="log")
    rate_ax.legend(loc="lower right")

    for kind in ("sigma0", "sigmaz", "sigmax"):
        for width, marker in WIDTH_MARKERS.items():
            points = [row for row in rows if row["kind"] == kind and row["width"] == width and row["x"] <= 5.5]
            if not points:
                continue
            scaling_ax.errorbar(
                [p["x"] for p in points], [p["mean"] for p in points],
                yerr=[p["sem"] for p in points], color=COLORS[kind], marker=marker,
                linestyle="-" if width == 40 else "none", lw=1,
                markersize=3.5, capsize=1.6, mfc="white" if width > 40 else COLORS[kind],
            )
    width_handles = [
        mpl.lines.Line2D([], [], ls="none", marker=marker, ms=3.5, color="0.20",
                         mfc="white" if width > 40 else "0.20", label=rf"$M={width}$")
        for width, marker in WIDTH_MARKERS.items()
    ]
    kind_handles = [mpl.lines.Line2D([], [], color=COLORS[k], lw=1.4, label=LABELS[k])
                    for k in ("sigma0", "sigmaz", "sigmax")]
    widths = scaling_ax.legend(handles=width_handles, loc="upper left", ncol=3, columnspacing=0.5, handletextpad=0.4)
    scaling_ax.add_artist(widths)
    scaling_ax.legend(handles=kind_handles, loc="lower right", ncol=3, columnspacing=0.5)
    scaling_ax.set(xlabel=r"$M(2-\bar m)$ on the inverted side", ylabel=r"$\langle g\rangle$",
                   xlim=(0, 5.5), ylim=(0, 1.10))

    plateau_ax.axvline(landmarks["upper_w"], color="0.25", lw=1, ls="--",
                       label=rf"SCBA onset: $W={landmarks['upper_w']:.2f}$")
    plateau_ax.axhline(1, color="0.55", lw=0.7, ls=":")
    for kind in ("sigma0", "sigmaz"):
        for width, style in ((40, "-"), (80, "--")):
            points = sorted((r for r in plateau if r["kind"] == kind and r["width"] == width),
                            key=lambda row: row["strength"])
            plateau_ax.errorbar([p["strength"] for p in points], [p["mean"] for p in points],
                                yerr=[p["sem"] for p in points], color=COLORS[kind], marker=WIDTH_MARKERS[width],
                                linestyle=style, lw=1, markersize=2.7, capsize=1.6,
                                label=f"{LABELS[kind]} ($M={width}$)")
    plateau_ax.set(xlabel="Disorder width $W$", ylabel=r"$\langle g\rangle$", xlim=(4.35, 6.35), ylim=(0.23, 1.06))
    plateau_ax.legend(loc="lower left", ncol=2, handlelength=1.5, columnspacing=0.8,
                      frameon=True, facecolor="white", edgecolor="none", framealpha=1)
    fig.savefig(FIG_DIR / "B-review-scba.pdf")
    fig.savefig(FIG_DIR / "B-review-scba.png", dpi=240)
    plt.close(fig)


def write_csv(name: str, rows: list[dict]) -> None:
    with (DATA_DIR / f"B_review_scba_{name}.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    landmarks = branch_landmarks()
    grid_checks = [dict(nk=n, **branch_landmarks(n)) for n in (100, 200, 400, 800)]
    grid_checks.append(dict(nk="continuum", **landmarks))
    write_csv("grid", grid_checks)

    eta_checks = []
    for kind, bare_mass, sign, w in (
        ("sigma0/sigmaz", 2.2, 1, landmarks["w_mass"]),
        ("sigmax", 1.8, -1, landmarks["w_mass"]),
        ("sigma0/sigmaz", 2.2, 1, 4.8),
        ("sigma0/sigmaz", 2.2, 1, landmarks["upper_w"]),
        ("sigma0/sigmaz", 2.2, 1, 4.9),
    ):
        for eta in (1e-4, 1e-6, 1e-8, 1e-10):
            m, gamma = solve_scba(w, bare_mass, sign, eta)
            eta_checks.append(dict(kind=kind, w=w, eta=eta, m_bar=m, gamma=gamma))
    write_csv("eta", eta_checks)

    rows = read_transport()
    residuals = collapse_residuals(rows)
    plateau = plateau_transport()
    write_csv("transport", rows)
    write_csv("residuals", residuals)
    write_csv("plateau", plateau)
    mass_curves = {
        kind: [(w, *solve_scba(w, *MASS_AND_SIGN[kind], ETA_REFERENCE)) for w in np.linspace(0, 3.6, 75)]
        for kind in ("sigma0", "sigmax")
    }
    rate_curves = {
        eta: [(w, *solve_scba(w, 2.2, 1, eta)) for w in np.linspace(4.5, 5.12, 90)]
        for eta in (1e-4, 1e-6, 1e-8)
    }
    write_csv("rate", [
        dict(eta=eta, w=w, m_bar=m, gamma=gamma)
        for eta, values in rate_curves.items() for w, m, gamma in values
    ])
    make_plot(landmarks, rows, plateau, mass_curves, rate_curves)
    print(json.dumps(landmarks, indent=2))
    for kind, width in sorted({(r["kind"], r["width"]) for r in residuals}):
        errors = np.array([r["difference"] for r in residuals if r["kind"] == kind and r["width"] == width])
        print(f"{kind} M={width}: N={len(errors)}, RMS={np.sqrt(np.mean(errors**2)):.4f}, "
              f"max abs={np.max(np.abs(errors)):.4f}")


if __name__ == "__main__":
    main()
