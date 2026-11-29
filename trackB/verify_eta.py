"""Paired test of sample broadening at selected strong-disorder points."""

from __future__ import annotations

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor

from .run_sweeps import DATA_DIR, Point, evaluate

import numpy as np


def verify_open_strips() -> None:
    count = 64
    settings = [(40, 8.5), (60, 8.5), (80, 8.5), (40, 13), (60, 13), (80, 13)]
    broadenings = (1e-8, 1e-9)
    points = [Point(m, 3 * m, 2.2, "sigmaz", w, count, sample_eta=eta)
              for m, w in settings for eta in broadenings]
    with ProcessPoolExecutor(max_workers=6) as executor:
        evaluated = list(executor.map(evaluate, points))
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    with (DATA_DIR / "B_eta_check.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("M", "L", "W", "E_F", "D", "realization", "log_g_eta_1e-8", "log_g_eta_1e-9"))
        for i, (m, w) in enumerate(settings):
            (base, _), (narrow, _) = evaluated[2*i:2*i+2]
            delta = narrow - base
            print(f"M={m} W={w:g}: g_typ={np.exp(base.mean()):.4g} / {np.exp(narrow.mean()):.4g}. "
                  f"paired Δlog(g)={delta.mean():.3g} ± {delta.std(ddof=1)/np.sqrt(count):.2g}")
            writer.writerows((m, 3*m, w, 0, "sigmaz", trial, x, y)
                             for trial, (x, y) in enumerate(zip(base, narrow)))


def verify_cylinders() -> None:
    """Pair a lower sample broadening with saved zero-energy cylinder samples."""
    count = 32
    points = [Point(m, 3 * m, 2.2, "sigmaz", 8.5, count, periodic_y=True, sample_eta=1e-9)
              for m in (20, 80)]
    baselines = []
    for point in points:
        filename = f"B_bulk_size_g_sigmaz_m2.2_E0_M{point.width}_L{point.length}_pbc.npz"
        with np.load(DATA_DIR / filename, allow_pickle=False) as file:
            if not file["done"][0] or file["n"][0] < count:
                raise ValueError(f"Incomplete baseline in {filename}")
            baselines.append(file["log_g"][0, :count])
    with ProcessPoolExecutor(max_workers=len(points)) as executor:
        narrowed = list(executor.map(evaluate, points))
    with (DATA_DIR / "B_bulk_eta_check.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("M", "L", "W", "E_F", "D", "realization", "log_g_eta_1e-8", "log_g_eta_1e-9"))
        for point, base, (narrow, _) in zip(points, baselines, narrowed):
            delta = narrow - base
            print(f"PBC M={point.width} W={point.strength:g}: g_typ={np.exp(base.mean()):.6g} / {np.exp(narrow.mean()):.6g}. "
                  f"Paired Δlog(g)={delta.mean():.6g} ± {delta.std(ddof=1)/np.sqrt(count):.3g}")
            writer.writerows((point.width, point.length, point.strength, point.energy, point.kind, trial, x, y)
                             for trial, (x, y) in enumerate(zip(base, narrow)))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bulk-size", action="store_true", help="verify the added transverse-periodic size scan")
    if parser.parse_args().bulk_size:
        verify_cylinders()
    else:
        verify_open_strips()


if __name__ == "__main__":
    main()
