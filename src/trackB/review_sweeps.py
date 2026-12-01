"""Run the additional width and transverse-boundary comparisons for Track B."""

from __future__ import annotations

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from .run_sweeps import DATA_DIR, Point, _filename, _metadata, run_suite

import numpy as np


def plan() -> dict[str, list[Point]]:
    return {
        "review_cylinder": [
            Point(width, 3 * width, 2.2, kind, index / 100, 100, periodic_y=True)
            for width in (40, 41) for kind in ("sigma0", "sigmaz") for index in range(230, 271, 5)
        ],
        "review_reverse": [
            Point(80, 240, 1.8, "sigmax", index / 10, 100)
            for index in range(20, 26)
        ],
    }


def write_summary(output: Path, experiments: dict[str, list[Point]]) -> None:
    rows = []
    for suite, points in experiments.items():
        files = dict.fromkeys(_filename(suite, point, output) for point in points)
        for path in files:
            device_points = [point for point in points if _filename(suite, point, output) == path]
            with np.load(path, allow_pickle=False) as dataset:
                if str(dataset["metadata"]) != _metadata(suite, device_points) or not np.all(dataset["done"]):
                    raise ValueError(f"Dataset metadata does not match the experiment, or the run is incomplete: {path.name}")
                for index, point in enumerate(device_points):
                    g = dataset["g"][index, :point.count]
                    logs = dataset["log_g"][index, :point.count]
                    rows.append(dict(
                        suite=suite, file=path.name, width=point.width, length=point.length, mass=point.mass,
                        kind=point.kind, strength=point.strength, energy=point.energy, periodic_y=point.periodic_y,
                        count=point.count, lead_mass=point.lead_mass, lead_eta=point.lead_eta,
                        sample_eta=point.sample_eta, mean=np.mean(g), sd=np.std(g, ddof=1),
                        sem=np.std(g, ddof=1) / np.sqrt(point.count), typical=np.exp(np.mean(logs)),
                        log_mean=np.mean(logs), log_sem=np.std(logs, ddof=1) / np.sqrt(point.count),
                        sparse_fallbacks=int(dataset["sparse_fallbacks"][index]),
                    ))
    with (output / "B_review_summary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def verify_cylinders(output: Path) -> None:
    from .run_sweeps import SAMPLE_ETA
    from .verify_disorder import comparison

    rows = [comparison(width, 3 * width, 2.2, 0, SAMPLE_ETA, True, kind, 2.5, 0)
            for width in (40, 41) for kind in ("sigma0", "sigmaz")]
    error = max(row["abs_delta_kwant"] for row in rows)
    if not np.isfinite(error) or error > 1e-6:
        raise ArithmeticError(f"Near-critical cylinder checks did not match Kwant: {error:g}")
    with (output / "B_review_cylinder_kwant.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Checked {len(rows)} near-critical cylinder samples against Kwant; maximum absolute difference = {error:.3g}.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--output", type=Path, default=DATA_DIR)
    parser.add_argument("--verify-cylinders", action="store_true", help="compare one sample at each width and disorder against Kwant")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    experiments = plan()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.verify_cylinders:
        verify_cylinders(args.output)
        return
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        for suite, points in experiments.items():
            run_suite(suite, points, executor, args.output)
    write_summary(args.output, experiments)
    print(f"Recorded {sum(map(len, experiments.values()))} review sweep points.", flush=True)


if __name__ == "__main__":
    main()
