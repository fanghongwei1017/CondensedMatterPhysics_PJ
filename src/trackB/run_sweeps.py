"""Reproducible B-module parameter sweeps with one checkpoint per device."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, dataclass
from functools import lru_cache
from pathlib import Path

# A sweep parallelizes over realizations, so each worker uses one BLAS thread.
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np
import scipy

from .clean_strip import DEFAULT_LEAD_ETA
from .strip_transport import DISORDER, SAMPLE_ETA, SEED_LINE, StripTransport, random_field

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = ROOT / "data" / "trackB"
KINDS = tuple(DISORDER)[:4]
DIAGONAL = KINDS[:2]
MAIN_W = tuple(sorted({x / 2 for x in range(17)} | {x / 4 for x in range(8, 17)} | {
    x / 4 for x in range(20, 29)
}))
SIZE_W = (6.0, 7.0, 8.0, 8.5, 10.0, 12.0)
ENERGIES = (0.0, 0.0001, 0.001, 0.01, 0.05)
TOPOLOGICAL_SIDE_W = (0, 1, 1.5, 1.75, 2, 2.25, 2.5, 3, 4, 5)
CORE = ("reference", "main", "cylinder", "size", "energy")
EXTRAS = ("strong_tail", "topological_side", "orbital", "map")
ADDITIONS = ("bulk_size", "refinement")


@dataclass(frozen=True)
class Point:
    width: int
    length: int
    mass: float
    kind: str
    strength: float
    count: int
    energy: float = 0.0
    periodic_y: bool = False
    lead_mass: float = 2.0
    sample_eta: float = SAMPLE_ETA
    lead_eta: float = DEFAULT_LEAD_ETA


def transition_count(strength: float, kind: str) -> int:
    if kind in DIAGONAL and (2.0 <= strength <= 4.0 or 5.0 <= strength <= 7.0):
        return 200
    return 100


def plan() -> dict[str, list[Point]]:
    return {
        "reference": [
            Point(width, width, -1, "sigma0", strength, 200, periodic_y=True, lead_mass=-2)
            for width in (30, 50, 70)
            for strength in (4.6, 4.9, 5.2, 5.5, 5.7, 5.8, 5.9, 6, 6.1, 6.2, 6.3, 6.4, 6.6, 6.8, 7.1, 7.4, 7.7)
        ],
        "main": [
            Point(width, 3 * width, 2.2, kind, strength, transition_count(strength, kind))
            for width in (40, 60, 80) for kind in KINDS for strength in MAIN_W
        ],
        "cylinder": [
            Point(40, 120, 2.2, kind, strength, transition_count(strength, kind), periodic_y=True)
            for kind in DIAGONAL for strength in MAIN_W
        ],
        "size": [
            Point(width, 3 * width, 2.2, kind, strength, 160)
            for width in (20, 40, 60, 80) for kind in DIAGONAL for strength in SIZE_W
        ],
        "energy": [
            Point(60, 180, 2.2, kind, strength, 160, energy=energy)
            for kind in DIAGONAL for energy in ENERGIES for strength in (6, 7, 8.5)
        ],
        "strong_tail": [
            Point(width, 3 * width, 2.2, "sigmaz", strength, 120)
            for width in (20, 40, 60, 80) for strength in (11, 13, 14, 15)
        ],
        "topological_side": [
            Point(40, 120, 1.8, kind, strength, 100)
            for kind in ("sigma0", "sigmaz", "sigmax")
            for strength in TOPOLOGICAL_SIDE_W
        ],
        "orbital": [
            Point(40, 120, 2.2, "orbital_a", strength, 100, energy=energy, lead_eta=lead_eta)
            for energy, lead_eta in ((0, DEFAULT_LEAD_ETA), (-0.3, 1e-11))
            for strength in (3, 4, 5, 6, 7, 8)
        ],
        "map": [
            Point(30, 90, mass, kind, strength, 40)
            for mass in (1.8, 2.0, 2.2, 2.4, 2.6)
            for kind in DIAGONAL for strength in range(9)
        ],
        "bulk_size": [
            Point(width, 3 * width, 2.2, kind, 8.5, 160, periodic_y=True)
            for width in (80, 60, 40, 20) for kind in DIAGONAL
        ],
        "refinement": [
            Point(40, 120, 2.2, kind, strength, transition_count(strength, kind))
            for kind in DIAGONAL
            for strength in (index / 10 for index in (*range(22, 33), *range(54, 69)))
            if strength not in MAIN_W
        ] + [
            Point(40, 120, 1.8, "sigmax", strength, 100)
            for strength in (index / 10 for index in range(18, 27))
            if strength not in TOPOLOGICAL_SIDE_W
        ],
    }


@lru_cache(maxsize=12)
def _engine(width: int, mass: float, energy: float, periodic: bool, lead_mass: float, eta: float, lead_eta: float):
    return StripTransport(
        width, mass, energy, periodic_y=periodic, lead_mass=lead_mass, lead_eta=lead_eta, sample_eta=eta,
    )


def evaluate(point: Point) -> tuple[np.ndarray, int]:
    engine = _engine(
        point.width, point.mass, point.energy, point.periodic_y, point.lead_mass,
        point.sample_eta, point.lead_eta,
    )
    old_fallbacks = engine.fallback_count
    if point.strength == 0:
        value = engine.log_conductance(np.zeros((point.length, point.width)), point.kind)
        return np.full(point.count, value), engine.fallback_count - old_fallbacks
    values = np.empty(point.count)
    for trial in range(point.count):
        field = random_field(point.length, point.width, point.strength, point.kind, trial)
        values[trial] = engine.log_conductance(field, point.kind)
    if np.isnan(values).any() or np.max(values) > np.log(point.width + 1e-6):
        raise ArithmeticError(f"Nonphysical conductance in {point}")
    return values, engine.fallback_count - old_fallbacks


def _filename(suite: str, point: Point, output: Path) -> Path:
    boundary = "pbc" if point.periodic_y else "open"
    return output / (
        f"B_{suite}_g_{point.kind}_m{point.mass:g}_E{point.energy:g}_"
        f"M{point.width}_L{point.length}_{boundary}.npz"
    )


def _metadata(suite: str, points: list[Point]) -> str:
    digest = hashlib.sha256()
    for name in ("clean_strip.py", "strip_transport.py"):
        digest.update(Path(__file__).with_name(name).read_bytes())
    metadata = {
        "schema": 2,
        "suite": suite,
        "transport_sha256": digest.hexdigest(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "unit": "e^2/h",
        "lead_potential": -1.0,
        "lead_eta": points[0].lead_eta,
        "seed": "SeedSequence([2, disorder_index, round(1000*W), realization])",
        "disorder_index": {key: i for i, key in enumerate(DISORDER)},
        "seed_line": SEED_LINE,
        "points": [{key: value for key, value in asdict(point).items() if key != "lead_eta"} for point in points],
    }
    return json.dumps(metadata, sort_keys=True)


def _save(path: Path, points: list[Point], metadata: str, values: np.ndarray, done: np.ndarray, fallbacks: np.ndarray):
    pending_path = path.with_suffix(".npz.tmp")
    with pending_path.open("wb") as handle:
        np.savez_compressed(
            handle, metadata=metadata, g=np.exp(values), log_g=values, done=done, sparse_fallbacks=fallbacks,
            n=np.array([point.count for point in points]),
            w=np.array([float(point.strength) for point in points]),
            seed_w_index=np.array([round(1000 * point.strength) for point in points]),
            realization=np.arange(values.shape[1]),
        )
    pending_path.replace(path)


def run_suite(suite: str, points: list[Point], executor: ProcessPoolExecutor, output: Path) -> None:
    by_device: dict[Path, list[Point]] = defaultdict(list)
    for point in points:
        by_device[_filename(suite, point, output)].append(point)
    datasets = {}
    jobs = {}
    for path, device_points in by_device.items():
        metadata = _metadata(suite, device_points)
        if path.exists():
            with np.load(path, allow_pickle=False) as previous:
                if str(previous["metadata"]) != metadata:
                    raise ValueError(f"Parameters or solver changed for {path.name}")
                values, done, fallbacks = previous["log_g"], previous["done"], previous["sparse_fallbacks"]
        else:
            values = np.full((len(device_points), max(p.count for p in device_points)), np.nan)
            done = np.zeros(len(device_points), dtype=bool)
            fallbacks = np.zeros(len(device_points), dtype=int)
        datasets[path] = (device_points, metadata, values, done, fallbacks)
        for row, point in enumerate(device_points):
            if not done[row]:
                jobs[executor.submit(evaluate, point)] = (path, row, point.count)

    completed = len(points) - len(jobs)
    print(f"{suite}: {completed}/{len(points)} device points at start", flush=True)
    for job in as_completed(jobs):
        path, row, count = jobs[job]
        device_points, metadata, values, done, fallbacks = datasets[path]
        values[row, :count], fallbacks[row] = job.result()
        done[row] = True
        _save(path, device_points, metadata, values, done, fallbacks)
        completed += 1
        if completed % 10 == 0 or completed == len(points):
            print(f"{suite}: {completed}/{len(points)}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--suite", choices=(*CORE, *EXTRAS, *ADDITIONS, "core", "extras", "additions", "all"), default="all",
    )
    parser.add_argument("--workers", type=int, default=min(16, os.cpu_count() or 1))
    parser.add_argument("--output", type=Path, default=DATA_DIR, help="dataset directory")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    suites = {
        "core": CORE, "extras": EXTRAS, "additions": ADDITIONS, "all": (*CORE, *EXTRAS, *ADDITIONS),
    }.get(args.suite, (args.suite,))
    experiments = plan()
    args.output.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        for suite in suites:
            run_suite(suite, experiments[suite], executor, args.output)


if __name__ == "__main__":
    main()
