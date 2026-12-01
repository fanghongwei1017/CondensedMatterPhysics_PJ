"""Compare the existing QWZ leads with particle-hole-symmetric metallic leads."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from .run_sweeps import DATA_DIR, Point, _filename, _metadata, _save

import numpy as np

from .strip_transport import DISORDER, StripTransport, random_field

SUITE = "review_contacts"
WIRE_HOP = 1.0


def wire_transport(point: Point) -> StripTransport:
    """At E=0 the retarded surface Green function is -i/|t| in each orbital."""
    if point.energy != 0:
        raise ValueError("The analytic contact in this comparison is defined at zero energy.")
    device = StripTransport(point.width, point.mass, point.energy, periodic_y=point.periodic_y,
                            sample_eta=point.sample_eta)
    identity = np.eye(point.width, dtype=complex)
    device.left = -1j * identity / WIRE_HOP
    device.right = device.left.copy()
    device.gamma_left = np.sqrt(2 / WIRE_HOP) * identity
    device.gamma_right = device.gamma_left.copy()
    return device


def evaluate(point: Point) -> tuple[np.ndarray, int]:
    device = wire_transport(point)
    logs = np.empty(point.count)
    for trial in range(point.count):
        field = random_field(point.length, point.width, point.strength, point.kind, trial)
        logs[trial] = device.log_conductance(field, point.kind)
    if not np.all(np.isfinite(logs)) or np.max(logs) > np.log(point.width + 1e-6):
        raise ArithmeticError(f"Nonphysical conductance in {point}")
    return logs, device.fallback_count


def kwant_wire_check(point: Point) -> float:
    import kwant

    from .clean_strip import SIGMA_Z, TX, TY

    width, length = point.width, point.length
    field = random_field(length, width, point.strength, point.kind, 0)
    lattice = kwant.lattice.square(norbs=2)
    sample = kwant.Builder()
    for x in range(length):
        for y in range(width):
            here = lattice(x, y)
            sample[here] = point.mass * SIGMA_Z + field[x, y] * DISORDER[point.kind] - 1j * point.sample_eta * np.eye(2)
            if x > 0:
                sample[here, lattice(x - 1, y)] = TX
            if y > 0:
                sample[here, lattice(x, y - 1)] = TY
        sample[lattice(x, 0), lattice(x, width - 1)] = TY
    left = kwant.Builder(kwant.TranslationalSymmetry((-1, 0)))
    for y in range(width):
        sample[lattice(-1, y)] = np.zeros((2, 2))
        sample[lattice(length, y)] = np.zeros((2, 2))
        sample[lattice(0, y), lattice(-1, y)] = TX
        sample[lattice(length, y), lattice(length - 1, y)] = TX
        left[lattice(0, y)] = np.zeros((2, 2))
        left[lattice(0, y), lattice(-1, y)] = WIRE_HOP * SIGMA_Z
    sample.attach_lead(left)
    sample.attach_lead(left.reversed())
    scattering = kwant.smatrix(sample.finalized(), energy=point.energy, check_hermiticity=False)
    return float(scattering.transmission(1, 0))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    points = [Point(width, 3 * width, 2.2, "sigmaz", 8.5, 64, periodic_y=True, lead_mass=0, lead_eta=0)
              for width in (20, 40, 60, 80)]
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    rows = []
    source_hash = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for point, (logs, fallbacks) in zip(points, pool.map(evaluate, points)):
            metadata = json.loads(_metadata(SUITE, [point]))
            metadata.update(lead_potential=0, lead_longitudinal="t*sigma_z", lead_transverse=0,
                            lead_interface="QWZ T_x", lead_surface="-i I / |t| at E=0", wire_hop=WIRE_HOP,
                            wire_script_sha256=source_hash)
            path = _filename(SUITE, point, DATA_DIR)
            _save(path, [point], json.dumps(metadata, sort_keys=True), logs[None, :], np.array([True]),
                  np.array([fallbacks]))
            baseline = _filename("bulk_size", point, DATA_DIR)
            with np.load(baseline, allow_pickle=False) as source:
                if not source["done"][0] or source["w"][0] != point.strength or source["n"][0] < point.count:
                    raise ValueError(f"Incomplete comparison data: {baseline.name}")
                logs_qwz = source["log_g"][0, :point.count]
            diff = logs - logs_qwz
            rows.append(dict(width=point.width, length=point.length, count=point.count, file=path.name,
                             qwz_file=baseline.name, typical_wire=np.exp(logs.mean()),
                             typical_qwz=np.exp(logs_qwz.mean()), log_sem_wire=logs.std(ddof=1) / np.sqrt(point.count),
                             log_sem_qwz=logs_qwz.std(ddof=1) / np.sqrt(point.count),
                             paired_log_difference=diff.mean(), paired_log_sem=diff.std(ddof=1) / np.sqrt(point.count),
                             sparse_fallbacks=fallbacks, kwant_g_trial_0="", rgf_g_trial_0=np.exp(logs[0])))
            print(f"M={point.width}: wire g_typ={np.exp(logs.mean()):.6g}", flush=True)
    rows[0]["kwant_g_trial_0"] = kwant_wire_check(points[0])
    with (DATA_DIR / "B_review_contacts_summary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    error = abs(rows[0]["kwant_g_trial_0"] - rows[0]["rgf_g_trial_0"])
    print(f"Wire contact Kwant comparison absolute difference: {error:.3g}", flush=True)
    if not np.isfinite(error) or error > 1e-7:
        raise ArithmeticError("The wire-contact model did not match the Kwant reference.")


if __name__ == "__main__":
    main()
