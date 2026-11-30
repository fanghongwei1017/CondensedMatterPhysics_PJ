"""Bootstrap the finite-device winding midpoint and compare nested twist meshes.

Run at the repository root in the t04-b-transport environment. Each sampled
W and disorder kind has its own RNG stream. At fixed M the saved means, second
moments and counts of Q=-1 determine the empirical Bernoulli distributions.
The bootstrap intervals describe sampling at the given W grid only.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path

import numpy as np


DATA = Path(__file__).resolve().parents[1] / "data" / "trackB"
SAMPLE_COUNT = 60
BOOTSTRAP_COUNT = 50_000
BOOTSTRAP_SEED = 20261130


def save_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def half_points(strengths, values):
    """Interpolate the first half crossing of each row on the recorded W grid."""
    lo = values[:, :-1]
    hi = values[:, 1:]
    crossed = ((lo - 0.5) * (hi - 0.5) <= 0) & (lo != hi)
    if not np.all(crossed.any(axis=1)):
        raise ValueError("W grid does not bracket the half point in all replicates")
    col = np.argmax(crossed, axis=1)
    row = np.arange(len(values))
    frac = (0.5 - lo[row, col]) / (hi[row, col] - lo[row, col])
    return strengths[col] + frac * (strengths[col + 1] - strengths[col])


def midpoint_bootstrap():
    summary = json.loads((DATA / "B_topology_proof.json").read_text(encoding="utf-8"))
    scan = summary["winding_scan"]
    rows = []
    for size in (16, 24, 32):
        estimates, draws = {}, {}
        for kind_index, kind in enumerate(("sigma0", "sigmaz")):
            sub = sorted((r for r in scan if r["kind"] == kind and r["size"] == size),
                         key=lambda r: r["strength"])
            w = np.array([r["strength"] for r in sub])
            p = np.array([r["prob_minus1"] for r in sub])
            mean = np.array([r["mean_q"] for r in sub])
            se = np.array([r["sem_q"] for r in sub])
            # E[Q^2]=P(Q=-1) implies that every other observed Q equals zero.
            second_moment = mean**2 + (SAMPLE_COUNT - 1) * se**2
            if not (np.allclose(second_moment, p) and np.allclose(mean, -p)
                    and np.allclose(SAMPLE_COUNT * p, np.rint(SAMPLE_COUNT * p))):
                raise ValueError("Aggregates are inconsistent with binary windings")
            rng = np.random.default_rng([BOOTSTRAP_SEED, size, kind_index])
            samples = rng.binomial(SAMPLE_COUNT, p, size=(BOOTSTRAP_COUNT, len(p)))
            draws[kind] = half_points(w, samples / SAMPLE_COUNT)
            estimates[kind] = half_points(w, p[None, :])[0]
            if not np.isclose(estimates[kind], summary["half_crossings"][kind][str(size)]):
                raise ValueError("Half-point estimator differs from the original scan")
        draws["sigmaz_minus_sigma0"] = draws["sigmaz"] - draws["sigma0"]
        estimates["sigmaz_minus_sigma0"] = estimates["sigmaz"] - estimates["sigma0"]
        for group, values in draws.items():
            ci_lo, ci_hi = np.percentile(values, [2.5, 97.5])
            rows.append(dict(width=size, group=group, estimate=estimates[group],
                             ci95_lo=ci_lo, ci95_hi=ci_hi, n_per_point=SAMPLE_COUNT,
                             bootstrap_draws=BOOTSTRAP_COUNT, seed=BOOTSTRAP_SEED))
    save_csv(DATA / "B_journal_winding_midpoints.csv", rows)


def twist_check(task):
    from .review_topology_proof import reflection_det_rgf
    from .strip_transport import DISORDER, random_field

    kind, width, strength, realization, sign = task
    field = random_field(width, width, strength, kind, realization)
    angles = 2.0 * np.pi * np.arange(96) / 96
    dets = np.array([reflection_det_rgf(field, DISORDER[kind], 2.2, phi) for phi in angles])
    if not np.all(np.isfinite(dets)) or np.min(np.abs(dets)) == 0.0:
        raise ArithmeticError("Reflection determinant is zero or nonfinite at a sampled angle")
    rows = []
    for count in (24, 48, 96):
        vals = dets[:: 96 // count]
        increments = np.angle(np.roll(vals, -1) / vals)
        q = int(round(sign * np.sum(increments) / (2.0 * np.pi)))
        rows.append(dict(width=width, kind=kind, strength=strength, realization=realization,
                         twist_count=count, winding=q, min_abs_det=float(min(abs(vals))),
                         max_abs_phase_step=float(max(abs(increments)))))
    return rows


def nested_mesh_audit(workers):
    from .clean_strip import IDENTITY_2
    from .review_topology_proof import winding_number

    raw = winding_number(np.zeros((16, 16)), IDENTITY_2, 1.5)
    if abs(raw) != 1:
        raise ValueError("Clean calibration does not have unit winding")
    sign = -raw
    # Use the first eight recorded realizations of the nearest sampled W
    # to each M=32 half crossing, without preselecting by their windings.
    tasks = [(kind, 32, strength, realization, sign)
             for kind, strength in (("sigma0", 2.60), ("sigmaz", 2.68))
             for realization in range(500, 508)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = [row for group in pool.map(twist_check, tasks) for row in group]
    save_csv(DATA / "B_journal_winding_mesh.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--bootstrap-only", action="store_true")
    args = parser.parse_args()
    midpoint_bootstrap()
    if not args.bootstrap_only:
        nested_mesh_audit(args.workers)
