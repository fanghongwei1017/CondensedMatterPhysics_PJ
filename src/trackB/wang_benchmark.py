"""Reproduce selected points of Wang et al., PRB 104, 184201 (2021)."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np

from .clean_strip import SIGMA_X, SIGMA_Y, SIGMA_Z, end_to_end_green, transmission
from .run_sweeps import DATA_DIR

PAPER_T = 0.6
PAPER_DELTA = 1.0
WIRE_HOP = 0.5  # In energy units of H_paper/2; contact coupling equals wire hopping.
ETA = 1e-8
MASS_AND_DISORDER = ((1, 10), (3, 6), (3, 12), (3, 24))  # (mu/t, W_paper)
WIDTHS = (16, 32, 48, 64)


def benchmark(job: tuple[int, int, int, int]) -> None:
    width, mu_over_t, paper_w, count = job
    mass = mu_over_t * PAPER_T / 2
    strength = paper_w / 2
    tx = (PAPER_T * SIGMA_Z + 1j * PAPER_DELTA * SIGMA_X) / 2
    ty = (PAPER_T * SIGMA_Z + 1j * PAPER_DELTA * SIGMA_Y) / 2
    transverse = np.kron(np.eye(width, k=-1), ty)
    transverse[:2, -2:] = ty
    base_layer = np.kron(np.eye(width), mass * SIGMA_Z) + transverse + transverse.conj().T
    # A semi-infinite nearest-neighbor wire at E=0 has g_surface=-i/t_lead.
    contact = -1j * WIRE_HOP * np.eye(2 * width)
    hopping = np.kron(np.eye(width), tx)
    values = np.empty(count)
    for trial in range(count):
        seed = np.random.SeedSequence([10, mu_over_t, paper_w, trial])
        field = np.random.default_rng(seed).uniform(-strength / 2, strength / 2, (width, width))
        layers = np.repeat(base_layer[None, :, :], width, axis=0)
        diagonals = np.arange(0, 2 * width, 2)
        layers[:, diagonals, diagonals] += field
        layers[:, diagonals + 1, diagonals + 1] -= field
        across = end_to_end_green(layers, hopping, 1j * ETA, contact, contact)
        values[trial] = transmission(across, contact, contact)
    if not np.all(np.isfinite(values) & (values > 0) & (values <= 2 * width)):
        raise ArithmeticError(f"Nonphysical thermal transmission in {job}")
    path = DATA_DIR / f"B_wang_mu{mu_over_t}_W{paper_w}_M{width}_pbc.npz"
    point = dict(
        width=width, length=width, mass=mass, kind="sigmaz", strength=paper_w,
        energy=0, count=count, periodic_y=True, mu_over_t=mu_over_t, sample_eta=ETA,
    )
    source = Path(__file__)
    digest = hashlib.sha256(source.read_bytes() + source.with_name("clean_strip.py").read_bytes())
    metadata = json.dumps(dict(
        suite="wang", unit="pi^2 k_B^2 T/(6h)", paper_t=PAPER_T, paper_delta=PAPER_DELTA,
        paper_W=paper_w, normalized_W=strength, wire_hopping=WIRE_HOP,
        numpy=np.__version__, seed="SeedSequence([10, mu_over_t, W_paper, realization])",
        transport_sha256=digest.hexdigest(), points=[point],
    ), sort_keys=True)
    with path.with_suffix(".npz.tmp").open("wb") as handle:
        np.savez_compressed(
            handle, metadata=metadata, g=values[None, :], log_g=np.log(values[None, :]),
            done=[True], w=[paper_w], n=[count], realization=np.arange(count),
        )
    path.with_suffix(".npz.tmp").replace(path)
    standard_error = values.std(ddof=1) / np.sqrt(count)
    print(f"mu/t={mu_over_t} W_paper={paper_w} M={width}: {values.mean():.5g} ± {standard_error:.2g}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--count", type=int, default=160)
    args = parser.parse_args()
    if args.workers < 1 or args.count < 2:
        parser.error("Use at least two realizations and one worker.")
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    jobs = [(width, mu, w, args.count) for mu, w in MASS_AND_DISORDER for width in WIDTHS]
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        list(executor.map(benchmark, jobs))


if __name__ == "__main__":
    main()
