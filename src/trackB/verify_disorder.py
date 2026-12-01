"""Cross-check disordered QWZ realizations against Kwant and the full-slice RGF."""

from __future__ import annotations

import argparse
import csv

import kwant
import numpy as np

from .clean_strip import (
    CHECK_MASSES, DEFAULT_LEAD_ETA, IDENTITY_2, TX, clean_conductance, end_to_end_green,
    lead_self_energies, slice_hamiltonian, transmission,
)
from .run_sweeps import DATA_DIR
from .strip_transport import DISORDER, SAMPLE_ETA, StripTransport, random_field
from .verify_kwant import AGREEMENT_TOLERANCE, build_system


def dense_conductance(
    field: np.ndarray, kind: str, mass: float, energy: float, sample_eta: float,
    periodic: bool, lead_mass: float = 2, *, engine: StripTransport | None = None,
    lead_eta: float = DEFAULT_LEAD_ETA,
) -> float:
    """Compute directly in the A, B basis, without the rank-M Dyson update."""
    length, width = field.shape
    sample = slice_hamiltonian(width, mass, periodic_y=periodic)
    hopping = np.kron(np.eye(width), TX)
    if periodic:
        # Use the same exact Fourier contacts, then undo their y permutation.
        # This comparison isolates the sample recursion. Kwant checks the contacts too.
        if engine is None:
            engine = StripTransport(width, mass, energy, periodic_y=True, lead_mass=lead_mass, lead_eta=lead_eta)
        undo = np.argsort(engine.order)
        projector_u = TX @ TX.conj().T
        projector_v = TX.conj().T @ TX
        left = np.kron(engine.left[np.ix_(undo, undo)], projector_u)
        right = np.kron(engine.right[np.ix_(undo, undo)], projector_v)
    else:
        lead = slice_hamiltonian(width, lead_mass, -1)
        left, right = lead_self_energies(lead, hopping, energy, lead_eta)
    layers = [sample + np.kron(np.diag(row), DISORDER[kind]) for row in field]
    across = end_to_end_green(layers, hopping, energy + 1j * sample_eta, left, right)
    return transmission(across, left, right)


def comparison(
    width: int, length: int, mass: float, energy: float, sample_eta: float,
    periodic: bool, kind: str, strength: float, trial: int, lead_eta: float = DEFAULT_LEAD_ETA,
) -> dict:
    field = random_field(length, width, strength, kind, trial)
    engine = StripTransport(width, mass, energy, sample_eta=sample_eta, periodic_y=periodic, lead_eta=lead_eta)
    if strength == 0 and not periodic and sample_eta == 0:
        rgf = clean_conductance(width, length, mass, energy, lead_eta)
    else:
        rgf = engine.conductance(field, kind)
    onsite = field[..., None, None] * DISORDER[kind] - 1j * sample_eta * IDENTITY_2
    device = build_system(width, length, mass, periodic_y=periodic, onsite_delta=onsite)
    kwant_s = kwant.smatrix(device, energy, check_hermiticity=(sample_eta == 0))
    kwant_value = kwant_s.transmission(1, 0)
    dense = dense_conductance(field, kind, mass, energy, sample_eta, periodic, engine=engine, lead_eta=lead_eta)
    return dict(
        M=width, L=length, m=mass, E_F=energy, eta_sample=sample_eta, eta_lead=lead_eta,
        boundary="periodic" if periodic else "open", D=kind, W=strength, realization=trial,
        rgf=rgf, kwant=kwant_value, dense=dense, abs_delta_kwant=abs(rgf - kwant_value),
        abs_delta_dense=abs(rgf - dense), num_incoming=kwant_s.num_propagating(0),
        used_sparse_fallback=bool(engine.fallback_count), kwant_version=kwant.__version__,
    )


def write_results(filename: str, results: list[dict]) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    with (DATA_DIR / filename).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)


def verify_additions() -> None:
    cases = [
        (80, 240, 2.2, 0, SAMPLE_ETA, True, "sigmaz", 8.5, 0),
        (80, 240, 2.2, 0, SAMPLE_ETA, True, "sigma0", 8.5, 0),
        (40, 120, 1.8, 0, SAMPLE_ETA, False, "sigmax", 2.1, 0),
    ]
    results = [comparison(*case) for case in cases]
    errors = np.array([row["abs_delta_kwant"] for row in results])
    if not np.all(np.isfinite(errors)) or errors.max() > 1e-6:
        raise ArithmeticError(f"Added scan disagrees with Kwant: {errors}")
    write_results("B_added_Kwant_check.csv", results)
    print(f"{len(results)} added cases, max |RGF-Kwant| = {errors.max():.4g}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--additions", action="store_true", help="check samples from the added scans")
    if parser.parse_args().additions:
        verify_additions()
        return
    cases = [(40, 120, m, 0, 0, False, "sigma0", 0, 0) for m in (*CHECK_MASSES, 1.9)]
    cases.extend(
        (8, 11, 2.2, energy, 0, periodic, kind, 4, trial)
        for periodic in (False, True) for kind in DISORDER
        for energy, trial in ((0, 0), (0.032, 1), (0.032, 2))
    )
    cases.extend(
        (20, 60, 2.2, energy, eta, periodic, "sigmaz", 8.5, trial)
        for periodic in (False, True) for eta in (0, SAMPLE_ETA)
        for energy, trial in ((0, 0), (0.001, 1), (0, 2))
    )
    cases.extend((
        (40, 120, 2.2, 0, SAMPLE_ETA, True, "sigmaz", 4, 0),
        (40, 120, 2.2, 0, SAMPLE_ETA, True, "sigmaz", 6, 120),
        (40, 120, 2.2, -0.3, SAMPLE_ETA, False, "orbital_a", 5, 0, 1e-11),
    ))
    results = [comparison(*case) for case in cases]
    deltas = np.array([(row["abs_delta_kwant"], row["abs_delta_dense"]) for row in results])
    # The full-slice cross-check can accumulate more roundoff at zero energy.
    uses_sparse = np.array([row["used_sparse_fallback"] for row in results])
    dense_check = deltas[~uses_sparse, 1].max()
    if not np.isfinite(deltas).all() or deltas[:, 0].max() > AGREEMENT_TOLERANCE or dense_check > 1e-7:
        raise ArithmeticError(f"Kwant/full-slice comparison failed: {deltas.max(axis=0)}")
    write_results("B_Kwant_check.csv", results)
    dirty = np.array([row["W"] > 0 for row in results])
    print(f"{len(results)} cases, max |RGF-Kwant| = {deltas[:, 0].max():.4g}")
    print(f"{dirty.sum()} disordered cases, max |RGF-Kwant| = {deltas[dirty, 0].max():.4g}")
    print(f"Max |RGF-full slice| before any sparse rescue = {dense_check:.4g}")
    print(f"Sparse-rescued cases checked against Kwant: {uses_sparse.sum()}")


if __name__ == "__main__":
    main()
