"""Map the left-injected bond current of the paired TAI strip and cylinder."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from .clean_strip import DEFAULT_LEAD_ETA, SIGMA_Z, TX, TY, ComplexMatrix, slice_hamiltonian
from .plot_results import FIG_DIR
from .run_sweeps import DATA_DIR
from .strip_transport import StripTransport, random_field


def left_injected_amplitudes(
    field: np.ndarray, contacts: StripTransport,
) -> tuple[ComplexMatrix, float]:
    """Return the full sample response to the source Gamma_L**(1/2)."""
    length, width = field.shape
    reorder = np.argsort(contacts.order)
    order = np.ix_(reorder, reorder)
    u = np.array([[1], [1j]]) / np.sqrt(2)
    v = u.conj()
    layer = slice_hamiltonian(width, contacts.mass, periodic_y=contacts.periodic_y)
    forward_hop = sparse.kron(sparse.eye(width), TX)
    shift = sparse.diags(np.ones(length - 1), -1)
    forward_term = sparse.kron(shift, forward_hop)
    left_endpoint = sparse.diags([1.0] + [0.0] * (length - 1))
    right_endpoint = sparse.diags([0.0] * (length - 1) + [1.0])
    # Keep the sample energy real to test steady-state current conservation.
    inverse = (
        sparse.kron(sparse.eye(length), contacts.energy * np.eye(2 * width) - layer)
        - sparse.kron(sparse.diags(field.ravel()), SIGMA_Z)
        - forward_term - forward_term.conj().T
        - sparse.kron(left_endpoint, np.kron(contacts.left[order], u @ u.conj().T))
        - sparse.kron(right_endpoint, np.kron(contacts.right[order], v @ v.conj().T))
    )
    source = np.zeros((length * width * 2, width), dtype=complex, order="F")
    source[:2 * width] = np.kron(contacts.gamma_left[order], u)
    amplitudes = splu(inverse.tocsc()).solve(source).reshape(length, width, 2, width)
    outgoing = (amplitudes[-1, :, 0] + 1j * amplitudes[-1, :, 1]) / np.sqrt(2)
    conductance = np.linalg.norm(contacts.gamma_right[order] @ outgoing) ** 2
    return amplitudes, float(conductance)


def bond_currents(amplitudes: ComplexMatrix, periodic: bool) -> tuple[np.ndarray, np.ndarray]:
    """Return currents oriented along +x and +y, summed over source columns."""
    longitudinal = 2 * np.einsum(
        "xyia,ij,xyja->xy", amplitudes[1:].conj(), TX, amplitudes[:-1], optimize=True,
    ).imag
    transverse = 2 * np.einsum(
        "xyia,ij,xyja->xy", np.roll(amplitudes, -1, axis=1).conj(), TY, amplitudes, optimize=True,
    ).imag
    if not periodic:
        transverse[:, -1] = 0
    return longitudinal, transverse


def gather_result(field: np.ndarray, mass: float, periodic: bool) -> dict:
    length, width = field.shape
    contacts = StripTransport(width, mass, 0, periodic_y=periodic, sample_eta=0)
    amplitudes, caroli = left_injected_amplitudes(field, contacts)
    jx, jy = bond_currents(amplitudes, periodic)
    flux = jx.sum(axis=1)
    divergence = jx[1:] - jx[:-1] + jy[1:-1] - np.roll(jy[1:-1], 1, axis=1)
    max_divergence = np.max(np.abs(divergence))
    max_flux_error = np.max(np.abs(flux - caroli))
    exit_relative_error = abs(flux[-1] / caroli - 1)
    if max(max_divergence, max_flux_error) > 1e-10 or exit_relative_error > 1e-8:
        raise ArithmeticError("Bond currents do not match the continuity and exit-flux checks.")
    center = jx[length // 4:3 * length // 4]
    edge_rows = 4
    edge_abs = (np.abs(center[:, :edge_rows]).sum() + np.abs(center[:, -edge_rows:]).sum())
    return dict(
        jx=jx,
        jy=jy,
        flux=flux,
        caroli=caroli,
        rgf_caroli=contacts.conductance(field, "sigmaz"),
        max_flux_error=max_flux_error,
        exit_flux=flux[-1],
        exit_relative_error=exit_relative_error,
        max_divergence=max_divergence,
        central_lower_signed_flux=center[:, :edge_rows].sum(axis=1).mean(),
        central_upper_signed_flux=center[:, -edge_rows:].sum(axis=1).mean(),
        central_edge_abs_fraction=edge_abs / np.abs(center).sum(),
    )


def draw_maps(results: list[dict], length: int, width: int) -> None:
    plt.style.use(Path(__file__).with_name("t04_transport.mplstyle"))
    limit = max(float(np.max(np.abs(result["jx"]))) for result in results)
    norm = mpl.colors.SymLogNorm(linthresh=1e-6, linscale=0.7, vmin=-limit, vmax=limit)
    fig, axes = plt.subplots(2, 1, figsize=(6.8, 4.35), sharex=True, layout="constrained")
    for ax, result, label in zip(axes, results, ("(a) Open strip", "(b) Cylinder")):
        im = ax.imshow(
            result["jx"].T, origin="lower", aspect="auto", interpolation="nearest",
            extent=(0, length - 1, -0.5, width - 0.5), cmap="RdBu_r", norm=norm,
        )
        g = result["caroli"]
        mantissa, exponent = f"{g:.2e}".split("e")
        amount = f"{g:.6f}" if g > 0.1 else rf"{mantissa}\times10^{{{int(exponent)}}}"
        ax.set_title(rf"{label}  $g={amount}$", loc="left", fontsize=11)
        ax.set_ylabel("Transverse site $y$")
        ax.set_yticks((0, 10, 20, 30, 39))
        ax.tick_params(labelsize=9)
    axes[-1].set_xlabel(r"Longitudinal bond midpoint $x+1/2$")
    axes[-1].set_xticks((0, 20, 40, 60, 80, 100, 119))
    bar = fig.colorbar(im, ax=axes, pad=0.03, ticks=(-1, -1e-3, -1e-6, 0, 1e-6, 1e-3, 1))
    bar.set_label(r"$J_x$ (rightward positive, common scale)", fontsize=9)
    bar.ax.tick_params(labelsize=8)
    fig.savefig(FIG_DIR / "B-review-current.pdf")
    fig.savefig(FIG_DIR / "B-review-current.png", dpi=250)
    plt.close(fig)


def main() -> None:
    width, length, mass, strength, realization = 40, 120, 2.2, 4, 0
    field = random_field(length, width, strength, "sigmaz", realization)
    results = [gather_result(field, mass, periodic) for periodic in (False, True)]
    metadata = dict(
        M=width, L=length, m=mass, E_F=0, D="sigmaz", W=strength, realization=realization,
        boundary_order=["open", "periodic"], eta_sample=0, eta_lead=DEFAULT_LEAD_ETA,
        seed="SeedSequence([2, 1, 4000, 0])", source="G^R Gamma_L**(1/2)",
        central_bond_left_index=[length // 4, 3 * length // 4 - 1], edge_rows_per_side=4,
    )
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    arrays = {key: np.array([result[key] for result in results]) for key in results[0]}
    np.savez_compressed(
        DATA_DIR / "B_review_current.npz", metadata=json.dumps(metadata), field=field, **arrays,
    )
    draw_maps(results, length, width)
    for boundary, result in zip(metadata["boundary_order"], results):
        print(boundary)
        for key in result:
            if np.isscalar(result[key]):
                print(f"  {key}: {result[key]:.12g}")


if __name__ == "__main__":
    main()
