"""Two-terminal transport through a clean QWZ strip (B-1)."""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from math import isfinite

import numpy as np
from numpy.typing import NDArray

ComplexMatrix = NDArray[np.complex128]

IDENTITY_2 = np.eye(2, dtype=complex)
SIGMA_X = np.array([[0, 1], [1, 0]], dtype=complex)
SIGMA_Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
SIGMA_Z = np.array([[1, 0], [0, -1]], dtype=complex)
TX = (SIGMA_Z + 1j * SIGMA_X) / 2
TY = (SIGMA_Z + 1j * SIGMA_Y) / 2

LEAD_MASS = 2.0
LEAD_POTENTIAL = -1.0
# At M=40 and E=0 the lead is at a mode threshold, where eta convergence is slow.
DEFAULT_LEAD_ETA = 1e-12
CHECK_MASSES = (1.0, 1.8, 2.2)


def slice_hamiltonian(
    width: int, mass: float, potential: float = 0.0, *, periodic_y: bool = False,
) -> ComplexMatrix:
    """Build one x-slice in the order (y0 A, y0 B, y1 A, y1 B, ...)."""
    onsite = np.kron(np.eye(width), mass * SIGMA_Z + potential * IDENTITY_2)
    # Lower block diagonal: H[y + 1, y] = TY. The adjoint is the reverse hop.
    transverse = np.kron(np.eye(width, k=-1), TY)
    if periodic_y:
        if width < 3:
            raise ValueError("Periodic strips require at least three sites across y.")
        transverse[:2, -2:] = TY
    return onsite + transverse + transverse.conj().T


def surface_green(
    layer: ComplexMatrix,
    outward_hop: ComplexMatrix,
    energy: float,
    eta: float = DEFAULT_LEAD_ETA,
    *,
    tolerance: float = 1e-12,
    max_steps: int = 200,
) -> ComplexMatrix:
    """Eliminate alternating lead layers to obtain g^r at its surface.

    Number layers 0, 1, ... from the contact into the lead. outward_hop
    is H[1, 0], mapping the amplitude on layer 0 to layer 1.
    """
    identity = np.eye(layer.shape[0], dtype=complex)
    z_identity = (energy + 1j * eta) * identity
    surface = layer.copy()
    bulk = layer.copy()
    alpha = outward_hop.conj().T
    beta = outward_hop

    for _ in range(max_steps):
        bulk_green = np.linalg.solve(z_identity - bulk, identity)
        surface_shift = alpha @ bulk_green @ beta
        bulk = bulk + surface_shift + beta @ bulk_green @ alpha
        surface = surface + surface_shift
        alpha, beta = alpha @ bulk_green @ alpha, beta @ bulk_green @ beta
        if max(np.linalg.norm(alpha, ord=np.inf), np.linalg.norm(beta, ord=np.inf)) < tolerance:
            return np.linalg.solve(z_identity - surface, identity)

    raise RuntimeError("The lead surface Green function did not converge.")


def lead_self_energies(
    layer: ComplexMatrix,
    forward_hop: ComplexMatrix,
    energy: float,
    eta: float = DEFAULT_LEAD_ETA,
) -> tuple[ComplexMatrix, ComplexMatrix]:
    """Fold the left and right semi-infinite leads onto the sample ends."""
    backward_hop = forward_hop.conj().T
    left_surface = surface_green(layer, backward_hop, energy, eta)
    right_surface = surface_green(layer, forward_hop, energy, eta)
    left = forward_hop @ left_surface @ backward_hop
    right = backward_hop @ right_surface @ forward_hop
    return left, right


def end_to_end_green(
    slices: Sequence[ComplexMatrix],
    forward_hop: ComplexMatrix,
    energy: complex,
    left: ComplexMatrix,
    right: ComplexMatrix,
) -> ComplexMatrix:
    """Return G^r[last, first] by appending sample slices from left to right."""
    identity = np.eye(forward_hop.shape[0], dtype=complex)
    energy_identity = energy * identity
    backward_hop = forward_hop.conj().T

    first_inverse = energy_identity - slices[0] - left
    if len(slices) == 1:
        first_inverse -= right
    edge_green = np.linalg.solve(first_inverse, identity)
    across = edge_green

    for index, layer in enumerate(slices[1:], start=1):
        inverse = energy_identity - layer - forward_hop @ edge_green @ backward_hop
        if index == len(slices) - 1:
            inverse -= right
        edge_green = np.linalg.solve(inverse, identity)
        across = edge_green @ forward_hop @ across

    return across


def transmission(across: ComplexMatrix, left: ComplexMatrix, right: ComplexMatrix) -> float:
    """Convert the end-to-end Green function to the dimensionless G/(e²/h)."""
    gamma_left = 1j * (left - left.conj().T)
    gamma_right = 1j * (right - right.conj().T)
    return float(np.trace(gamma_right @ across @ gamma_left @ across.conj().T).real)


def clean_conductance(
    width: int,
    length: int,
    mass: float,
    energy: float = 0.0,
    eta: float = DEFAULT_LEAD_ETA,
) -> float:
    sample_layer = slice_hamiltonian(width, mass)
    lead_layer = slice_hamiltonian(width, LEAD_MASS, LEAD_POTENTIAL)
    forward_hop = np.kron(np.eye(width), TX)
    left, right = lead_self_energies(lead_layer, forward_hop, energy, eta)
    across = end_to_end_green([sample_layer] * length, forward_hop, energy, left, right)
    return transmission(across, left, right)


def arguments(description: str) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--width", type=int, default=40, help="number of sites across y")
    parser.add_argument("--length", type=int, help="number of x-slices (default: 3 times width)")
    parser.add_argument("--mass", type=float, action="append", help="sample m; repeat to compare")
    parser.add_argument("--energy", type=float, default=0.0, help="Fermi energy")
    parser.add_argument("--lead-eta", type=float, default=DEFAULT_LEAD_ETA, help="positive lead broadening")
    args = parser.parse_args()
    if args.length is None:
        args.length = 3 * args.width
    if args.mass is None:
        args.mass = CHECK_MASSES
    if args.width < 1 or args.length < 1:
        parser.error("width and length must be positive")
    if not all(isfinite(value) for value in (*args.mass, args.energy, args.lead_eta)):
        parser.error("mass, energy and lead broadening must be finite")
    if args.lead_eta <= 0:
        parser.error("lead broadening must be positive")
    return args


def main() -> None:
    args = arguments(__doc__)
    print(f"W=0 | M={args.width} | L={args.length} | E_F={args.energy:g} | eta_lead={args.lead_eta:g}")
    print(f"Leads: m_lead={LEAD_MASS:g}, U_lead={LEAD_POTENTIAL:g}")
    print("     m          g = G/(e^2/h)")
    for mass in args.mass:
        value = clean_conductance(args.width, args.length, mass, args.energy, args.lead_eta)
        print(f"{mass:6g}          {value:.12g}")


if __name__ == "__main__":
    main()
