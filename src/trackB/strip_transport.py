"""RGF for QWZ strips with site disorder and open or periodic y boundaries."""

from __future__ import annotations

from math import exp, log, pi
import warnings

import numpy as np
from scipy import sparse
from scipy.linalg import LinAlgWarning, solve, solve_banded
from scipy.sparse.linalg import splu

from .clean_strip import (
    DEFAULT_LEAD_ETA, IDENTITY_2, LEAD_MASS, LEAD_POTENTIAL,
    SIGMA_X, SIGMA_Y, SIGMA_Z, TX, ComplexMatrix,
    lead_self_energies, slice_hamiltonian,
)

DISORDER = {
    "sigma0": IDENTITY_2, "sigmaz": SIGMA_Z, "sigmax": SIGMA_X, "sigmay": SIGMA_Y,
    "orbital_a": (IDENTITY_2 + SIGMA_Z) / 2,
}
SEED_LINE = 2
SAMPLE_ETA = 1e-8


def random_field(
    length: int, width: int, strength: float, kind: str, realization: int,
) -> np.ndarray:
    """Use a fixed integer W index in units of 0.001, also across experiment suites."""
    strength_index = round(strength * 1000)
    disorder_index = tuple(DISORDER).index(kind)
    seed = np.random.SeedSequence([SEED_LINE, disorder_index, strength_index, realization])
    return np.random.default_rng(seed).uniform(-strength / 2, strength / 2, (length, width))


def _orbital_blocks(g: ComplexMatrix) -> tuple[ComplexMatrix, ...]:
    """Return UU, VV, VU, UV components in the y-Pauli eigenbasis.

    T_x = |u><v|, with u=(1,i)/sqrt(2) and v=(1,-i)/sqrt(2).
    Site indices are interleaved A,B on input.
    """
    aa, ab = g[0::2, 0::2], g[0::2, 1::2]
    ba, bb = g[1::2, 0::2], g[1::2, 1::2]
    even = aa + bb
    odd = 1j * (ab - ba)
    difference = aa - bb
    mixing = 1j * (ab + ba)
    return (even + odd) / 2, (even - odd) / 2, (difference + mixing) / 2, (difference - mixing) / 2


def _retarded_root(a: np.ndarray, b: np.ndarray, dz: np.ndarray) -> np.ndarray:
    """Boundary self-energy of one alternating two-orbital chain.

    The root solves a*s**2 - (a*b - dz**2 + 1)*s + b = 0. Taking
    the root with negative imaginary part implements the outgoing boundary.
    """
    trace = a * b - dz**2 + 1
    discriminant = np.sqrt(trace**2 - 4 * a * b)
    plus, minus = trace + discriminant, trace - discriminant
    large = np.where(np.abs(plus) >= np.abs(minus), plus, minus)
    first, second = large / (2 * a), 2 * b / large
    return np.where(first.imag < second.imag, first, second)


def _periodic_contacts(
    y_order: np.ndarray, energy: float, eta: float, mass: float, potential: float,
) -> tuple[ComplexMatrix, ComplexMatrix]:
    """Resolve a periodic lead by transverse Fourier modes, including at thresholds."""
    width = len(y_order)
    ky = 2 * pi * np.arange(width) / width
    a = (energy - potential + 1j * eta) - np.sin(ky)
    b = (energy - potential + 1j * eta) + np.sin(ky)
    dz = mass + np.cos(ky)
    fourier = np.exp(1j * np.outer(y_order, ky)) / np.sqrt(width)
    left = (fourier * _retarded_root(b, a, dz)) @ fourier.conj().T
    right = (fourier * _retarded_root(a, b, dz)) @ fourier.conj().T
    return left, right


def _gamma_sqrt(sigma: ComplexMatrix) -> ComplexMatrix:
    gamma = 1j * (sigma - sigma.conj().T)
    eigenvalues, eigenvectors = np.linalg.eigh(gamma)
    if eigenvalues[0] < -1e-6:
        raise ValueError("The lead linewidth is not positive semidefinite.")
    return (eigenvectors * np.sqrt(eigenvalues.clip(min=0))) @ eigenvectors.conj().T


class StripTransport:
    """Cache contacts and a banded slice model for many disorder realizations."""

    def __init__(
        self,
        width: int,
        mass: float,
        energy: float,
        *,
        periodic_y: bool = False,
        lead_mass: float = LEAD_MASS,
        lead_potential: float = LEAD_POTENTIAL,
        lead_eta: float = DEFAULT_LEAD_ETA,
        sample_eta: float = SAMPLE_ETA,
    ) -> None:
        self.width = width
        self.mass = mass
        self.energy = energy
        self.periodic_y = periodic_y
        self.fallback_count = 0
        self.half_eye = np.eye(width, dtype=complex)
        self.eye = np.eye(2 * width, dtype=complex)
        # An alternating order makes every nearest-neighbor edge of a ring
        # a short-range band entry, including the bond across the y seam.
        if periodic_y:
            self.order = np.array([0] + [
                distance if step % 2 else width - distance
                for step in range(1, width) for distance in [(step + 1) // 2]
            ])
        else:
            self.order = np.arange(width)
        reorder = np.column_stack((2 * self.order, 2 * self.order + 1)).ravel()
        layer = slice_hamiltonian(width, mass, periodic_y=periodic_y)
        layer = layer[np.ix_(reorder, reorder)]
        self.z_minus_layer = (energy + 1j * sample_eta) * self.eye - layer
        row, col = np.nonzero(self.z_minus_layer)
        self.bandwidth = min(5 if periodic_y else 3, 2 * width - 1)
        self.band = np.zeros((2 * self.bandwidth + 1, 2 * width), dtype=complex)
        self.band[self.bandwidth + row - col, col] = self.z_minus_layer[row, col]
        if periodic_y:
            self.left, self.right = _periodic_contacts(
                self.order, energy, lead_eta, lead_mass, lead_potential,
            )
        else:
            hopping = np.kron(np.eye(width), TX)
            lead = slice_hamiltonian(width, lead_mass, lead_potential)
            left, right = lead_self_energies(lead, hopping, energy, lead_eta)
            self.left = _orbital_blocks(left)[0]
            self.right = _orbital_blocks(right)[1]
        self.gamma_left = _gamma_sqrt(self.left)
        self.gamma_right = _gamma_sqrt(self.right)

    def _slice_response(
        self,
        potential: np.ndarray,
        matrix: ComplexMatrix,
        left: ComplexMatrix,
        last: bool,
    ) -> tuple[ComplexMatrix, ComplexMatrix]:
        band = self.band.copy()
        middle = self.bandwidth
        band[middle, 0::2] -= potential * matrix[0, 0]
        band[middle, 1::2] -= potential * matrix[1, 1]
        band[middle - 1, 1::2] -= potential * matrix[0, 1]
        band[middle + 1, 0::2] -= potential * matrix[1, 0]
        try:
            isolated = solve_banded(
                (middle, middle), band, self.eye, overwrite_ab=True, check_finite=False,
            )
        except np.linalg.LinAlgError:
            return self._dense_slice(potential, matrix, left, last)
        if np.abs(isolated).max() > 1e7:
            return self._dense_slice(potential, matrix, left, last)

        au, bv, cross, cross_back = _orbital_blocks(isolated)
        # Rank-M Dyson update at the left face. Only the VU and VV
        # blocks of the resulting slice can feed into the next column.
        correction = self.half_eye - left @ au
        dressed_cross = solve(correction.T, cross.T, check_finite=False).T
        dressed_tail = bv + (dressed_cross @ left) @ cross_back
        if last:
            dressed_cross = solve(
                self.half_eye - dressed_tail @ self.right, dressed_cross, check_finite=False,
            )
        return dressed_tail, dressed_cross

    def _dense_slice(
        self, potential: np.ndarray, matrix: ComplexMatrix, left: ComplexMatrix, last: bool,
    ) -> tuple[ComplexMatrix, ComplexMatrix]:
        """Eliminate a slice directly if its isolated resolvent is nearly singular."""
        inverse = self.z_minus_layer.copy()
        for y, offset in enumerate(potential):
            onsite = slice(2 * y, 2 * y + 2)
            inverse[onsite, onsite] -= offset * matrix
        projector_u = np.array([[1, -1j], [1j, 1]]) / 2
        projector_v = projector_u.conj()
        inverse -= np.kron(left, projector_u)
        if last:
            inverse -= np.kron(self.right, projector_v)
        _, tail, across, _ = _orbital_blocks(solve(inverse, self.eye, check_finite=False))
        return tail, across

    def log_conductance(self, field: np.ndarray, kind: str) -> float:
        """Return log(g) before exponentiation so very small g remains measurable."""
        if field.ndim != 2 or field.shape[1] != self.width or not len(field):
            raise ValueError("Use a nonempty field of shape (length, width).")
        disorder_matrix = DISORDER[kind]
        ordered_field = field[:, self.order]
        # Large intermediate pivots can cancel when a slice is appended. Pivot
        # the whole device only for these rare realizations.
        with warnings.catch_warnings():
            warnings.simplefilter("error", LinAlgWarning)
            try:
                return self._recursive_log_conductance(ordered_field, disorder_matrix)
            except (LinAlgWarning, np.linalg.LinAlgError, ArithmeticError):
                self.fallback_count += 1
        return self._sparse_log_conductance(ordered_field, disorder_matrix)

    def _recursive_log_conductance(self, field: np.ndarray, disorder_matrix: ComplexMatrix) -> float:
        amplitude = self.half_eye
        left = self.left
        log_scale = 0.0
        for index, row in enumerate(field):
            last = index == len(field) - 1
            left, cross = self._slice_response(row, disorder_matrix, left, last)
            amplitude = cross @ amplitude
            scale = np.abs(amplitude).max()
            if scale == 0:
                return -np.inf
            if scale < 1e-80 or scale > 1e80:
                amplitude /= scale
                log_scale += log(scale)
        weighted = self.gamma_right @ amplitude @ self.gamma_left
        norm = np.linalg.norm(weighted)
        if norm == 0:
            return -np.inf
        if not np.isfinite(norm):
            raise ArithmeticError("The recursive end-to-end propagator diverged.")
        return 2 * (log(norm) + log_scale)

    def _sparse_log_conductance(self, field: np.ndarray, disorder_matrix: ComplexMatrix) -> float:
        """Pivot the full sparse resolvent, preserving the same contacts and eta."""
        length = len(field)
        orbitals = 2 * self.width
        kronecker = sparse.kron
        inverse = kronecker(sparse.eye(length), sparse.csc_matrix(self.z_minus_layer))
        diagonal = sparse.diags(field.ravel())
        inverse -= kronecker(diagonal, sparse.csc_matrix(disorder_matrix))
        if length > 1:
            column_shift = sparse.diags(np.ones(length - 1), -1, shape=(length, length))
            hop = kronecker(column_shift, kronecker(sparse.eye(self.width), TX))
            inverse = inverse - hop - hop.conjugate().T

        left_mask, right_mask = np.zeros(length), np.zeros(length)
        left_mask[0], right_mask[-1] = 1, 1
        u = np.array([[1], [1j]]) / np.sqrt(2)
        v = u.conj()
        inverse -= kronecker(sparse.diags(left_mask), np.kron(self.left, u @ u.conj().T))
        inverse -= kronecker(sparse.diags(right_mask), np.kron(self.right, v @ v.conj().T))
        source = np.zeros((length * orbitals, self.width), dtype=complex, order="F")
        source[:orbitals] = np.kron(self.gamma_left, u)
        endpoint = splu(inverse.tocsc()).solve(source)[-orbitals:]
        outgoing = (endpoint[0::2] + 1j * endpoint[1::2]) / np.sqrt(2)
        norm = np.linalg.norm(self.gamma_right @ outgoing)
        if not np.isfinite(norm):
            raise ArithmeticError("The sparse end-to-end propagator diverged.")
        return 2 * log(norm) if norm > 0 else -np.inf

    def conductance(self, field: np.ndarray, kind: str) -> float:
        return exp(self.log_conductance(field, kind))
