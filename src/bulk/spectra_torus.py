"""Low-energy spectrum of the disordered two-band QWZ torus (one BLAS thread)."""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, eigsh, splu

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "bulk"
MASS = 2.2
LIMIT = 0.08
CHANNELS = ("sigma0", "sigmaz")


def torus(side):
    identity = sparse.eye(side, format="csr")
    shift = sparse.csr_matrix((np.ones(side), ((np.arange(side) + 1) % side,
                                               np.arange(side))), shape=(side, side))
    sx = np.array([[0, 1], [1, 0]])
    sy = np.array([[0, -1j], [1j, 0]])
    sz = np.diag([1.0, -1.0])
    forward = sparse.kron(sparse.kron(shift, identity), (sz + 1j * sx) / 2)
    forward += sparse.kron(sparse.kron(identity, shift), (sz + 1j * sy) / 2)
    clean = forward + forward.conj().T + sparse.kron(sparse.eye(side**2), MASS * sz)
    clean = clean.tocsc()
    clean.eliminate_zeros()
    return clean


def hamiltonian(clean, side, channel, strength, realization):
    # Pair the scalar and mass channels at each size, strength and realization.
    rng = np.random.default_rng(np.random.SeedSequence([60419, side, int(100*strength), realization]))
    field = rng.uniform(-strength / 2, strength / 2, side**2)
    amplitudes = np.array([1, 1]) if channel == "sigma0" else np.array([1, -1])
    return clean + sparse.diags(np.outer(field, amplitudes).ravel(), format="csc")


def central_states(matrix, k):
    solver = splu(matrix)
    inverse = LinearOperator(matrix.shape, matvec=solver.solve, dtype=complex)
    rng = np.random.default_rng(127)
    start = rng.normal(size=matrix.shape[0]) + 1j*rng.normal(size=matrix.shape[0])
    while True:
        values, vectors = eigsh(matrix, k=k, sigma=0, which="LM", OPinv=inverse,
                                tol=1e-10, v0=start)
        # A converged level outside the target interval on both sides guards
        # against truncating either side of the DOS histogram.
        if values.min() < -LIMIT and values.max() > LIMIT:
            break
        k = min(k*2, matrix.shape[0]-2)
    choose = np.abs(values) <= LIMIT
    choose[np.argmin(np.abs(values))] = True  # retain the nearest state for IPR even in a gap
    energies = values[choose]
    vectors = vectors[:, choose]
    residual = np.max(np.linalg.norm(matrix @ vectors - vectors * energies, axis=0))
    if residual > 1e-7:
        raise ArithmeticError(f"unconverged eigenpairs: {residual}")
    probability = np.abs(vectors.reshape((-1, 2, len(energies))))**2
    ipr = (probability.sum(axis=1)**2).sum(axis=0)
    return energies, ipr, residual


def validate():
    side = 6
    clean = torus(side)
    k = np.arange(side)*2*np.pi/side
    kx, ky = np.meshgrid(k, k)
    bands = np.sqrt(np.sin(kx)**2 + np.sin(ky)**2 + (MASS+np.cos(kx)+np.cos(ky))**2).ravel()
    np.testing.assert_allclose(np.linalg.eigvalsh(clean.toarray()), np.sort(np.r_[-bands,bands]), atol=1e-11)
    for channel in CHANNELS:
        matrix = hamiltonian(clean, side, channel, 8.5, 0)
        ref = np.linalg.eigvalsh(matrix.toarray())
        if channel == "sigmaz":
            np.testing.assert_allclose(ref, -ref[::-1], atol=1e-11)
        found, _, _ = central_states(matrix, 8)
        np.testing.assert_allclose(np.sort(found[np.abs(found) <= LIMIT]),
                                   ref[np.abs(ref) <= LIMIT], atol=1e-10)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", type=int, nargs="+", default=[16, 24, 32])
    parser.add_argument("--samples", type=int, default=32)
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True, parents=True)
    validate()
    for side in args.sizes:
        clean = torus(side)
        for strength in (4.0, 5.0, 8.5):
            for channel in CHANNELS:
                dest = OUT / f"spectra_L{side}_W{strength:g}_{channel}.csv"
                tmp = dest.with_suffix(".tmp")
                with tmp.open("w", newline="") as handle:
                    writer = csv.writer(handle)
                    writer.writerow(["sample", "energy", "ipr", "residual_max"])
                    for rep in range(args.samples):
                        matrix = hamiltonian(clean, side, channel, strength, rep)
                        density_guess = 0.23 if strength == 8.5 else 0.08
                        k = max(10, int(2*LIMIT*side**2*density_guess)+8)
                        energies, ipr, residual = central_states(matrix, k)
                        writer.writerows((rep, energy, participation, residual)
                                         for energy, participation in zip(energies, ipr))
                tmp.replace(dest)
                print(dest.name, flush=True)


if __name__ == "__main__":
    main()
