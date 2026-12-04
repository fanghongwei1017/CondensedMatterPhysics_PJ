"""Bianco-Resta local Chern marker for open L x L samples.

Definition (R. Bianco and R. Resta, Phys. Rev. B 84, 241106(R) (2011)):

    c(r) = -4 pi Im sum_alpha < r alpha | P x Q y P | r alpha >,     Q = 1 - P

with P the projector onto the occupied states (E < E_F). Its average over the bulk of a
large open sample tends to the Chern number C = (1 / 2 pi) int F of the occupied states;
summed over the whole open sample it vanishes identically.

Sign calibration on the clean model (see tests): m = +1 -> -1,  m = -1 -> +1,  |m| > 2 -> 0.

Evaluation in the occupied subspace. With U the N x n matrix of occupied eigenvectors,
P = U U^+, A = U^+ X U and B = U^+ Y U,

    Im diag(P x Q y P) = -Im diag(P x P y P)        (diag(P x y P) is real)
    c = 4 pi Im diag( U A B U^+ )

which needs only n x n and N x n products instead of N x N ones.
"""
import numpy as np
import scipy.linalg as sla


def site_coordinates(L, centred=True):
    """x and y of the 2 L^2 basis states (site index i = x * L + y, orbital innermost)."""
    x = np.repeat(np.arange(L, dtype=float), L)
    y = np.tile(np.arange(L, dtype=float), L)
    if centred:  # the marker does not depend on the origin; centring reduces round-off
        x -= (L - 1) / 2.0
        y -= (L - 1) / 2.0
    return np.repeat(x, 2), np.repeat(y, 2)


def occupied_states(H, EF=0.0):
    """Occupied eigenpairs of H (dense, complex Hermitian; H is OVERWRITTEN).

    Returns (E_occ, U_occ): the eigenvalues below EF in ascending order and their eigenvectors.
    Only this half of the spectrum is computed (LAPACK zheevr), which is about twice as fast
    as a full diagonalisation.
    """
    E, U = sla.eigh(H, overwrite_a=True, check_finite=False, driver="evr",
                    subset_by_value=(-np.inf, EF))
    return E, U


def local_marker(U, L):
    """Marker c(r) summed over the two orbitals, as an (L, L) array indexed [x, y]."""
    xs, ys = site_coordinates(L)
    Uh = U.conj().T
    A = Uh @ (xs[:, None] * U)
    B = Uh @ (ys[:, None] * U)
    M = U @ (A @ B)
    c = 4.0 * np.pi * np.einsum("ra,ra->r", M, U.conj()).imag
    return (c[0::2] + c[1::2]).reshape(L, L)


def local_marker_projector(H, L, EF=0.0):
    """Textbook form with explicit N x N projectors. Slow; used by the tests as a cross-check."""
    E, U = np.linalg.eigh(H)
    occ = U[:, E < EF]
    P = occ @ occ.conj().T
    Q = np.eye(P.shape[0]) - P
    xs, ys = site_coordinates(L, centred=False)
    PxQyP = (P * xs[None, :]) @ Q @ (ys[:, None] * P)
    c = -4.0 * np.pi * np.diag(PxQyP).imag
    return (c[0::2] + c[1::2]).reshape(L, L)


def ring_depth(L):
    """Depth of each site: 0 on the boundary, 1 on the next ring, ... (array (L, L))."""
    idx = np.arange(L)
    d1 = np.minimum(idx, L - 1 - idx)
    return np.minimum(d1[:, None], d1[None, :])


def ring_profile(c):
    """Average of the marker over the square ring at depth d = 0 .. L//2 - 1."""
    L = c.shape[0]
    depth = ring_depth(L)
    return np.array([c[depth == d].mean() for d in range(L // 2)])


def ring_sizes(L):
    depth = ring_depth(L)
    return np.array([(depth == d).sum() for d in range(L // 2)])


def bulk_margin(L, frac=0.5):
    return int(round(L * (1.0 - frac) / 2.0))


def bulk_average(c, frac=0.5):
    """Average over the central block of linear size frac * L (default: the central (L/2)^2 sites)."""
    L = c.shape[0]
    a = bulk_margin(L, frac)
    return float(c[a:L - a, a:L - a].mean())


def bulk_average_from_rings(ring, L, margin):
    """Central-block average rebuilt from stored ring profiles (last axis = depth).

    Lets the bulk region be changed after the run: margin = number of boundary rings left out.
    """
    n = ring_sizes(L).astype(float)
    w = np.where(np.arange(L // 2) >= margin, n, 0.0)
    return (np.asarray(ring) * w).sum(axis=-1) / w.sum()


def marker_sample(H, L, EF=0.0):
    """Full pipeline for one sample. Returns a dict with the map and scalar diagnostics."""
    E, U = occupied_states(H, EF)
    c = local_marker(U, L)
    return {
        "cmap": c,
        "cbar": bulk_average(c),
        "ring": ring_profile(c),
        "csum": float(c.sum()),            # must vanish: check of the whole evaluation
        "etop": float(EF - E[-1]),         # distance from E_F to the highest occupied level
        "nocc": int(U.shape[1]),
    }
