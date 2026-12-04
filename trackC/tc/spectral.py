"""Spectral diagnostics near the Fermi energy for periodic L x L samples.

For each disorder realisation the k eigenstates closest to E_F are obtained by sparse
shift-invert Lanczos (scipy.sparse.linalg.eigsh with sigma). From them:

    level-spacing ratio   r_n = min(s_n, s_{n+1}) / max(s_n, s_{n+1}),  s_n = E_{n+1} - E_n
                          <r> = 0.386 (Poisson, localised), 0.5996 (GUE, extended, no time reversal)
    inverse participation IPR = sum_r ( sum_alpha |psi_{r alpha}|^2 )^2
                          ~ L^-2 for extended states, L-independent for localised ones
    density of states     from the collected levels (see dos_near_fermi)

Particle-hole symmetry. For clean and sz-disordered samples sx H* sx = -H, so the spectrum
is symmetric about zero. At E_F = 0 the ratios must then be taken from one side only
(positive levels); gap_ratios(..., symmetric=True) does that.
"""
import numpy as np
import scipy.sparse.linalg as spla

from . import model

R_POISSON = 2 * np.log(2) - 1  # 0.3863
R_GUE = 0.5996  # numerical value for large matrices (Atas et al., PRL 110, 084101 (2013))
R_GOE = 0.5307


def lowest_states(L, m, V, kind, k=32, EF=0.0, shift=1e-7):
    """The k eigenpairs of the periodic sample closest to EF.

    Returns (E, ipr) sorted by energy. `shift` moves the shift-invert point slightly off EF
    so that an eigenvalue sitting exactly at EF cannot make the factorisation singular.
    """
    H = model.build_sparse(L, m, V, kind, pbc=True).tocsc()
    vals, vecs = spla.eigsh(H, k=k, sigma=EF + shift, which="LM")
    order = np.argsort(vals)
    vals, vecs = vals[order], vecs[:, order]
    p = np.abs(vecs[0::2]) ** 2 + np.abs(vecs[1::2]) ** 2  # weight per site, shape (L^2, k)
    p /= p.sum(axis=0, keepdims=True)
    return vals, (p ** 2).sum(axis=0)


def gap_ratios(levels, EF=0.0, symmetric=False):
    """Spacing ratios r_n of a set of levels (one sample).

    symmetric=True: use only levels above EF (for particle-hole symmetric spectra at EF = 0).
    """
    e = np.sort(np.asarray(levels, dtype=float))
    if symmetric:
        e = e[e > EF]
    s = np.diff(e)
    if s.size < 2:
        return np.empty(0)
    a, b = s[:-1], s[1:]
    hi = np.maximum(a, b)
    return np.where(hi > 0, np.minimum(a, b) / np.where(hi > 0, hi, 1.0), 0.0)


def dos_near_fermi(evals, n_states, EF=0.0, nbins=12):
    """Density of states per state near EF from 'k closest levels' data.

    evals: array (samples, k) of the levels closest to EF. Only |E - EF| below the smallest
    per-sample reach is used, so that keeping k levels per sample does not bias the histogram.
    Returns (bin centres (geometric), rho, rho_err, e_cut); rho is normalised such that the
    integral of rho over the whole band would be 1.
    """
    x = np.abs(np.asarray(evals, dtype=float) - EF)
    ns = x.shape[0]
    e_cut = x.max(axis=1).min()
    x = x[x < e_cut]
    lo = max(x.min(), e_cut * 1e-4)
    edges = np.geomspace(lo, e_cut, nbins + 1)
    counts, _ = np.histogram(x, bins=edges)
    width = 2.0 * np.diff(edges)  # both signs of E - EF
    rho = counts / (ns * n_states * width)
    err = np.sqrt(np.maximum(counts, 1)) / (ns * n_states * width)
    return np.sqrt(edges[:-1] * edges[1:]), rho, err, e_cut
