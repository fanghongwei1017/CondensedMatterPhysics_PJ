"""Tests of the periodic-boundary spectral diagnostics."""
import numpy as np

from tc import model, spectral


def test_lowest_states_match_dense_diagonalisation():
    L, m, W, k = 8, 2.2, 5.0, 12
    for kind in ("s0", "sz"):
        V = model.disorder(kind, W, 0, L)
        E_all, U = np.linalg.eigh(model.build_dense(L, m, V, kind, pbc=True))
        pick = np.sort(np.argsort(np.abs(E_all))[:k])
        E, ipr = spectral.lowest_states(L, m, V, kind, k=k)
        assert np.allclose(E, E_all[pick], atol=1e-9)
        p = np.abs(U[0::2, pick]) ** 2 + np.abs(U[1::2, pick]) ** 2
        assert np.allclose(ipr, (p ** 2).sum(axis=0), atol=1e-8)


def test_ipr_limits():
    L = 6
    V = model.disorder("s0", 30.0, 0, L)            # very strong disorder: states sit on few sites
    _, ipr = spectral.lowest_states(L, 2.2, V, "s0", k=6)
    assert np.all(ipr > 0.2) and np.all(ipr <= 1.0 + 1e-12)
    V = model.disorder("s0", 0.25, 0, L)            # nearly clean: spread over the sample
    _, ipr = spectral.lowest_states(L, 2.2, V, "s0", k=6)
    assert np.all(ipr < 5.0 / L ** 2)


def test_gap_ratios():
    r = spectral.gap_ratios([0.0, 1.0, 3.0, 4.0])   # spacings 1, 2, 1
    assert np.allclose(r, [0.5, 0.5])
    sym = np.array([-4.0, -3.0, -1.0, 1.0, 3.0, 4.0])
    assert np.allclose(spectral.gap_ratios(sym, symmetric=True), [0.5])
    assert spectral.gap_ratios([1.0, 2.0]).size == 0


def test_gap_ratio_statistics_of_random_matrices():
    rng = np.random.default_rng(0)
    n, reps = 200, 40
    r_gue, r_poi = [], []
    for _ in range(reps):
        a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        e = np.linalg.eigvalsh(a + a.conj().T)
        r_gue.append(spectral.gap_ratios(e[n // 4: 3 * n // 4]))
        r_poi.append(spectral.gap_ratios(rng.uniform(size=n)))
    assert abs(np.concatenate(r_gue).mean() - spectral.R_GUE) < 0.01
    assert abs(np.concatenate(r_poi).mean() - spectral.R_POISSON) < 0.01


def test_dos_normalisation_for_uniform_levels():
    rng = np.random.default_rng(1)
    ns, k, n_states = 400, 20, 1000
    # n_states levels uniform in [-1, 1]: rho = 1/2 per unit energy per state
    ev = np.empty((ns, k))
    for s in range(ns):
        e = rng.uniform(-1, 1, size=n_states)
        ev[s] = e[np.argsort(np.abs(e))[:k]]
    centres, rho, err, e_cut = spectral.dos_near_fermi(ev, n_states, nbins=4)
    assert np.all(np.abs(rho[1:] - 0.5) < 4 * err[1:] + 0.02)
