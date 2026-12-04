"""Convention tests for the Hamiltonian and the disorder sampler (CONVENTIONS.md, sections 1, 2, 4, 8)."""
import numpy as np
import pytest

from tc import model


def test_ty_contains_real_i_sigma_y():
    assert np.allclose(1j * model.SY, [[0, 1], [-1, 0]])
    assert np.allclose(model.TY, (model.SZ + np.array([[0, 1], [-1, 0]])) / 2)


@pytest.mark.parametrize("m", [2.2, -1.0])
def test_hopping_reproduces_bloch_hamiltonian(m):
    """Plane waves e^{ik.r} u must be mapped to e^{ik.r} H(k) u (fixes the Fourier convention)."""
    L = 6
    H = model.build_dense(L, m, np.zeros(L * L), "s0", pbc=True)
    x = np.repeat(np.arange(L), L)
    y = np.tile(np.arange(L), L)
    rng = np.random.default_rng(0)
    for nx in range(L):
        for ny in range(L):
            kx, ky = 2 * np.pi * nx / L, 2 * np.pi * ny / L
            u = rng.normal(size=2) + 1j * rng.normal(size=2)
            phase = np.exp(1j * (kx * x + ky * y))
            psi = np.kron(phase, u)
            expected = np.kron(phase, model.bloch_h(kx, ky, m) @ u)
            assert np.allclose(H @ psi, expected, atol=1e-12)


@pytest.mark.parametrize("kind", model.KINDS)
@pytest.mark.parametrize("pbc", [False, True])
def test_hermitian_and_matches_explicit_loops(kind, pbc):
    L, m, W = 4, 2.2, 3.0
    V = model.disorder(kind, W, 0, L)
    H = model.build_dense(L, m, V, kind, pbc=pbc)
    assert np.allclose(H, H.conj().T, atol=0)
    assert np.allclose(H, model.build_dense_loops(L, m, V, kind, pbc=pbc), atol=0)


@pytest.mark.parametrize("kind,expected", [("sz", True), ("s0", False), ("sx", False), ("sy", False)])
@pytest.mark.parametrize("pbc", [False, True])
def test_particle_hole_symmetry_only_for_sz(kind, expected, pbc):
    """sx H* sx = -H holds for the clean model and for sz disorder, and for nothing else."""
    L = 5
    V = model.disorder(kind, 4.0, 1, L)
    H = model.build_dense(L, 2.2, V, kind, pbc=pbc)
    C = np.kron(np.eye(L * L), model.SX)
    assert np.allclose(C @ H.conj() @ C, -H) == expected
    H0 = model.build_dense(L, 2.2, np.zeros(L * L), kind, pbc=pbc)
    assert np.allclose(C @ H0.conj() @ C, -H0)


def test_sz_spectrum_is_symmetric():
    L = 6
    E = np.linalg.eigvalsh(model.build_dense(L, 2.2, model.disorder("sz", 6.0, 0, L), "sz"))
    assert np.allclose(E, -E[::-1], atol=1e-10)


def test_disorder_sampler():
    L, W = 40, 6.0
    V = model.disorder("s0", W, 0, L)
    assert V.shape == (L * L,)
    assert V.min() >= -W / 2 and V.max() <= W / 2
    assert abs(V.var() - W ** 2 / 12) < 0.15 * W ** 2 / 12  # 1600 values: statistical error ~2 %
    assert abs(V.mean()) < 0.2
    # deterministic, and every entry of the seed matters (kind, W index, sample, size)
    assert np.array_equal(V, model.disorder("s0", W, 0, L))
    assert not np.allclose(V, model.disorder("sz", W, 0, L))
    assert not np.allclose(V, model.disorder("s0", W, 1, L))
    assert not np.allclose(V / W, model.disorder("s0", W + 0.25, 0, L) / (W + 0.25))
    assert not np.allclose(model.disorder("s0", W, 0, 8)[:16], model.disorder("s0", W, 0, 4))
    assert np.array_equal(model.disorder("sx", 0.0, 3, 5), np.zeros(25))


def test_seed_entropy_layout():
    assert model.seed_entropy("sz", 2.25, 7, 32) == [3, 1, 9, 7, 32]
    with pytest.raises(ValueError):
        model.w_index(0.3)


def test_clean_gap():
    """Gap of the clean model is 2 |m - 2| near m = 2 (0.4 at m = 2.2); it closes at k = (pi, pi)."""
    L = 8
    for m in (2.2, 1.8):
        E = np.linalg.eigvalsh(model.build_dense(L, m, np.zeros(L * L), "s0", pbc=True))
        assert np.isclose(np.abs(E).min(), abs(m - 2.0), atol=1e-12)


def test_kspace_chern_number_sign():
    assert np.isclose(model.chern_number_kspace(1.0), -1.0, atol=1e-8)
    assert np.isclose(model.chern_number_kspace(-1.0), +1.0, atol=1e-8)
    assert np.isclose(model.chern_number_kspace(1.8), -1.0, atol=1e-8)
    assert np.isclose(model.chern_number_kspace(2.2), 0.0, atol=1e-8)
    assert np.isclose(model.chern_number_kspace(-3.0), 0.0, atol=1e-8)
