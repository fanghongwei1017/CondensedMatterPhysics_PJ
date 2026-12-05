"""The analysis functions on synthetic data with known answers."""
import numpy as np
import pytest

from tc import analysis as A
from tc import plotting as P


def fake_marker_family(wc, nu, sizes, W, n=60, noise=0.08, seed=0):
    """Families like A.find returns, with cbar = F[(W - wc) L^(1/nu)] + noise, F a smooth decreasing function."""
    rng = np.random.default_rng(seed)
    fams = {}
    for L in sizes:
        x = (W - wc) * L ** (1.0 / nu)
        truth = 0.5 - 0.5 * np.tanh(0.25 * x)
        cbar = truth[:, None] + noise * rng.standard_normal((W.size, n))
        fams[L] = ({}, dict(W=W.copy(), cbar=cbar))
    return fams


def test_weighted_line_recovers_slope_and_error():
    x = np.array([0.0, 1.0, 2.0, 3.0])
    slope, err = A.weighted_line(x, 2.0 - 0.7 * x, np.full(4, 0.1))
    assert slope == pytest.approx(-0.7)
    assert err == pytest.approx(0.1 / np.sqrt(((x - x.mean()) ** 2).sum()))


def test_marker_stats_handles_missing_samples_and_single_samples():
    c = np.array([[1.0, np.nan, np.nan], [1.0, 2.0, 3.0]])
    st = A.marker_stats(dict(W=np.array([0.0, 1.0]), cbar=c))
    assert st["n"].tolist() == [1, 3] and st["mean"].tolist() == [1.0, 2.0]
    assert np.isnan(st["sem"][0]) and np.isnan(st["sd"][0])
    assert st["sd"][1] == pytest.approx(1.0) and st["sem"][1] == pytest.approx(1.0 / np.sqrt(3))


def test_scaling_fit_recovers_the_critical_point():
    W = np.arange(4.0, 8.01, 0.25)
    fams = fake_marker_family(6.2, 2.59, (16, 24, 32, 40), W)
    fit = A.scaling_fit(fams, 5.0, 7.5, order=3, B=200, grid=np.linspace(5.0, 7.5, 41))
    assert abs(fit["wc"] - 6.2) < 3 * fit["sd"] and fit["sd"] < 0.15
    assert fit["lo"] < fit["wc"] < fit["hi"] and fit["edge"] == 0.0
    assert 0.3 < fit["chi2"] / fit["dof"] < 2.0
    assert fit["F0"] == pytest.approx(0.5, abs=0.05)                      # value of the scaling function at the critical point
    again = A.scaling_fit(fams, 5.0, 7.5, order=3, B=200, grid=np.linspace(5.0, 7.5, 41))
    assert again["wc"] == fit["wc"] and again["sd"] == fit["sd"]          # fixed seed: reproducible
    bare = A.scaling_fit(fams, 5.0, 7.5, order=3, B=0, grid=np.linspace(5.0, 7.5, 41))
    assert bare["wc"] == fit["wc"] and bare["chi2"] == fit["chi2"]        # B = 0: the same fit without the bootstrap
    assert np.isnan(bare["sd"]) and np.isnan(bare["edge"])


def test_slope_zero_brackets_the_crossing():
    W = np.arange(5.0, 7.51, 0.25)
    fams = fake_marker_family(6.2, 2.59, (24, 32, 40), W, n=200, noise=0.04, seed=1)
    z = A.slope_zero(fams, 5.0, 7.5, B=300)
    assert z["bracket"][0] <= 6.2 <= z["bracket"][1] + 0.25 and abs(z["W"] - 6.2) < 0.25
    slopes = A.size_slopes(fams)
    assert slopes[0, 1] > 0 > slopes[-1, 1]                               # flows up below the transition, down above it


def test_born_integral():
    assert A.born_integral(2.2) == pytest.approx(0.40835, abs=2e-5)
    assert A.born_integral(50.0) == pytest.approx(1.0 / 50.0, rel=2e-3)   # d_z / |d|^2 -> 1/m for a large mass
    assert A.born_integral(-2.2) == pytest.approx(-A.born_integral(2.2))


def test_dos_fixed_bins_is_normalised_and_drops_bins_beyond_the_reach():
    rng = np.random.default_rng(3)
    n_states, rho0, k = 2000, 0.3, 40
    # levels with uniform density rho0 per state: the k nearest of N rho0 dE levels per unit energy
    ev = np.sort(np.abs(rng.uniform(-1, 1, size=(400, int(2 * n_states * rho0)))), axis=1)[:, :k]
    edges = np.geomspace(1e-3, 1.0, 13)
    rho, err, reach = A.dos_fixed_bins(ev * rng.choice([-1, 1], size=ev.shape), n_states, edges)
    filled = np.isfinite(rho)
    assert filled.any() and not filled.all() and np.all(edges[1:][filled] <= reach)
    assert np.allclose(rho[filled][-3:], rho0, rtol=0.1)
    assert A.level_spacing(rho, n_states) == pytest.approx(1.0 / (n_states * rho0), rel=0.1)


def test_ipr_exponent_on_power_law_data():
    rng = np.random.default_rng(4)
    fams = {}
    for L in (32, 48, 64):
        ev = np.sort(rng.uniform(-0.02, 0.02, size=(1, 50, 32)), axis=2) * (32 / L)   # the window shrinks with L
        ipr = L ** -1.3 * np.exp(0.2 * rng.standard_normal((1, 50, 32)))
        fams[L] = ({}, dict(W=np.array([7.0]), evals=ev, ipr=ipr))
    out = A.ipr_exponent(fams, 0, B=100)
    assert out["D2"] == pytest.approx(1.3, abs=0.05) and 0 < out["err"] < 0.05
    assert out["e0"] <= 0.02 * 32 / 64 and out["states"][0] < out["states"][-1] <= 50 * 32
    table = A.ipr_exponent_table(fams, "s0")
    assert len(table) == 1 and table[0]["W"] == 7.0
    assert table[0]["D2"] == out["D2"]                                    # the table uses the same window


def test_ipr_exponent_of_a_pair_of_sizes_in_a_given_window():
    rng = np.random.default_rng(5)
    fams = {}
    for L in (32, 48, 64):
        ev = np.sort(rng.uniform(-0.02, 0.02, size=(1, 50, 32)), axis=2) * (32 / L)
        ipr = L ** -1.3 * np.exp(0.2 * rng.standard_normal((1, 50, 32)))
        fams[L] = ({}, dict(W=np.array([7.0]), evals=ev, ipr=ipr))
    e0 = A.ipr_exponent(fams, 0, B=10)["e0"]
    pair = A.ipr_exponent(fams, 0, sizes=[48, 64], e0=e0, B=100)
    assert pair["e0"] == e0 and len(pair["typ"]) == 2
    assert pair["D2"] == pytest.approx(1.3, abs=0.1) and 0 < pair["err"] < 0.1
    wider = A.ipr_exponent(fams, 0, sizes=[32, 48], B=10)                  # without e0: the window of these two sizes
    assert wider["e0"] > e0
    low = A.lowest_level(fams[64][1]["evals"])
    assert low.shape == (1,) and 0 < low[0] < e0


def test_value_with_error_in_brackets():
    assert P.value_err(-0.9981, 0.0019) == "-0.998(2)"
    assert P.value_err(6.144, 0.093) == "6.14(9)"
    assert P.value_err(7.14, 0.196) == "7.1(2)"
    assert P.value_err(0.5, 0.096) == "0.5(1)"
