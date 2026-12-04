"""Tests of the local Chern marker: sign and normalisation, sum rule, two independent evaluations."""
import numpy as np
import pytest

from tc import marker, model


def clean_marker(L, m):
    H = model.build_dense(L, m, np.zeros(L * L), "s0")
    return marker.marker_sample(H, L)


@pytest.mark.parametrize("m", [1.0, -1.0, 3.0, -3.0])
def test_clean_bulk_value_equals_kspace_chern_number(m):
    res = clean_marker(16, m)
    assert abs(res["cbar"] - model.chern_number_kspace(m)) < 2e-3
    assert abs(res["csum"]) < 1e-8  # the marker sums to zero over an open sample
    assert res["nocc"] == 16 * 16   # half filling


def test_clean_calibration_signs():
    assert clean_marker(16, +1.0)["cbar"] < -0.99
    assert clean_marker(16, -1.0)["cbar"] > +0.99
    assert abs(clean_marker(16, 2.2)["cbar"]) < 0.05  # trivial side, small gap 0.4


@pytest.mark.parametrize("kind", ["s0", "sz", "sx", "sy"])
def test_subspace_form_equals_projector_form(kind):
    L, m, W = 8, 2.2, 4.0
    V = model.disorder(kind, W, 0, L)
    c_ref = marker.local_marker_projector(model.build_dense(L, m, V, kind), L)
    E, U = marker.occupied_states(model.build_dense(L, m, V, kind))
    c = marker.local_marker(U, L)
    assert np.allclose(c, c_ref, atol=1e-10)
    assert abs(c.sum()) < 1e-9


def test_rings_reproduce_bulk_average():
    L = 12
    V = model.disorder("s0", 4.0, 0, L)
    res = marker.marker_sample(model.build_dense(L, 2.2, V, "s0"), L)
    assert marker.ring_sizes(L).sum() == L * L
    rebuilt = marker.bulk_average_from_rings(res["ring"], L, marker.bulk_margin(L))
    assert np.isclose(rebuilt, res["cbar"], atol=1e-12)
    assert np.isclose(marker.bulk_average_from_rings(res["ring"], L, 0), res["csum"] / L ** 2, atol=1e-12)


def test_c4_equivalence_of_sx_and_sy():
    """A 90-degree rotation maps sx disorder onto sy disorder: same V rotated gives the rotated marker."""
    L, m, W = 8, 2.2, 4.0
    V = model.disorder("sx", W, 0, L).reshape(L, L)          # V[x, y]
    cx = marker.marker_sample(model.build_dense(L, m, V.ravel(), "sx"), L)["cmap"]
    found = False
    for k in range(4):                                         # one of the four rotations must match
        Vr = np.rot90(V, k)
        cy = marker.marker_sample(model.build_dense(L, m, Vr.ravel(), "sy"), L)["cmap"]
        if np.allclose(np.rot90(cx, k), cy, atol=1e-9):
            found = True
    assert found
