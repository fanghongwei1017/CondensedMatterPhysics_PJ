"""End-to-end test of the chunked run -> collect pipeline on a tiny parameter set."""
import os

import numpy as np

from tc import collecting, jobs, marker, model, spectral


def test_eigenvectors_from_subset_driver_are_orthonormal():
    L = 10
    H = model.build_dense(L, 2.2, model.disorder("s0", 6.0, 0, L), "s0")
    E_all = np.linalg.eigvalsh(H.copy())
    E, U = marker.occupied_states(H)
    assert U.shape[1] == (E_all < 0).sum()
    assert np.allclose(E, E_all[E_all < 0], atol=1e-10)
    assert np.abs(U.conj().T @ U - np.eye(U.shape[1])).max() < 1e-10


def test_marker_run_collect_roundtrip(tmp_path):
    blocks = [dict(kinds=["s0", "sz"], m=2.2, sizes=[8], W=[3.0, 4.25], samples=5)]
    root = str(tmp_path / "runs")
    tasks = jobs.make_tasks(blocks, "marker", "t", root, chunk_size=2, code_version="test")
    assert len(tasks) == 2 * 2 * 3                      # kinds x W x chunks (2 + 2 + 1 samples)
    assert [t["chunk"] for t in tasks] == sorted(t["chunk"] for t in tasks)
    for t in tasks[:-1]:                                # leave one chunk unfinished
        jobs.run_task(t)
    missing = tasks[-1]
    fam = os.path.dirname(tasks[0]["path"])
    path, params, arr = collecting.collect_family(fam, str(tmp_path / "out"))
    assert os.path.basename(path) == "C_marker_s0_m2.2_E0_L8.npz"
    assert params["boundary"] == "open" and params["W"] == [3.0, 4.25]

    p2, a2 = collecting.load(path)
    assert p2["code_version"] == "test" and p2["disorder"] == "s0"
    assert a2["cbar"].shape == (2, 5) and a2["ring"].shape == (2, 5, 4)
    assert a2["cmap_mean"].shape == (2, 8, 8) and a2["cmap_samples"].shape == (2, 2, 8, 8)
    # stored values equal a direct evaluation with the stored seeds
    iW, s = 1, 3
    assert a2["seeds"][iW, s].tolist() == [3, 0, 17, 3, 8]
    V = model.disorder("s0", 4.25, s, 8)
    res = marker.marker_sample(model.build_dense(8, 2.2, V, "s0"), 8)
    assert np.isclose(a2["cbar"][iW, s], res["cbar"], atol=1e-12)
    assert np.allclose(a2["cmap_samples"][iW, 0],
                       marker.marker_sample(model.build_dense(8, 2.2, model.disorder("s0", 4.25, 0, 8), "s0"), 8)["cmap"],
                       atol=1e-5)
    assert np.nanmax(np.abs(a2["csum"])) < 1e-9
    # the unfinished chunk shows up as missing samples of the other family
    fam_missing = os.path.dirname(missing["path"])
    _, _, a3 = collecting.collect_family(fam_missing, str(tmp_path / "out"))
    iW_missing = sorted({t["W"] for t in tasks}).index(missing["W"])
    assert a3["nsamp"][iW_missing] == 5 - (missing["s1"] - missing["s0"])
    assert np.isnan(a3["cbar"][iW_missing, missing["s0"]:missing["s1"]]).all()
    assert (a3["seeds"][iW_missing, missing["s0"]:missing["s1"]] == -1).all()
    mean, sem = collecting.mean_sem(a3["cbar"])
    assert np.isfinite(mean).all() and np.isfinite(sem).all()


def test_first_round_cap_reuses_whole_chunks(tmp_path):
    """A capped first round must write the same chunk files as the full run (cap rounded up to chunks)."""
    blocks = [dict(kinds=["s0"], m=2.2, sizes=[6], W=[0.0, 3.0], samples=12)]
    root = str(tmp_path)
    full = jobs.make_tasks(blocks, "marker", "t", root, chunk_size=5)
    capped = jobs.make_tasks(blocks, "marker", "t", root, chunk_size=5, max_samples=3)
    as_set = lambda tasks: {(t["path"], t["s0"], t["s1"]) for t in tasks}
    assert as_set(capped) <= as_set(full)
    assert {(t["s0"], t["s1"]) for t in capped if t["W"] == 3.0} == {(0, 5)}
    assert [(t["s0"], t["s1"]) for t in full if t["W"] == 0.0] == [(0, 1)]       # the clean sample is unique
    # a cap above the preset changes nothing
    assert as_set(jobs.make_tasks(blocks, "marker", "t", root, chunk_size=5, max_samples=99)) == as_set(full)


def test_short_chunk_is_not_mistaken_for_a_finished_one(tmp_path):
    """--samples 7 leaves a 2-sample chunk; a later full run must redo that chunk instead of skipping it."""
    from tc import runner
    blocks = [dict(kinds=["s0"], m=2.2, sizes=[6], W=[3.0], samples=10)]
    root = str(tmp_path)
    short = jobs.make_tasks(blocks, "marker", "t", root, chunk_size=5, samples=7)   # chunks (0,5) and (5,7)
    for t in short:
        jobs.run_task(t)
    full = jobs.make_tasks(blocks, "marker", "t", root, chunk_size=5)               # chunks (0,5) and (5,10)
    assert [runner.is_done(t) for t in full] == [True, False]
    assert all(runner.is_done(t) for t in short)
    jobs.run_task(full[1])
    assert all(runner.is_done(t) for t in full)
    _, _, arr = collecting.collect_family(os.path.dirname(full[0]["path"]), str(tmp_path / "out"))
    assert arr["nsamp"].tolist() == [10] and np.isfinite(arr["cbar"]).all()
    # a truncated file counts as not done
    with open(full[0]["path"], "wb") as f:
        f.write(b"broken")
    assert not runner.is_done(full[0])


def test_spectral_run_collect_roundtrip(tmp_path):
    blocks = [dict(kinds=["sz"], m=2.2, sizes=[8], W=[0.0, 6.0], samples=3, k=8)]
    root = str(tmp_path / "runs")
    tasks = jobs.make_tasks(blocks, "spec", "t", root, chunk_size=2, code_version="test")
    assert all(t["W"] > 0 for t in tasks)               # W = 0 is skipped (degenerate clean spectrum)
    for t in tasks:
        jobs.run_task(t)
    path, params, arr = collecting.collect_family(os.path.dirname(tasks[0]["path"]), str(tmp_path / "out"))
    assert os.path.basename(path) == "C_spec_sz_m2.2_E0_L8pbc.npz"
    assert params["boundary"] == "periodic" and params["k"] == 8
    assert arr["evals"].shape == (1, 3, 8) and arr["ipr"].shape == (1, 3, 8)
    # particle-hole symmetric spectrum: the 8 levels closest to zero come in +-E pairs
    e = arr["evals"][0, 0]
    assert np.allclose(np.sort(e), -np.sort(e)[::-1], atol=1e-8)
    assert spectral.gap_ratios(e, symmetric=True).size == 2
