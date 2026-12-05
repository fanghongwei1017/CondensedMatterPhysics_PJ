"""Sharing the samples of a run between machines: the split into rounds and the merge of their results."""
import os
import shutil
import zipfile

import numpy as np
import pytest

from tc import collecting, jobs, merging
from tc.presets import MARKER_PRESETS, SPECTRAL_PRESETS

PER_SAMPLE = {"marker": ("seeds", "cbar", "csum", "etop", "nocc", "ring"), "spec": ("seeds", "evals", "ipr")}


def as_set(tasks):
    return {(t["path"], t["s0"], t["s1"]) for t in tasks}


@pytest.mark.parametrize("quantity,preset,chunk", [("marker", "main", 5), ("marker", "bench", 5), ("marker", "sy", 5),
                                                   ("spec", "main", 10), ("marker", "quick", 5), ("spec", "quick", 10)])
@pytest.mark.parametrize("boundary", [20, 3, 7, 50])
def test_the_two_rounds_share_the_run_without_overlap(quantity, preset, chunk, boundary):
    blocks = (MARKER_PRESETS if quantity == "marker" else SPECTRAL_PRESETS)[preset]
    full = jobs.make_tasks(blocks, quantity, preset, "root", chunk)
    first = jobs.make_tasks(blocks, quantity, preset, "root", chunk, max_samples=boundary)
    rest = jobs.make_tasks(blocks, quantity, preset, "root", chunk, from_sample=boundary)
    assert not as_set(first) & as_set(rest)
    assert as_set(first) | as_set(rest) == as_set(full)
    assert all(t["W"] > 0 for t in rest)                      # the unique clean sample belongs to the first round
    edge = -(-boundary // chunk) * chunk                      # both limits are rounded up to the same chunk boundary
    assert all(t["s1"] <= edge for t in first) and all(t["s0"] >= edge for t in rest)
    assert all(t["n_maps"] == 0 for t in rest)                # single-sample maps are stored with chunk 0 only


def test_production_round_two_holds_the_expected_number_of_samples():
    count = lambda tasks: sum(t["s1"] - t["s0"] for t in tasks)
    main = jobs.make_tasks(MARKER_PRESETS["main"], "marker", "main", "root", 5, from_sample=20)
    assert count(main) == (28 + 28 + 11) * 3 * 30            # s0, sz on 28 and sx on 11 disordered W, three sizes
    bench = jobs.make_tasks(MARKER_PRESETS["bench"], "marker", "bench", "root", 5, from_sample=20)
    assert count(bench) == 9 * (3 * 80 + 30)
    spec = jobs.make_tasks(SPECTRAL_PRESETS["main"], "spec", "main", "root", 10, from_sample=20)
    assert count(spec) == 2 * 3 * 25 * 80
    # every point gets its next chunk before any point gets a later one, small sizes first
    assert [t["chunk"] for t in main] == sorted(t["chunk"] for t in main) and main[0]["chunk"] == 4


def run_and_collect(blocks, quantity, root, out, chunk, collect_range=(0, None), **select):
    tasks = jobs.make_tasks(blocks, quantity, "t", str(root), chunk, code_version="test", **select)
    for t in tasks:
        jobs.run_task(t)
    files = {}
    for fam in sorted({os.path.dirname(t["path"]) for t in tasks}):
        res = collecting.collect_family(fam, str(out), first=collect_range[0], stop=collect_range[1])
        if res is not None:
            files[os.path.basename(res[0])] = res[0]
    return files


def assert_same_data(path_a, path_b, quantity):
    pa, a = collecting.load(path_a)
    pb, b = collecting.load(path_b)
    assert a["W"].tolist() == b["W"].tolist() and a["nsamp"].tolist() == b["nsamp"].tolist()
    assert pa["W"] == pb["W"] and pa["samples"] == pb["samples"]
    if quantity == "marker":
        assert a["cmap_nsamp"].tolist() == b["cmap_nsamp"].tolist() == a["nsamp"].tolist()
    for key in PER_SAMPLE[quantity]:
        assert a[key].shape == b[key].shape, key
        if quantity == "marker" or key == "seeds":
            assert np.array_equal(a[key], b[key], equal_nan=True), key   # same machine: bit for bit
        else:  # the sparse solver starts from a random vector: equal up to round-off only
            assert np.allclose(a[key], b[key], rtol=0, atol=1e-9, equal_nan=True), key
    if quantity == "marker":
        assert np.array_equal(a["cmap_samples"], b["cmap_samples"], equal_nan=True)
        assert np.allclose(a["cmap_mean"], b["cmap_mean"], rtol=0, atol=2e-6)       # stored in single precision


MARKER_BLOCKS = [dict(kinds=["s0", "sz"], m=2.2, sizes=[8], W=[0.0, 3.0, 6.0], samples=7)]
SPEC_BLOCKS = [dict(kinds=["sz"], m=2.2, sizes=[8], W=[3.0, 6.0], samples=7, k=8)]


@pytest.mark.parametrize("quantity,blocks", [("marker", MARKER_BLOCKS), ("spec", SPEC_BLOCKS)])
def test_merged_rounds_equal_the_single_machine_run(tmp_path, quantity, blocks):
    whole = run_and_collect(blocks, quantity, tmp_path / "whole", tmp_path / "whole_out", 2)
    one = run_and_collect(blocks, quantity, tmp_path / "m1", tmp_path / "r1", 2, max_samples=4)
    two = run_and_collect(blocks, quantity, tmp_path / "m2", tmp_path / "r2", 2, from_sample=4)
    assert set(one) == set(two) == set(whole)
    _, a2 = collecting.load(next(iter(two.values())))
    assert (a2["seeds"][:, :4] == -1).all() and a2["nsamp"].tolist() == [3] * a2["W"].size   # samples 4, 5, 6 only
    if quantity == "marker":
        assert 0.0 not in a2["W"] and a2["cmap_samples"].shape[1] == 0

    results = merging.merge_sources([str(tmp_path / "r1"), str(tmp_path / "r2")], str(tmp_path / "merged"))
    assert [r["name"] for r in results] == sorted(whole)
    assert all(r["overlap"] == 0 for r in results)
    for name, path in whole.items():
        assert_same_data(path, str(tmp_path / "merged" / name), quantity)
    params, _ = collecting.load(str(tmp_path / "merged" / sorted(whole)[0]))
    assert params["merged_from"] == ["r1", "r2"] and "sample_range" not in params
    # the order of the sources does not matter
    merging.merge_sources([str(tmp_path / "r2"), str(tmp_path / "r1")], str(tmp_path / "merged_swapped"))
    for name, path in whole.items():
        assert_same_data(path, str(tmp_path / "merged_swapped" / name), quantity)


def test_merge_reads_zips_and_restricted_collections(tmp_path):
    """One run directory holding everything, exported as two non-overlapping shares (zips), merges back exactly."""
    whole = run_and_collect(MARKER_BLOCKS, "marker", tmp_path / "runs", tmp_path / "whole_out", 2)
    fams = sorted(d for d in (tmp_path / "runs").rglob("C_*") if d.is_dir())
    for label, span in (("round1", (0, 4)), ("round2only", (4, None))):
        for fam in fams:
            collecting.collect_family(str(fam), str(tmp_path / label), first=span[0], stop=span[1])
        with zipfile.ZipFile(tmp_path / f"{label}.zip", "w") as z:
            for p in sorted((tmp_path / label).glob("C_*.npz")):
                z.write(p, f"{label}/{p.name}")                # a folder inside the archive is tolerated
            z.writestr("run_info.json", '{"plan": "t", "sample_range": [%d, %s]}' % (span[0], "null" if span[1] is None else span[1]))
            if label == "round2only":                          # the recomputed reference slice is not data
                first = sorted((tmp_path / "round1").glob("C_*.npz"))[0]
                z.write(first, f"acceptance/{first.name}")
    assert merging.run_info(str(tmp_path / "round2only.zip")) == {"plan": "t", "sample_range": [4, None]}
    assert set(merging.list_source(str(tmp_path / "round2only.zip"))) == set(whole)
    p1, a1 = collecting.load(str(tmp_path / "round1" / sorted(whole)[0]))
    assert p1["sample_range"] == [0, 4] and a1["nsamp"].tolist() == [1, 4, 4]
    results = merging.merge_sources([str(tmp_path / "round1.zip"), str(tmp_path / "round2only.zip")],
                                    str(tmp_path / "merged"))
    assert len(results) == 2
    for name, path in whole.items():
        assert_same_data(path, str(tmp_path / "merged" / name), "marker")


def test_overlapping_sources_are_checked_and_conflicts_stop_the_merge(tmp_path):
    whole = run_and_collect(MARKER_BLOCKS, "marker", tmp_path / "runs", tmp_path / "whole_out", 2)
    name = sorted(whole)[0]
    fam = next(d for d in (tmp_path / "runs").rglob(name[:-4]) if d.is_dir())
    part = lambda label, first, stop: collecting.collect_family(str(fam), str(tmp_path / label), first=first, stop=stop)[0]
    r1, r2 = part("r1", 0, 4), part("r2", 4, None)

    # a source that already contains another one: the larger one wins, the common samples are compared
    res = merging.merge_sources([str(tmp_path / "r1"), str(tmp_path / "whole_out")], str(tmp_path / "m_super"))
    assert res[0]["overlap"] == 1 + 4 + 4 and res[0]["worst"] == 0.0
    assert_same_data(whole[name], str(tmp_path / "m_super" / name), "marker")

    # partly overlapping shares: all per-sample data are kept, the mean map averages the larger disjoint group
    part("r_mid", 2, 6)
    res = merging.merge_sources([str(tmp_path / "r1"), str(tmp_path / "r_mid")], str(tmp_path / "m_partial"))
    assert res[0]["overlap"] == 2 + 2 and res[0]["short_mean_map"] == [3.0, 6.0]
    _, a_part = collecting.load(str(tmp_path / "m_partial" / name))
    _, a_whole = collecting.load(whole[name])
    assert a_part["nsamp"].tolist() == [1, 6, 6] and a_part["cmap_nsamp"].tolist() == [1, 4, 4]
    assert np.array_equal(a_part["cbar"][1:, :6], a_whole["cbar"][1:, :6])
    _, a_r1 = collecting.load(r1)
    assert np.array_equal(a_part["cmap_mean"], a_r1["cmap_mean"])
    # three shares, two of them disjoint and complete together: the overlapping third one is not needed
    res = merging.merge_sources([str(tmp_path / "r_mid"), str(tmp_path / "r1"), str(tmp_path / "r2")],
                                str(tmp_path / "m_three"))
    assert res[0]["short_mean_map"] == []
    assert_same_data(whole[name], str(tmp_path / "m_three" / name), "marker")
    # a merged file with a short mean map can be merged again, but its mean map then only stands alone
    res = merging.merge_sources([str(tmp_path / "m_partial"), str(tmp_path / "r2")], str(tmp_path / "m_again"))
    _, a_again = collecting.load(str(tmp_path / "m_again" / name))
    assert a_again["nsamp"].tolist() == [1, 7, 7] and a_again["cmap_nsamp"].tolist() == [1, 4, 4]

    # the same sample with different numbers
    p, a = collecting.load(r1)
    bad_dir = tmp_path / "bad"
    bad_dir.mkdir()
    a_bad = dict(a)
    a_bad["cbar"] = a["cbar"].copy()
    a_bad["cbar"][1, 2] += 1e-4
    code_version = p.pop("code_version")
    import json
    np.savez_compressed(bad_dir / name, params=json.dumps(p), code_version=code_version, **a_bad)
    with pytest.raises(merging.MergeError, match="differs by 1.0e-04"):
        merging.merge_sources([str(tmp_path / "r1"), str(bad_dir)], str(tmp_path / "m_bad"))

    # another seed rule
    a_seed = dict(a)
    a_seed["seeds"] = a["seeds"].copy()
    a_seed["seeds"][1, 0, 0] = 7
    np.savez_compressed(bad_dir / name, params=json.dumps(p), code_version=code_version, **a_seed)
    with pytest.raises(merging.MergeError, match="not the same random numbers"):
        merging.merge_sources([str(tmp_path / "r1"), str(bad_dir)], str(tmp_path / "m_seed"))

    # files of different runs under one name
    p_other = dict(p, m=1.8)
    np.savez_compressed(bad_dir / name, params=json.dumps(p_other), code_version=code_version, **a)
    with pytest.raises(merging.MergeError, match="parameter 'm' differs"):
        merging.merge_sources([str(tmp_path / "r2"), str(bad_dir)], str(tmp_path / "m_param"))
    shutil.rmtree(bad_dir)


def test_merge_keeps_files_and_disorder_strengths_that_only_one_source_has(tmp_path):
    one = run_and_collect([dict(kinds=["s0"], m=2.2, sizes=[8], W=[3.0, 6.0], samples=4)], "marker",
                          tmp_path / "m1", tmp_path / "r1", 2)
    run_and_collect([dict(kinds=["s0"], m=2.2, sizes=[8], W=[4.0, 6.0], samples=6)], "marker",
                    tmp_path / "m2", tmp_path / "r2", 2, from_sample=4)
    run_and_collect([dict(kinds=["sx"], m=2.2, sizes=[8], W=[3.0], samples=2)], "marker",
                    tmp_path / "m2", tmp_path / "r2", 2)
    results = merging.merge_sources([str(tmp_path / "r1"), str(tmp_path / "r2")], str(tmp_path / "merged"))
    assert [r["name"] for r in results] == ["C_marker_s0_m2.2_E0_L8.npz", "C_marker_sx_m2.2_E0_L8.npz"]
    _, a = collecting.load(str(tmp_path / "merged" / "C_marker_s0_m2.2_E0_L8.npz"))
    assert a["W"].tolist() == [3.0, 4.0, 6.0] and a["nsamp"].tolist() == [4, 2, 6]
    assert a["cbar"].shape == (3, 6)
    assert np.isfinite(a["cmap_mean"]).all()
    _, a1 = collecting.load(one["C_marker_s0_m2.2_E0_L8.npz"])
    assert np.array_equal(a["cbar"][0, :4], a1["cbar"][0]) and np.isnan(a["cbar"][0, 4:]).all()
