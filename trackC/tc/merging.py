"""Combine collected data files that hold different samples of the same runs.

Used when the samples are shared between machines (one runs the first 20 samples per point,
another the rest): every machine collects its own share into files of the usual format, and
the shares are merged here into one file per (quantity, disorder, m, E_F, size).

A sample is identified by (W, sample index) and by its seed entropy, so the merge is exact for
all per-sample arrays. Samples present in several sources must agree (same seeds, same numbers
up to round-off), otherwise the merge stops: results from two machines that disagree on the
same sample must not be mixed. The mean marker map is an average, not a per-sample array; it is
combined with the sample counts as weights, which is exact when the shares do not overlap (the
intended use). If shares overlap partly, the mean map is taken from the non-overlapping sources
that cover most samples, and `cmap_nsamp` records how many samples it holds; all per-sample
arrays stay complete and exact in that case too.
"""
import glob
import io
import json
import os
import zipfile
from itertools import combinations

import numpy as np

from . import collecting

PER_SAMPLE = {"marker": ("cbar", "csum", "etop", "nocc", "ring"), "spec": ("evals", "ipr")}
COMPARED = {"marker": ("cbar", "ring"), "spec": ("evals",)}  # arrays checked where sources overlap
TOL = {"marker": 1e-6, "spec": 1e-7}
MAP_TOL = 1e-5  # maps are stored in single precision
SAME = ("track", "quantity", "m", "E_F", "disorder", "L", "boundary", "k", "seed_rule", "W_definition")
SHIFT = 1e-7  # shift-invert point of tc.spectral.lowest_states, relative to E_F


class MergeError(Exception):
    """The sources cannot be combined without risking wrong data."""


def list_source(src):
    """Data files of one source: {file name: loader}. A source is a directory or a zip of collected files."""
    if os.path.isdir(src):
        return {os.path.basename(p): (lambda p=p: collecting.load(p))
                for p in sorted(glob.glob(os.path.join(src, "C_*.npz")))}
    if zipfile.is_zipfile(src):
        found = {}
        with zipfile.ZipFile(src) as z:
            for member in z.namelist():
                name = os.path.basename(member)
                if not (name.startswith("C_") and name.endswith(".npz")):
                    continue
                if "acceptance" in member.replace("\\", "/").split("/")[:-1]:
                    continue  # the reference slice a machine recomputed to prove itself: not production data
                if name in found:
                    raise MergeError(f"{src}: '{name}' occurs twice in the archive")
                found[name] = (lambda member=member: _load_member(src, member))
        return found
    raise MergeError(f"{src}: neither a directory nor a zip file")


def run_info(src):
    """run_info.json of a source written by run_all.py (None if there is none)."""
    try:
        if os.path.isdir(src):
            with open(os.path.join(src, "run_info.json")) as f:
                return json.load(f)
        with zipfile.ZipFile(src) as z:
            hits = [m for m in z.namelist() if os.path.basename(m) == "run_info.json"]
            return json.loads(z.read(hits[0])) if hits else None
    except (OSError, ValueError, zipfile.BadZipFile):
        return None


def _load_member(src, member):
    with zipfile.ZipFile(src) as z:
        return collecting.load(io.BytesIO(z.read(member)))


def finished(arrays):
    """Boolean (nW, n_samples): the samples a file holds (missing ones have seed entries -1)."""
    return (arrays["seeds"] != -1).any(axis=-1)


def _nearest_levels(evals, k, EF):
    order = np.argsort(np.abs(evals - (EF + SHIFT)))[:k]
    return np.sort(evals[order])


def _difference(quantity, key, a, b, EF):
    if quantity == "spec":
        k = min(a.size, b.size)
        a, b = _nearest_levels(a, k, EF), _nearest_levels(b, k, EF)
    return float(np.max(np.abs(a - b)))


def _best_group(sets, weights):
    """Sources whose mean maps can be combined exactly: pairwise disjoint sample sets covering as many
    samples as possible (the fewest sources among equals). weights[j] is the number of samples in the
    mean map of source j; a source whose mean map covers only part of its samples can only stand alone."""
    best, best_n = (), 0
    idx = [j for j, s in enumerate(sets) if s and weights[j] > 0]
    for r in range(1, len(idx) + 1):
        for combo in combinations(idx, r):
            if r > 1 and any(weights[j] != len(sets[j]) for j in combo):
                continue
            n = sum(weights[j] for j in combo)
            if r > 1 and len(frozenset().union(*(sets[j] for j in combo))) != n:
                continue  # not disjoint
            if n > best_n:
                best, best_n = combo, n
    return best


def merge_family(sources):
    """sources: list of (label, params, arrays) of the same file name.

    Returns (params, arrays, report); report = dict(overlap=number of samples present in more than
    one source, worst=largest difference found among them)."""
    label0, p0, a0 = sources[0]
    quantity = p0["quantity"]
    for label, p, _ in sources[1:]:
        for key in SAME:
            if p.get(key) != p0.get(key):
                raise MergeError(f"parameter '{key}' differs: {p.get(key)!r} in {label}, {p0.get(key)!r} in {label0}")
    Ws = sorted({float(w) for _, _, a in sources for w in a["W"]})
    row = {w: i for i, w in enumerate(Ws)}
    nW = len(Ws)
    ns = max(a["seeds"].shape[1] for _, _, a in sources)
    seeds = np.full((nW, ns) + a0["seeds"].shape[2:], -1, dtype=np.int64)
    filled = np.zeros((nW, ns), dtype=bool)
    out = {key: np.full((nW, ns) + a0[key].shape[2:], np.nan) for key in PER_SAMPLE[quantity]}
    sample_sets = [[frozenset() for _ in sources] for _ in Ws]
    overlap, worst = 0, 0.0
    for j, (label, p, a) in enumerate(sources):
        have = finished(a)
        for i_src, w in enumerate(a["W"]):
            i = row[float(w)]
            mine = np.flatnonzero(have[i_src])
            sample_sets[i][j] = frozenset(int(s) for s in mine)
            for s in mine:
                if not filled[i, s]:
                    filled[i, s] = True
                    seeds[i, s] = a["seeds"][i_src, s]
                    for key in PER_SAMPLE[quantity]:
                        out[key][i, s] = a[key][i_src, s]
                    continue
                overlap += 1
                where = f"W = {w:g}, sample {s} ({label})"
                if not np.array_equal(seeds[i, s], a["seeds"][i_src, s]):
                    raise MergeError(f"{where}: seed {a['seeds'][i_src, s].tolist()} differs from "
                                     f"{seeds[i, s].tolist()} in another source: not the same random numbers")
                for key in COMPARED[quantity]:
                    diff = _difference(quantity, key, out[key][i, s], a[key][i_src, s], p0["E_F"])
                    worst = max(worst, diff)
                    if not diff <= TOL[quantity]:
                        raise MergeError(f"{where}: '{key}' differs by {diff:.1e} from another source "
                                         f"(tolerance {TOL[quantity]:.0e}): the machines do not reproduce each other")
    arrays = dict(W=np.array(Ws), nsamp=filled.sum(axis=1), seeds=seeds, **out)

    if quantity == "marker":
        L = int(p0["L"])
        n_maps = max(a["cmap_samples"].shape[1] for _, _, a in sources)
        cmap_samples = np.full((nW, n_maps, L, L), np.nan, dtype=np.float32)
        cmap_mean = np.full((nW, L, L), np.nan, dtype=np.float32)
        cmap_nsamp = np.zeros(nW, dtype=np.int64)
        for i, w in enumerate(Ws):
            weights = [0] * len(sources)
            for j, (label, p, a) in enumerate(sources):
                hit = np.flatnonzero(a["W"] == w)
                if hit.size == 0:
                    continue
                # files written before version 0.3 have no cmap_nsamp: their mean map holds all their samples
                weights[j] = int(a["cmap_nsamp"][int(hit[0])]) if "cmap_nsamp" in a else len(sample_sets[i][j])
                maps = a["cmap_samples"][int(hit[0])]
                for q in range(maps.shape[0]):
                    if not np.isfinite(maps[q]).all():
                        continue
                    if np.isfinite(cmap_samples[i, q]).all():
                        diff = float(np.max(np.abs(cmap_samples[i, q] - maps[q])))
                        if not diff <= MAP_TOL:
                            raise MergeError(f"W = {w:g}, marker map of sample {q} ({label}) differs by {diff:.1e} "
                                             f"from another source")
                    else:
                        cmap_samples[i, q] = maps[q]
            group = _best_group(sample_sets[i], weights)
            if not group:
                continue
            total = np.zeros((L, L))
            for j in group:
                a = sources[j][2]
                total += weights[j] * a["cmap_mean"][int(np.flatnonzero(a["W"] == w)[0])].astype(float)
            cmap_nsamp[i] = sum(weights[j] for j in group)
            cmap_mean[i] = total / cmap_nsamp[i]
        arrays.update(cmap_mean=cmap_mean, cmap_nsamp=cmap_nsamp, cmap_samples=cmap_samples)

    params = {k: v for k, v in p0.items() if k not in ("code_version", "sample_range")}
    params.update(W=Ws, samples=arrays["nsamp"].tolist())
    if len(sources) > 1:
        params["merged_from"] = [label for label, _, _ in sources]
    versions = sorted({v for _, p, _ in sources for v in p["code_version"].split()})
    short = [float(w) for i, w in enumerate(Ws) if quantity == "marker" and arrays["cmap_nsamp"][i] < arrays["nsamp"][i]]
    return params, arrays, dict(overlap=overlap, worst=worst, code_version=" ".join(versions), short_mean_map=short)


def merge_sources(srcs, out_dir, labels=None):
    """Merge every data file found in the sources (directories or zips) into out_dir.

    Returns a list of dict(name, path, sources, nsamp, overlap, worst) in file-name order."""
    labels = labels or [os.path.basename(os.path.normpath(s)) for s in srcs]
    if len(set(labels)) != len(labels):
        labels = [f"{i + 1}:{lab}" for i, lab in enumerate(labels)]
    listings = [list_source(s) for s in srcs]
    names = sorted(set().union(*listings)) if listings else []
    os.makedirs(out_dir, exist_ok=True)
    results = []
    for name in names:
        loaded = [(lab,) + lst[name]() for lab, lst in zip(labels, listings) if name in lst]
        try:
            params, arrays, report = merge_family(loaded)
        except MergeError as err:
            raise MergeError(f"{name}: {err}") from None
        path = os.path.join(out_dir, name)
        np.savez_compressed(path, params=json.dumps(params), code_version=report["code_version"], **arrays)
        results.append(dict(name=name, path=path, sources=[lab for lab, _, _ in loaded],
                            source_samples=[int(finished(a).sum()) for _, _, a in loaded],
                            nsamp=arrays["nsamp"], W=arrays["W"], overlap=report["overlap"], worst=report["worst"],
                            short_mean_map=report["short_mean_map"], quantity=params["quantity"], arrays=arrays))
    return results
