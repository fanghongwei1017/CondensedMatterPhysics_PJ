"""Merge chunk files into one data file per (quantity, kind, m, E_F, size).

Output follows CONVENTIONS.md section 5: `params`, `seeds`, `code_version` and per-sample arrays.
Missing samples (unfinished runs) are NaN in float arrays and -1 in `seeds`; `nsamp` counts
the finished samples per W.
"""
import glob
import json
import os

import numpy as np

from . import jobs

SEED_RULE = "numpy.random.SeedSequence([3, kind_id, round(4 W), sample, L]); kind_id: s0=0 sz=1 sx=2 sy=3"


def _load_family(fam_dir, first=0, stop=None):
    """Chunks of one family, grouped by W: {W: [dict of arrays, ...] sorted by first sample}.

    Only chunks whose first sample s0 obeys first <= s0 < stop are read. Chunks start at multiples
    of the chunk size, so this picks exactly the chunks that the runner options
    --from-sample first / --max-samples stop select."""
    by_w = {}
    for path in sorted(glob.glob(os.path.join(fam_dir, "W*_c*.npz"))):
        if ".tmp" in os.path.basename(path):
            continue
        with np.load(path) as z:
            d = {k: z[k] for k in z.files}
        s0 = int(d["samples"][0])
        if s0 < first or (stop is not None and s0 >= stop):
            continue
        by_w.setdefault(float(d["W"]), []).append(d)
    for chunks in by_w.values():
        chunks.sort(key=lambda d: int(d["samples"][0]))
    return by_w


def _stack(by_w, key, ns_max, fill=np.nan, dtype=float):
    """Per-sample array `key` -> shape (nW, ns_max, ...)."""
    Ws = sorted(by_w)
    first = by_w[Ws[0]][0][key]
    out = np.full((len(Ws), ns_max) + first.shape[1:], fill, dtype=dtype)
    for i, W in enumerate(Ws):
        for d in by_w[W]:
            out[i, d["samples"]] = d[key]
    return out


def collect_family(fam_dir, out_dir, first=0, stop=None):
    """Write the data file of one family; first/stop restrict it to a range of samples (see _load_family)."""
    by_w = _load_family(fam_dir, first, stop)
    if not by_w:
        return None
    Ws = sorted(by_w)
    meta = by_w[Ws[0]][0]
    quantity = os.path.basename(os.path.normpath(fam_dir)).split("_")[1]
    kind, m, EF, L, pbc = str(meta["kind"]), float(meta["m"]), float(meta["EF"]), int(meta["L"]), bool(meta["pbc"])
    nsamp = np.array([sum(d["samples"].size for d in by_w[W]) for W in Ws])
    ns_max = int(max(max(int(d["samples"][-1]) for d in by_w[W]) for W in Ws)) + 1
    versions = sorted({str(d["code_version"]) for W in Ws for d in by_w[W]})
    params = dict(track="C", quantity=quantity, m=m, E_F=EF, disorder=kind, L=L,
                  boundary="periodic" if pbc else "open", W=Ws, samples=nsamp.tolist(),
                  W_definition="full width: V uniform in [-W/2, W/2]", seed_rule=SEED_RULE)
    if first or stop is not None:  # a share of the samples: to be combined with the rest by merge_rounds.py
        params["sample_range"] = [int(first), None if stop is None else int(stop)]
    arrays = dict(W=np.array(Ws), nsamp=nsamp,
                  seeds=_stack(by_w, "seeds", ns_max, fill=-1, dtype=np.int64))
    if quantity == "marker":
        params.update(marker="c(r) = -4 pi Im sum_alpha <r alpha|P x Q y P|r alpha>, P = states with E < E_F",
                      bulk_region="cbar: central (L/2) x (L/2) block; ring[d]: square ring at depth d",
                      eigensolver="scipy.linalg.eigh(driver='evr', subset_by_value=(-inf, E_F))")
        for key in ("cbar", "csum", "etop", "nocc", "ring"):
            arrays[key] = _stack(by_w, key, ns_max)
        cmap_mean, cmap_samples = [], []
        n_maps = max(d["cmap_samples"].shape[0] for W in Ws for d in by_w[W])
        for W in Ws:
            tot = sum(d["cmap_sum"] for d in by_w[W])
            cmap_mean.append(tot / sum(d["samples"].size for d in by_w[W]))
            maps = np.full((n_maps, L, L), np.nan, dtype=np.float32)
            got = [d["cmap_samples"] for d in by_w[W] if d["cmap_samples"].shape[0]]
            if got:
                maps[:got[0].shape[0]] = got[0]
            cmap_samples.append(maps)
        arrays["cmap_mean"] = np.array(cmap_mean, dtype=np.float32)
        arrays["cmap_nsamp"] = nsamp.copy()  # samples in cmap_mean (fewer than nsamp only after some merges)
        arrays["cmap_samples"] = np.array(cmap_samples)
    else:
        k = int(meta["k"])
        params.update(k=k, method="k levels closest to E_F by shift-invert Lanczos (scipy.sparse.linalg.eigsh)",
                      ipr="sum_r (sum_alpha |psi_{r alpha}|^2)^2")
        for key in ("evals", "ipr"):
            arrays[key] = _stack(by_w, key, ns_max)
    name = jobs.family_name(quantity, kind, m, EF, L, pbc) + ".npz"
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, name)
    np.savez_compressed(out_path, params=json.dumps(params), code_version=" ".join(versions), **arrays)
    return out_path, params, arrays


def rel(path):
    """Path relative to the current directory when that exists (it does not across Windows drives)."""
    try:
        return os.path.relpath(path)
    except ValueError:
        return path


def load(path):
    """Read a collected file: returns (params dict, dict of arrays)."""
    with np.load(path) as z:
        arrays = {k: z[k] for k in z.files if k not in ("params", "code_version")}
        params = json.loads(str(z["params"]))
        params["code_version"] = str(z["code_version"])
    return params, arrays


def mean_sem(a, axis=1):
    """Sample mean and standard error along `axis`, ignoring NaN (unfinished samples)."""
    a = np.asarray(a, dtype=float)
    ok = np.isfinite(a)
    n = ok.sum(axis=axis)
    mean = np.where(ok, a, 0.0).sum(axis=axis) / np.maximum(n, 1)
    dev2 = np.where(ok, (a - np.expand_dims(mean, axis)) ** 2, 0.0).sum(axis=axis)
    sem = np.sqrt(dev2 / np.maximum(n - 1, 1) / np.maximum(n, 1))
    return np.where(n > 0, mean, np.nan), np.where(n > 1, sem, np.nan)
