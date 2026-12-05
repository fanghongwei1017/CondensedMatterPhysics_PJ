"""Work units for the production runs.

A run is cut into chunks: one chunk = a few disorder samples at fixed (kind, m, L, W).
Each chunk is written to its own small npz file, so a run can be interrupted and resumed,
and partial results can be collected at any time.
"""
import os
import time

import numpy as np

from . import marker, model, spectral
from .presets import fmt_num


def run_dir(root, quantity, preset):
    return os.path.join(root, f"{quantity}_{preset}")


def family_name(quantity, kind, m, EF, L, pbc):
    """Stem shared by the chunk directory and the collected data file (CONVENTIONS.md section 5)."""
    size = f"L{L}pbc" if pbc else f"L{L}"
    return f"C_{quantity}_{kind}_m{fmt_num(m)}_E{fmt_num(EF)}_{size}"


def chunk_path(root, quantity, preset, kind, m, EF, L, W, chunk, pbc):
    fam = family_name(quantity, kind, m, EF, L, pbc)
    return os.path.join(run_dir(root, quantity, preset), fam, f"W{model.w_index(W):03d}_c{chunk:03d}.npz")


DEFAULT_CHUNK = {"marker": 5, "spec": 10}  # disorder samples per chunk file


def make_tasks(blocks, quantity, preset, root, chunk_size, EF=0.0, n_maps=2,
               kinds=None, sizes=None, samples=None, max_samples=None, from_sample=None,
               code_version="unknown"):
    """Expand preset blocks into a list of task dicts, ordered so that partial runs are useful:
    every parameter point gets its first chunk before any gets its second; small sizes first.

    samples replaces the preset's sample count; max_samples only caps it (used for a first,
    low-statistics round: the chunk files are the same ones the full run would write).
    from_sample keeps only the samples at or beyond it (the rest of a run whose first round is
    done elsewhere). Both limits are rounded UP to whole chunks, so the selections
    max_samples=n and from_sample=n never overlap and together give the full run."""
    pbc = quantity == "spec"
    start = 0 if from_sample is None else -(-from_sample // chunk_size) * chunk_size
    tasks = []
    for block in blocks:
        ns = samples if samples is not None else block["samples"]
        if max_samples is not None:  # rounded up to whole chunks, so that a later full run reuses them
            ns = min(ns, -(-max_samples // chunk_size) * chunk_size)
        for kind in block["kinds"]:
            if kinds and kind not in kinds:
                continue
            for L in block["sizes"]:
                if sizes and L not in sizes:
                    continue
                for W in block["W"]:
                    if pbc and W == 0:
                        continue
                    ns_w = 1 if W == 0 else ns  # the clean sample is unique
                    for chunk, s0 in enumerate(range(0, ns_w, chunk_size)):
                        if s0 < start:
                            continue
                        tasks.append(dict(
                            quantity=quantity, kind=kind, m=float(block["m"]), EF=float(EF), L=int(L),
                            W=float(W), s0=s0, s1=min(s0 + chunk_size, ns_w), chunk=chunk, pbc=pbc,
                            n_maps=n_maps if chunk == 0 else 0, k=int(block.get("k", 0)),
                            code_version=code_version,
                            path=chunk_path(root, quantity, preset, kind, block["m"], EF, L, W, chunk, pbc),
                        ))
    tasks.sort(key=lambda t: (t["chunk"], t["L"], t["kind"], t["W"]))
    return tasks


def task_weight(t):
    """Relative cost of a task (dense diagonalisation ~ L^6, sparse shift-invert ~ L^3)."""
    power = 3 if t["quantity"] == "spec" else 6
    return (t["s1"] - t["s0"]) * float(t["L"]) ** power


def _save(t, **arrays):
    path = t["path"]
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path[:-4] + f".tmp{os.getpid()}.npz"
    meta = dict(kind=t["kind"], m=t["m"], EF=t["EF"], L=t["L"], W=t["W"], pbc=t["pbc"],
                code_version=t["code_version"])
    np.savez_compressed(tmp, **meta, **arrays)
    os.replace(tmp, path)  # atomic: a chunk file is either complete or absent


def run_task(t):
    """Entry point for the worker processes."""
    t0 = time.perf_counter()
    if t["quantity"] == "marker":
        _marker_chunk(t)
    elif t["quantity"] == "spec":
        _spectral_chunk(t)
    else:
        raise ValueError(t["quantity"])
    return dict(path=t["path"], seconds=time.perf_counter() - t0, weight=task_weight(t),
                label=f"{t['kind']} L={t['L']} W={t['W']:g}")


def _marker_chunk(t):
    kind, m, L, W, EF = t["kind"], t["m"], t["L"], t["W"], t["EF"]
    samples = np.arange(t["s0"], t["s1"])
    n = samples.size
    cbar, csum, etop = np.empty(n), np.empty(n), np.empty(n)
    ring = np.empty((n, L // 2))
    nocc = np.empty(n, dtype=np.int64)
    seeds = np.empty((n, 5), dtype=np.int64)
    cmap_sum = np.zeros((L, L))
    maps = []
    for j, s in enumerate(samples):
        V = model.disorder(kind, W, int(s), L)
        res = marker.marker_sample(model.build_dense(L, m, V, kind, pbc=False), L, EF)
        cbar[j], csum[j], etop[j], nocc[j] = res["cbar"], res["csum"], res["etop"], res["nocc"]
        ring[j] = res["ring"]
        seeds[j] = model.seed_entropy(kind, W, int(s), L)
        cmap_sum += res["cmap"]
        if j < t["n_maps"]:
            maps.append(res["cmap"].astype(np.float32))
    _save(t, samples=samples, cbar=cbar, csum=csum, etop=etop, nocc=nocc, ring=ring, seeds=seeds,
          cmap_sum=cmap_sum, cmap_samples=np.array(maps, dtype=np.float32).reshape(len(maps), L, L))


def _spectral_chunk(t):
    kind, m, L, W, EF, k = t["kind"], t["m"], t["L"], t["W"], t["EF"], t["k"]
    samples = np.arange(t["s0"], t["s1"])
    n = samples.size
    evals, ipr = np.empty((n, k)), np.empty((n, k))
    seeds = np.empty((n, 5), dtype=np.int64)
    for j, s in enumerate(samples):
        V = model.disorder(kind, W, int(s), L)
        evals[j], ipr[j] = spectral.lowest_states(L, m, V, kind, k=k, EF=EF)
        seeds[j] = model.seed_entropy(kind, W, int(s), L)
    _save(t, samples=samples, evals=evals, ipr=ipr, seeds=seeds, k=k)
