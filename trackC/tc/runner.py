"""Command-line driver shared by run_marker.py and run_spectral.py.

Parallel over disorder chunks, resumable (finished chunks are skipped), with an ETA.
The wrapper scripts pin the linear-algebra libraries to one thread per worker process
BEFORE numpy is imported; the parallelism comes from the worker processes.
"""
import argparse
import glob
import os
import signal
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

from . import __version__, jobs, marker, model, spectral
from .presets import MARKER_PRESETS, SPECTRAL_PRESETS

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # .../trackC
DEFAULT_ROOT = os.path.join(HERE, "runs")


def code_version():
    """'trackC-<version>+<commit>' inside a git repository ('-dirty' appended when trackC/ differs from
    that commit, so a recorded hash never stands for code it does not contain), else '...+nogit'."""
    try:
        out = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=HERE, capture_output=True,
                             text=True, timeout=10)
        if out.returncode == 0 and out.stdout.strip():
            changed = subprocess.run(["git", "status", "--porcelain", "--", "."], cwd=HERE, capture_output=True,
                                     text=True, timeout=10)
            dirty = "-dirty" if changed.returncode == 0 and changed.stdout.strip() else ""
            return f"trackC-{__version__}+{out.stdout.strip()}{dirty}"
    except Exception:
        pass
    return f"trackC-{__version__}+nogit"


def _worker_init():
    """Worker processes leave Ctrl-C to the main process, which ends them (see stop_workers)."""
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    signal.signal(signal.SIGTERM, signal.SIG_DFL)


def _as_interrupt(signum, frame):
    raise KeyboardInterrupt


def stop_workers(pool):
    """End the worker processes at once. Without this an interrupted run goes on with the chunks already
    handed out, and workers whose main process is gone wait for ever in the background."""
    procs = list((getattr(pool, "_processes", None) or {}).values())
    pool.shutdown(wait=False, cancel_futures=True)
    for p in procs:
        try:
            p.terminate()
        except Exception:
            pass
    for p in procs:
        try:
            p.join(timeout=10)
        except Exception:
            pass


def hms(seconds):
    seconds = int(round(seconds))
    return f"{seconds // 3600}:{seconds % 3600 // 60:02d}:{seconds % 60:02d}"


def memory_per_worker_gb(quantity, L):
    n = 2 * L * L
    if quantity == "marker":  # interpreter + H, eigenvectors of half the spectrum, marker temporaries
        return 0.15 + 3.5 * 16 * n * n / 1e9  # measured peak at L = 40: 0.71 GB
    return 0.2 + 3e-5 * n  # sparse factorisation: small


def time_one_sample(quantity, block, L):
    kind, W = block["kinds"][0], 4.0
    V = model.disorder(kind, W, 0, L)
    t0 = time.perf_counter()
    if quantity == "marker":
        marker.marker_sample(model.build_dense(L, block["m"], V, kind), L)
    else:
        spectral.lowest_states(L, block["m"], V, kind, k=block.get("k", 32))
    return time.perf_counter() - t0


def is_done(t):
    """True if the chunk file exists AND holds every sample this task asks for.

    A chunk written by an earlier run with fewer samples (e.g. --samples 12 with chunks of 5)
    is not accepted: it is recomputed in full, so no sample can be lost silently.
    """
    if not os.path.exists(t["path"]):
        return False
    try:
        with np.load(t["path"]) as z:
            have = z["samples"]
    except Exception:  # unreadable or truncated file
        return False
    return have.size >= t["s1"] - t["s0"] and int(have[0]) == t["s0"] and int(have[-1]) >= t["s1"] - 1


def describe(tasks, quantity):
    """Group tasks by (kind, m, L) and count samples; marks each task with t['done']."""
    groups = {}
    for t in tasks:
        t["done"] = is_done(t)
        key = (t["m"], t["kind"], t["L"])
        g = groups.setdefault(key, dict(samples=0, chunks=0, done=0, W=set()))
        g["samples"] += t["s1"] - t["s0"]
        g["chunks"] += 1
        g["done"] += t["done"]
        g["W"].add(t["W"])
    return groups


def print_table(groups, per_sample=None, workers=1):
    print(f"{'m':>5} {'kind':>4} {'L':>4} {'W pts':>6} {'samples':>8} {'chunks done':>12}" +
          ("   CPU time" if per_sample else ""))
    total = 0.0
    for (m, kind, L), g in sorted(groups.items()):
        line = f"{m:5g} {kind:>4} {L:4d} {len(g['W']):6d} {g['samples']:8d} {g['done']:5d}/{g['chunks']:<6d}"
        if per_sample:
            cpu = g["samples"] * per_sample[L] * (1 - g["done"] / g["chunks"])
            total += cpu
            line += f" {hms(cpu):>10}"
        print(line)
    if per_sample:
        print(f"remaining CPU time {hms(total)}  ->  about {hms(total / workers)} wall time with {workers} workers "
              f"(expect up to ~1.5x more when all cores are busy)")
    return total


def main(quantity):
    presets = MARKER_PRESETS if quantity == "marker" else SPECTRAL_PRESETS
    ap = argparse.ArgumentParser(description=f"Track C production runs: {quantity}")
    ap.add_argument("--preset", choices=sorted(presets), help="which parameter set to run")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) // 2),
                    help="worker processes (default: half of the logical cores)")
    ap.add_argument("--chunk", type=int, default=jobs.DEFAULT_CHUNK[quantity],
                    help="disorder samples per chunk file")
    ap.add_argument("--kinds", help="restrict to these disorder types, e.g. s0,sz")
    ap.add_argument("--sizes", help="restrict to these sizes, e.g. 24,32")
    ap.add_argument("--samples", type=int, help="override the number of samples per point")
    ap.add_argument("--max-samples", type=int, help="cap the number of samples per point (first round of a run)")
    ap.add_argument("--from-sample", type=int,
                    help="only the samples at or beyond this index (the later round, when the first one runs elsewhere)")
    ap.add_argument("--root", default=DEFAULT_ROOT, help="where chunk files go (default: trackC/runs)")
    ap.add_argument("--status", action="store_true", help="show progress of this preset and exit")
    ap.add_argument("--bench", action="store_true", help="time one sample per size, estimate the total, exit")
    ap.add_argument("--list", action="store_true", help="list the presets and exit")
    args = ap.parse_args()

    if args.list or not args.preset:
        for name, blocks in presets.items():
            print(f"[{name}]")
            for b in blocks:
                print(f"   m={b['m']:g} kinds={','.join(b['kinds'])} L={b['sizes']} "
                      f"W: {len(b['W'])} points ({b['W'][0]:g} .. {b['W'][-1]:g}) samples={b['samples']}")
        if not args.preset:
            print("\nchoose one with --preset NAME")
        return 0

    kinds = args.kinds.split(",") if args.kinds else None
    sizes = [int(s) for s in args.sizes.split(",")] if args.sizes else None
    blocks = presets[args.preset]
    tasks = jobs.make_tasks(blocks, quantity, args.preset, args.root, args.chunk, kinds=kinds,
                            sizes=sizes, samples=args.samples, max_samples=args.max_samples,
                            from_sample=args.from_sample, code_version=code_version())
    if not tasks:
        if args.from_sample is not None:
            print(f"preset '{args.preset}' ({quantity}): no samples at or beyond {args.from_sample}, nothing to do")
            return 0
        print("nothing selected")
        return 1
    groups = describe(tasks, quantity)
    all_sizes = sorted({t["L"] for t in tasks})
    print(f"preset '{args.preset}' ({quantity}), chunk files under {jobs.run_dir(args.root, quantity, args.preset)}")

    if args.status:
        print_table(groups)
        return 0

    if args.bench:
        block_of = {L: next(b for b in blocks if L in b["sizes"]) for L in all_sizes}
        per_sample = {}
        for L in all_sizes:
            per_sample[L] = time_one_sample(quantity, block_of[L], L)
            print(f"L={L}: {per_sample[L]:.2f} s per sample on one core, "
                  f"about {memory_per_worker_gb(quantity, L):.2f} GB per worker", flush=True)
        print_table(groups, per_sample, args.workers)
        return 0

    for stale in glob.glob(os.path.join(jobs.run_dir(args.root, quantity, args.preset), "*", "*.tmp*.npz")):
        os.remove(stale)
    todo = [t for t in tasks if not t["done"]]
    print_table(groups)
    mem = memory_per_worker_gb(quantity, all_sizes[-1])
    print(f"{len(todo)} of {len(tasks)} chunks to do, {args.workers} workers, "
          f"up to about {mem:.2f} GB per worker ({mem * args.workers:.1f} GB in total)")
    if not todo:
        print("all done; run collect.py next")
        return 0

    total_w = sum(jobs.task_weight(t) for t in todo)
    done_w, n_done, failed = 0.0, 0, []
    t_start = t_print = time.time()
    pool = ProcessPoolExecutor(max_workers=args.workers, initializer=_worker_init)
    signal.signal(signal.SIGTERM, _as_interrupt)  # `kill` stops the run as cleanly as Ctrl-C
    try:
        futures = {pool.submit(jobs.run_task, t): t for t in todo}
        for fut in as_completed(futures):
            t = futures[fut]
            try:
                res = fut.result()
                done_w += res["weight"]
                label = res["label"]
            except Exception as exc:  # keep going; the same command reruns what failed
                failed.append((t["path"], repr(exc)))
                done_w += jobs.task_weight(t)
                label = "FAILED " + os.path.basename(t["path"])
            n_done += 1
            now = time.time()
            if now - t_print > 15 or n_done == len(todo):
                elapsed = now - t_start
                eta = elapsed * (total_w - done_w) / done_w if done_w else float("nan")
                print(f"[{100 * done_w / total_w:5.1f}%] {n_done}/{len(todo)} chunks | elapsed {hms(elapsed)} "
                      f"| remaining ~{hms(eta) if eta == eta else '?'} | last: {label}", flush=True)
                t_print = now
    except KeyboardInterrupt:
        signal.signal(signal.SIGINT, signal.SIG_IGN)  # a second Ctrl-C must not cut the clean-up short
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
        print("\ninterrupted - finished chunks are kept; run the same command again to resume", flush=True)
        stop_workers(pool)
        return 130
    pool.shutdown()
    if failed:
        print(f"{len(failed)} chunks failed (run the same command again to retry):")
        for path, err in failed[:10]:
            print("  ", path, err)
        return 1
    print(f"finished in {hms(time.time() - t_start)}; run collect.py next")
    return 0
