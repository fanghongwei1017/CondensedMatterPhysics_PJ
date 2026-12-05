#!/usr/bin/env python3
"""Run the whole Track C production in rounds and pack the results for hand-back.

    python trackC/run_all.py --workers 8                  # production: round 1 (20 samples), round 2 (all)
    python trackC/run_all.py --workers 8 --rounds full    # production in a single round
    python trackC/run_all.py --plan quick --workers 2     # one-minute rehearsal with the quick presets

Two machines sharing the work (the rounds do not overlap, each machine sends back one zip):

    python trackC/run_all.py --workers 8 --only-round 1   # machine 1: samples 0-19 of every point
    python trackC/run_all.py --workers 8 --only-round 2   # machine 2: samples 20 and beyond
    python trackC/merge_rounds.py ROUND1.zip ROUND2ONLY.zip --plan production   # afterwards, anywhere
    python trackC/run_all.py --only-round 2 --pack-only   # zip what is finished so far, compute nothing

A round runs every preset of the plan with at most the round's number of samples per point,
collects that round's samples into trackC/export/<plan>_round<k>/ and writes ONE zip per round
(data files + run_info.json). After the last round the data files are also written to data/C/.

Round 1 gives complete curves with low statistics early; round 2 only adds samples
(the chunk files of round 1 are reused). With --only-round k the samples of the earlier
rounds are neither computed nor expected: the zip holds just this round's share, and nothing
is written to data/C (the shares are combined by merge_rounds.py). Everything is resumable:
after an interruption run the same command again.
"""
import argparse
import glob
import json
import os
import platform
import shutil
import signal
import subprocess
import sys
import time
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
SCRIPT = {"marker": "run_marker.py", "spec": "run_spectral.py"}
PLANS = {
    # cheapest first, then the main result, the literature benchmark and the sy cross-check
    "production": [("spec", "main"), ("marker", "main"), ("marker", "bench"), ("marker", "sy")],
    "quick": [("marker", "quick"), ("spec", "quick")],
}
DEFAULT_ROUNDS = {"production": "20,full", "quick": "3,full"}


def versions():
    import numpy
    import scipy
    return dict(python=platform.python_version(), numpy=numpy.__version__, scipy=scipy.__version__,
                platform=platform.platform(), machine=platform.machine(), logical_cpus=os.cpu_count())


def rel(path):
    try:
        return os.path.relpath(path)
    except ValueError:  # another drive on Windows
        return path


def run(cmd):
    print("\n$ " + " ".join(rel(c) if os.path.exists(c) else c for c in cmd[1:]), flush=True)
    t0 = time.time()
    return wait_for(subprocess.Popen(cmd)), time.time() - t0


def wait_for(process):
    """Exit code of a child process. Ctrl-C reaches the child as well: it stops by itself and says what
    is kept, so it is given time to do that before the interruption is passed on."""
    try:
        return process.wait()
    except KeyboardInterrupt:
        signal.signal(signal.SIGINT, signal.SIG_IGN)  # no second interruption while the child winds down
        try:
            process.wait(timeout=5)
        except subprocess.TimeoutExpired:
            try:  # interrupted without the child knowing (e.g. `kill`): pass it on
                process.send_signal(signal.SIGINT)
                process.wait(timeout=30)
            except Exception:
                process.kill()
        raise


def chunk_progress(plan, root, cap, first):
    """(finished, all) chunk files of one round over the presets of the plan."""
    from tc import jobs, runner
    from tc.presets import MARKER_PRESETS, SPECTRAL_PRESETS
    done = total = 0
    for quantity, preset in plan:
        blocks = (MARKER_PRESETS if quantity == "marker" else SPECTRAL_PRESETS)[preset]
        tasks = jobs.make_tasks(blocks, quantity, preset, root, jobs.DEFAULT_CHUNK[quantity],
                                max_samples=cap, from_sample=first or None)
        total += len(tasks)
        done += sum(runner.is_done(t) for t in tasks)
    return done, total


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", choices=sorted(PLANS), default="production")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--rounds", help="comma-separated sample caps, e.g. '20,full' (default depends on the plan)")
    ap.add_argument("--root", default=os.path.join(HERE, "runs"))
    ap.add_argument("--only-round", type=int, metavar="K",
                    help="run just round K, without the samples of the earlier rounds (they run on another machine)")
    ap.add_argument("--pack-only", action="store_true",
                    help="compute nothing: collect and zip what is finished so far (for an early hand-back)")
    ap.add_argument("--skip-acceptance", action="store_true",
                    help="do not run acceptance.py before a later round that runs alone (only if it passed before)")
    args = ap.parse_args()

    rounds = (args.rounds or DEFAULT_ROUNDS[args.plan]).split(",")
    try:
        caps = [None if c.strip() == "full" else int(c) for c in rounds]
    except ValueError:
        ap.error(f"--rounds: '{','.join(rounds)}' is not a list of sample numbers, optionally ending in 'full'")
    finite = [c for c in caps if c is not None]
    if any(c is None for c in caps[:-1]) or finite != sorted(set(finite)) or any(c <= 0 for c in finite):
        ap.error("--rounds: the caps must increase, and only the last one may be 'full'")
    if args.only_round is not None and not 1 <= args.only_round <= len(rounds):
        ap.error(f"--only-round: there are {len(rounds)} rounds ({','.join(rounds)})")
    todo = range(1, len(rounds) + 1) if args.only_round is None else [args.only_round]
    plan = PLANS[args.plan]
    export = os.path.join(HERE, "export")
    info = dict(plan=args.plan, rounds=rounds, only_round=args.only_round, workers=args.workers,
                started=time.strftime("%Y-%m-%d %H:%M:%S"), steps=[], **versions())
    # A later round that runs alone shares no sample with the reference data, so the machine is checked first.
    alone = args.plan == "production" and args.only_round is not None and args.only_round > 1
    acc_root = os.path.join(HERE, "runs_acceptance")
    if alone and not args.pack_only and not args.skip_acceptance:
        print("\n===== acceptance: does this machine reproduce the cloud pilot? =====", flush=True)
        code, _ = run([sys.executable, os.path.join(HERE, "acceptance.py"), "--workers", str(args.workers),
                       "--root", acc_root])
        if code != 0:
            print("\nstopped before the production: the acceptance check did not pass (see above)")
            return code
    for k in todo:
        cap = caps[k - 1]
        # with --only-round the samples below `first` belong to an earlier round that runs elsewhere
        first = caps[k - 2] if args.only_round is not None and k > 1 else 0
        last = args.only_round is None and k == len(rounds)
        what = "all samples" if cap is None else f"first {cap} samples per point (rounded up to whole chunks)"
        if first:
            what = (f"samples {first} and beyond" if cap is None else f"samples {first} to {cap - 1}") \
                + " of every point (chunk boundaries rounded up); earlier samples are left to another machine"
        print(f"\n===== round {k} of {len(rounds)}: {what} =====", flush=True)
        if args.pack_only:
            print("packing only: nothing is computed", flush=True)
        span = (["--max-samples", str(cap)] if cap is not None else []) + (["--from-sample", str(first)] if first else [])
        for quantity, preset in plan:
            if args.pack_only:
                break
            cmd = [sys.executable, os.path.join(HERE, SCRIPT[quantity]), "--preset", preset,
                   "--workers", str(args.workers), "--root", args.root] + span
            code, seconds = run(cmd)
            info["steps"].append(dict(round=k, quantity=quantity, preset=preset, seconds=round(seconds, 1), exit=code))
            if code != 0:
                print(f"\nstopped: '{preset}' ({quantity}) ended with exit code {code}. "
                      f"Finished chunks are kept; run the same command again to resume.")
                return code
        tag = f"{args.plan}_round{k}" + ("only" if first else "")
        out_dir = os.path.join(export, tag)
        os.makedirs(out_dir, exist_ok=True)
        for stale in glob.glob(os.path.join(out_dir, "C_*.npz")):
            os.remove(stale)
        for quantity, preset in plan:
            base = [sys.executable, os.path.join(HERE, "collect.py"), quantity, preset, "--root", args.root, "--quiet"]
            # the round's own samples only: a zip never depends on what else happens to be in the run directory
            code, _ = run(base + ["--out", out_dir] + span + (["--allow-empty"] if first or args.pack_only else []))
            if code == 0 and last and not args.pack_only:
                code, _ = run(base)  # final location: data/C (or the run directory for quick presets)
            if code != 0:
                print(f"\nstopped: collecting '{preset}' ({quantity}) failed with exit code {code}")
                return code
        files = len(glob.glob(os.path.join(out_dir, "C_*.npz")))
        if files == 0:
            print(f"\nround {k}: no finished chunk yet, nothing to pack")
            return 1
        done, total = chunk_progress(plan, args.root, cap, first)
        acc_dir = os.path.join(out_dir, "acceptance")
        shutil.rmtree(acc_dir, ignore_errors=True)
        info.pop("acceptance", None)
        if alone and os.path.exists(os.path.join(acc_root, "result.json")):
            with open(os.path.join(acc_root, "result.json")) as f:
                info["acceptance"] = json.load(f)
            os.makedirs(acc_dir)
            for path in sorted(glob.glob(os.path.join(acc_root, "collected", "C_*.npz"))):
                shutil.copy2(path, acc_dir)
        info["finished_round"] = k
        info["sample_range"] = [first, cap]
        info["chunks_done"], info["chunks_total"], info["pack_only"] = done, total, args.pack_only
        info["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
        with open(os.path.join(out_dir, "run_info.json"), "w") as f:
            json.dump(info, f, indent=1)
        zpath = os.path.join(export, f"trackC_{tag}.zip")
        with zipfile.ZipFile(zpath, "w", zipfile.ZIP_STORED) as z:
            for path in sorted(glob.glob(os.path.join(out_dir, "*"))):
                if os.path.isfile(path):
                    z.write(path, os.path.basename(path))
            for path in sorted(glob.glob(os.path.join(acc_dir, "C_*.npz"))):
                z.write(path, "acceptance/" + os.path.basename(path))  # not data: the recomputed reference slice
        state = "complete" if done == total else f"UNFINISHED: {done} of {total} chunks"
        if alone:
            acc = info.get("acceptance")
            state += ", acceptance " + ("passed" if acc and acc["passed"] else "NOT passed" if acc else "NOT run")
        print(f"\nround {k} packed: {rel(zpath)}  ({files} data files, {os.path.getsize(zpath) / 1e6:.1f} MB, "
              f"{state})  <- send this file back", flush=True)
        if done < total:
            print("the same command without --pack-only continues the round; a later zip replaces this one")
    if args.only_round is not None:
        print(f"\nround {args.only_round} {'packed' if args.pack_only else 'finished'}. "
              f"This zip holds only this round's samples: combine it with the "
              f"other rounds by\n    python trackC/merge_rounds.py <zip of round 1> <zip of round 2> --plan {args.plan}")
    elif args.pack_only:
        print("\npacked what is finished; nothing was computed")
    else:
        print("\nall rounds finished")
    return 0


def _as_interrupt(signum, frame):
    raise KeyboardInterrupt


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, _as_interrupt)  # `kill` stops the run as cleanly as Ctrl-C
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        print("\ninterrupted. Finished chunks are kept; run the same command again to resume.")
        sys.exit(130)
