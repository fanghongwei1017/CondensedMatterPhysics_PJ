#!/usr/bin/env python3
"""Run the whole Track C production in rounds and pack the results for hand-back.

    python trackC/run_all.py --workers 8                  # production: round 1 (20 samples), round 2 (all)
    python trackC/run_all.py --workers 8 --rounds full    # production in a single round
    python trackC/run_all.py --plan quick --workers 2     # one-minute rehearsal with the quick presets

A round runs every preset of the plan with at most the round's number of samples per point,
collects what exists into trackC/export/round<k>/ and writes ONE zip per round
(data files + run_info.json). After the last round the data files are also written to data/C/.

Round 1 gives complete curves with low statistics early; round 2 only adds samples
(the chunk files of round 1 are reused). Everything is resumable: after an interruption
run the same command again.
"""
import argparse
import glob
import json
import os
import platform
import subprocess
import sys
import time
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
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
    code = subprocess.call(cmd)
    return code, time.time() - t0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", choices=sorted(PLANS), default="production")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--rounds", help="comma-separated sample caps, e.g. '20,full' (default depends on the plan)")
    ap.add_argument("--root", default=os.path.join(HERE, "runs"))
    args = ap.parse_args()

    rounds = (args.rounds or DEFAULT_ROUNDS[args.plan]).split(",")
    plan = PLANS[args.plan]
    export = os.path.join(HERE, "export")
    info = dict(plan=args.plan, rounds=rounds, workers=args.workers, started=time.strftime("%Y-%m-%d %H:%M:%S"),
                steps=[], **versions())
    for k, cap in enumerate(rounds, start=1):
        last = k == len(rounds)
        print(f"\n===== round {k} of {len(rounds)}: " +
              ("all samples" if cap == "full" else f"first {cap} samples per point (rounded up to whole chunks)")
              + " =====", flush=True)
        for quantity, preset in plan:
            cmd = [sys.executable, os.path.join(HERE, SCRIPT[quantity]), "--preset", preset,
                   "--workers", str(args.workers), "--root", args.root]
            if cap != "full":
                cmd += ["--max-samples", str(int(cap))]
            code, seconds = run(cmd)
            info["steps"].append(dict(round=k, quantity=quantity, preset=preset, seconds=round(seconds, 1), exit=code))
            if code != 0:
                print(f"\nstopped: '{preset}' ({quantity}) ended with exit code {code}. "
                      f"Finished chunks are kept; run the same command again to resume.")
                return code
        out_dir = os.path.join(export, f"{args.plan}_round{k}")
        os.makedirs(out_dir, exist_ok=True)
        for stale in glob.glob(os.path.join(out_dir, "C_*.npz")):
            os.remove(stale)
        for quantity, preset in plan:
            base = [sys.executable, os.path.join(HERE, "collect.py"), quantity, preset, "--root", args.root, "--quiet"]
            code, _ = run(base + ["--out", out_dir])
            if code == 0 and last:
                code, _ = run(base)  # final location: data/C (or the run directory for quick presets)
            if code != 0:
                print(f"\nstopped: collecting '{preset}' ({quantity}) failed with exit code {code}")
                return code
        info["finished_round"] = k
        info["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
        with open(os.path.join(out_dir, "run_info.json"), "w") as f:
            json.dump(info, f, indent=1)
        zpath = os.path.join(export, f"trackC_{args.plan}_round{k}.zip")
        with zipfile.ZipFile(zpath, "w", zipfile.ZIP_STORED) as z:
            for path in sorted(glob.glob(os.path.join(out_dir, "*"))):
                z.write(path, os.path.basename(path))
        files = len(glob.glob(os.path.join(out_dir, "C_*.npz")))
        print(f"\nround {k} packed: {rel(zpath)}  ({files} data files, "
              f"{os.path.getsize(zpath) / 1e6:.1f} MB)  <- send this file back", flush=True)
    print("\nall rounds finished")
    return 0


if __name__ == "__main__":
    sys.exit(main())
