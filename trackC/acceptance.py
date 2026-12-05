#!/usr/bin/env python3
"""Check that this machine reproduces the cloud pilot before it produces new samples.

    python trackC/acceptance.py --workers 8

A machine that runs only a later round (samples 20 and beyond) never computes the samples the
cloud pilot holds, so its production data cannot be compared with the reference. This script
recomputes a small slice of the FIRST samples of the production presets into a directory of
its own (trackC/runs_acceptance, a few CPU-minutes), collects it and compares it sample by
sample with trackC/reference/pilot. Nothing written here enters the production data.

run_all.py --only-round 2 runs this check by itself before it computes anything, and packs the
recomputed slice (folder acceptance/ of the zip) so that the check can be repeated elsewhere.

Exit code 0: every reference file is reproduced; anything else: do not start the production.
"""
import argparse
import glob
import json
import os
import platform
import signal
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import check_against_pilot  # noqa: E402
import run_all  # noqa: E402
from tc import collecting  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = {"marker": "run_marker.py", "spec": "run_spectral.py"}
# (quantity, preset, restriction): together they cover all seven pilot files
SLICES = [
    ("spec", "main", ["--sizes", "32", "--max-samples", "10"]),
    ("marker", "bench", ["--sizes", "16,24", "--max-samples", "5"]),
    ("marker", "main", ["--sizes", "24", "--max-samples", "5"]),
]


def run(cmd):
    print("\n$ " + " ".join(collecting.rel(c) if os.path.exists(c) else c for c in cmd[1:]), flush=True)
    return run_all.wait_for(subprocess.Popen(cmd))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--root", default=os.path.join(HERE, "runs_acceptance"))
    ap.add_argument("--ref", default=os.path.join(HERE, "reference", "pilot"))
    args = ap.parse_args()

    refs = sorted(glob.glob(os.path.join(args.ref, "C_*.npz")))
    if not refs:
        print(f"no reference files in {args.ref}: the package is incomplete")
        return 2
    t0 = time.time()
    out_dir = os.path.join(args.root, "collected")
    for quantity, preset, restriction in SLICES:
        code = run([sys.executable, os.path.join(HERE, SCRIPT[quantity]), "--preset", preset,
                    "--workers", str(args.workers), "--root", args.root] + restriction)
        if code != 0:
            print(f"\nstopped: '{preset}' ({quantity}) ended with exit code {code}; run the same command again to resume")
            return code
        code = run([sys.executable, os.path.join(HERE, "collect.py"), quantity, preset, "--root", args.root,
                    "--out", out_dir, "--quiet"])
        if code != 0:
            print(f"\nstopped: collecting '{preset}' ({quantity}) failed with exit code {code}")
            return code

    print(f"\ncomparison with the cloud pilot ({collecting.rel(args.ref)}):")
    failed, samples, largest = [], 0, 0.0
    for ref_path in refs:
        name = os.path.basename(ref_path)
        new_path = os.path.join(out_dir, name)
        if not os.path.exists(new_path):
            print(f"MISSING  {name}")
            failed.append(name)
            continue
        quantity, n, worst, seed_bad = check_against_pilot.compare(ref_path, new_path)
        tol = check_against_pilot.TOL[quantity]
        ok = n > 0 and worst <= tol and seed_bad == 0
        samples += n
        largest = max(largest, worst)
        print(f"{'ok      ' if ok else 'MISMATCH'} {name:38s} {n:4d} common samples, max |difference| = {worst:.1e}"
              f" (tolerance {tol:.0e})" + (f", {seed_bad} seed mismatches" if seed_bad else ""))
        if not ok:
            failed.append(name)
    minutes = (time.time() - t0) / 60
    import numpy
    import scipy
    with open(os.path.join(args.root, "result.json"), "w") as f:
        json.dump(dict(passed=not failed, reference_files=len(refs), failed_files=failed, samples=samples,
                       largest_difference=largest, checked=time.strftime("%Y-%m-%d %H:%M:%S"),
                       python=platform.python_version(), numpy=numpy.__version__, scipy=scipy.__version__), f, indent=1)
    if failed:
        print(f"\nACCEPTANCE FAILED for {len(failed)} of {len(refs)} reference files ({minutes:.1f} min). "
              f"Do not start the production on this machine. Run\n    python trackC/verify_quick.py\n"
              f"after the quick plan (python trackC/run_all.py --plan quick) to see whether the random numbers "
              f"or the Hamiltonian differ, and report the output.")
        return 1
    print(f"\nacceptance passed: all {len(refs)} reference files reproduced sample by sample "
          f"({samples} samples, largest difference {largest:.1e}, {minutes:.1f} min). "
          f"This machine may produce data.")
    return 0


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, run_all._as_interrupt)  # `kill` stops the check as cleanly as Ctrl-C
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        print("\ninterrupted. Finished chunks are kept; run the same command again to resume.")
        sys.exit(130)
