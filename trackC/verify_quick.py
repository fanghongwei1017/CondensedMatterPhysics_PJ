#!/usr/bin/env python3
"""Check a local installation against reference numbers computed elsewhere.

Run the two 'quick' presets first (about one minute), then this script:

    python trackC/run_marker.py --preset quick
    python trackC/run_spectral.py --preset quick
    python trackC/collect.py marker quick --quiet
    python trackC/collect.py spec quick --quiet
    python trackC/verify_quick.py

It compares, in this order: the random-number stream, a reference Hamiltonian, the
bulk-averaged markers and the levels closest to E_F. Same seeds must give the same numbers
on every machine; a mismatch in an early step explains the later ones.
(--write regenerates the reference file; only needed after a deliberate change of conventions.)
"""
import argparse
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np  # noqa: E402

from tc import collecting, jobs, model  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, "reference", "quick_reference.npz")


def gather(root):
    out = {
        "V_sz_W4_s0_L8": model.disorder("sz", 4.0, 0, 8),
        "H_L4_sz_W3_s0_open": model.build_dense(4, 2.2, model.disorder("sz", 3.0, 0, 4), "sz"),
    }
    for quantity, key in (("marker", "cbar"), ("spec", "evals")):
        files = sorted(glob.glob(os.path.join(jobs.run_dir(root, quantity, "quick"), "collected", "C_*.npz")))
        for path in files:
            params, arr = collecting.load(path)
            stem = os.path.basename(path)[:-4]
            out[f"{stem}__W"] = arr["W"]
            out[f"{stem}__{key}"] = arr[key]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=os.path.join(HERE, "runs"))
    ap.add_argument("--write", action="store_true", help="write the reference file instead of checking")
    args = ap.parse_args()
    mine = gather(args.root)
    n_data = sum(1 for k in mine if k.startswith("C_"))
    if n_data == 0:
        print("no collected quick results found - run the commands in the docstring first")
        return 2
    if args.write:
        os.makedirs(os.path.dirname(REF), exist_ok=True)
        np.savez_compressed(REF, **mine)
        print(f"wrote {collecting.rel(REF)} with {len(mine)} arrays")
        return 0

    ref = np.load(REF)
    tol = {"V_": 1e-14, "H_": 1e-13, "cbar": 1e-6, "evals": 1e-7, "__W": 0.0}
    bad = 0
    for key in ref.files:
        t = next(v for k, v in tol.items() if k in key)
        if key not in mine:
            print(f"MISSING  {key}")
            bad += 1
            continue
        a, b = mine[key], ref[key]
        if a.shape != b.shape:
            print(f"SHAPE    {key}: {a.shape} here, {b.shape} in the reference")
            bad += 1
            continue
        both_nan = np.isnan(a.real) & np.isnan(b.real) if a.dtype.kind in "fc" else np.zeros(a.shape, bool)
        diff = np.abs(np.where(both_nan, 0, a - b)).max() if a.size else 0.0
        ok = np.isfinite(diff) and diff <= t
        bad += not ok
        print(f"{'ok      ' if ok else 'MISMATCH'} {key:44s} max |difference| = {diff:.1e}  (tolerance {t:.0e})")
    if bad:
        print(f"\n{bad} of {len(ref.files)} checks FAILED. If the first line (random stream) already fails, the numpy "
              f"version draws different random numbers; tell the team before producing data.")
        return 1
    print(f"\nall {len(ref.files)} checks passed: this machine reproduces the reference run")
    return 0


if __name__ == "__main__":
    sys.exit(main())
