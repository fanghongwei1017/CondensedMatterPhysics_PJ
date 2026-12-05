#!/usr/bin/env python3
"""Merge the chunk files of a run into data files (works on unfinished runs too).  Examples:

    python trackC/collect.py marker main            # -> data/C/C_marker_<kind>_m2.2_E0_L<L>.npz
    python trackC/collect.py marker bench --zip     # also packs the files into trackC/export/
    python trackC/collect.py spec main
"""
import argparse
import glob
import os
import sys
import time
import zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np  # noqa: E402

from tc import collecting, jobs  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
NOT_FOR_PAPER = ("quick", "pilot")  # checks only: never written into data/C


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("quantity", choices=["marker", "spec"])
    ap.add_argument("preset")
    ap.add_argument("--root", default=os.path.join(HERE, "runs"))
    ap.add_argument("--out", help="output directory (default: data/C; for quick/pilot: inside the run directory)")
    ap.add_argument("--zip", action="store_true", help="pack the collected files into trackC/export/")
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--allow-empty", action="store_true", help="exit quietly when the run has no chunk files")
    ap.add_argument("--from-sample", type=int, default=0, help="only chunks that start at or beyond this sample")
    ap.add_argument("--max-samples", type=int, help="only chunks that start below this sample")
    args = ap.parse_args()

    run = jobs.run_dir(args.root, args.quantity, args.preset)
    out_dir = args.out or (os.path.join(run, "collected") if args.preset in NOT_FOR_PAPER
                           else os.path.join(REPO, "data", "C"))
    fam_dirs = sorted(d for d in glob.glob(os.path.join(run, "C_*")) if os.path.isdir(d))
    if not fam_dirs:
        print(f"no chunk files under {run}")
        return 0 if args.allow_empty else 1
    written = []
    for fam in fam_dirs:
        res = collecting.collect_family(fam, out_dir, first=args.from_sample, stop=args.max_samples)
        if res is None:
            continue
        path, params, arr = res
        written.append(path)
        size = os.path.getsize(path) / 1e6
        print(f"{collecting.rel(path)}  ({size:.2f} MB, samples per W: {arr['nsamp'].min()}-{arr['nsamp'].max()})")
        if size > 20:
            print("   WARNING: larger than the 20 MB limit of the repository")
        if args.quiet:
            continue
        if args.quantity == "marker":
            mean, sem = collecting.mean_sem(arr["cbar"])
            worst = np.nanmax(np.abs(arr["csum"]))
            print("   W: " + " ".join(f"{w:6g}" for w in arr["W"]))
            print("   c: " + " ".join(f"{v:+6.3f}" for v in mean))
            print("   +-" + " ".join(f"{(0.0 if np.isnan(v) else v):6.3f}" for v in sem))
            print(f"   checks: max |sum over sample| = {worst:.1e} (must be < 1e-9), "
                  f"smallest distance of an occupied level to E_F = {np.nanmin(arr['etop']):.1e}")
        else:
            print("   W: " + " ".join(f"{w:6g}" for w in arr["W"]))
            print("   <IPR>: " + " ".join(f"{v:6.4f}" for v in np.nanmean(arr["ipr"], axis=(1, 2))))
    if not written:
        print(f"no chunk files in the selected range of samples under {run}")
        return 0 if args.allow_empty else 1
    if args.zip and written:
        os.makedirs(os.path.join(HERE, "export"), exist_ok=True)
        zpath = os.path.join(HERE, "export", f"trackC_{args.quantity}_{args.preset}_{time.strftime('%m%d-%H%M')}.zip")
        with zipfile.ZipFile(zpath, "w", zipfile.ZIP_STORED) as z:
            for p in written:
                z.write(p, os.path.basename(p))
        print(f"packed {len(written)} files into {collecting.rel(zpath)}  ({os.path.getsize(zpath) / 1e6:.1f} MB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
