#!/usr/bin/env python3
"""Acceptance check: local production data against the cloud pilot runs.

The pilot runs used the same seeds as the first samples of the production presets
(marker: L = 24 at m = 2.2, L = 16 and 24 at m = -1; spectral: L = 32). Wherever a
production file and a pilot file share (W, sample), the numbers must be identical up
to round-off. This proves that the production machine, library versions and conventions
reproduce the reference before any new statistics are trusted.

    python trackC/check_against_pilot.py                       # data/C against trackC/reference/pilot
    python trackC/check_against_pilot.py --data trackC/export/production_round1
"""
import argparse
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np  # noqa: E402

from tc import collecting  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
TOL = {"marker": 1e-6, "spec": 1e-7}
SHIFT = 1e-7  # shift-invert point used by tc.spectral.lowest_states (relative to E_F)


def nearest_levels(evals, k, EF):
    """The k levels closest to the shift-invert point, sorted (pilot and production differ in k)."""
    order = np.argsort(np.abs(evals - (EF + SHIFT)))[:k]
    return np.sort(evals[order])


def compare(ref_path, new_path):
    """Returns (number of compared samples, max |difference|, number of seed mismatches)."""
    p_ref, a_ref = collecting.load(ref_path)
    p_new, a_new = collecting.load(new_path)
    quantity = p_ref["quantity"]
    key = "cbar" if quantity == "marker" else "evals"
    n, worst, seed_bad = 0, 0.0, 0
    for i_ref, W in enumerate(a_ref["W"]):
        hit = np.where(np.isclose(a_new["W"], W))[0]
        if hit.size == 0:
            continue
        i_new = int(hit[0])
        ns = min(a_ref[key].shape[1], a_new[key].shape[1])
        for s in range(ns):
            r, x = a_ref[key][i_ref, s], a_new[key][i_new, s]
            if not (np.all(np.isfinite(r)) and np.all(np.isfinite(x))):
                continue  # sample not finished in one of the two runs
            if quantity == "spec":
                k = min(r.size, x.size)
                r, x = nearest_levels(r, k, p_ref["E_F"]), nearest_levels(x, k, p_new["E_F"])
            worst = max(worst, float(np.max(np.abs(r - x))))
            seed_bad += not np.array_equal(a_ref["seeds"][i_ref, s], a_new["seeds"][i_new, s])
            n += 1
    return quantity, n, worst, seed_bad


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default=os.path.join(REPO, "data", "C"), help="directory with the collected files to check")
    ap.add_argument("--ref", default=os.path.join(HERE, "reference", "pilot"))
    args = ap.parse_args()
    refs = sorted(glob.glob(os.path.join(args.ref, "C_*.npz")))
    if not refs:
        print(f"no reference files in {args.ref}")
        return 2
    checked = failed = 0
    for ref_path in refs:
        name = os.path.basename(ref_path)
        new_path = os.path.join(args.data, name)
        if not os.path.exists(new_path):
            print(f"-        {name:38s} not produced yet")
            continue
        quantity, n, worst, seed_bad = compare(ref_path, new_path)
        if n == 0:
            print(f"-        {name:38s} no common finished samples yet")
            continue
        ok = worst <= TOL[quantity] and seed_bad == 0
        checked += 1
        failed += not ok
        print(f"{'ok      ' if ok else 'MISMATCH'} {name:38s} {n:4d} common samples, max |difference| = {worst:.1e}"
              f" (tolerance {TOL[quantity]:.0e})" + (f", {seed_bad} seed mismatches" if seed_bad else ""))
    if checked == 0:
        print("\nnothing could be compared: collect the production runs first (collect.py or run_all.py)")
        return 2
    if failed:
        print(f"\n{failed} of {checked} files do NOT reproduce the pilot. Stop and report before producing more data: "
              f"first run trackC/verify_quick.py to see whether the random stream or the Hamiltonian differs.")
        return 1
    print(f"\nall {checked} comparable files reproduce the cloud pilot sample by sample")
    return 0


if __name__ == "__main__":
    sys.exit(main())
