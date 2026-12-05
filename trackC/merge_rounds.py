#!/usr/bin/env python3
"""Combine the results of machines that each ran a share of the samples.

    python trackC/merge_rounds.py trackC_production_round1.zip trackC_production_round2only.zip --plan production

Every source is a zip written by run_all.py (or a directory of collected C_*.npz files).
Files of the same name are merged sample by sample and written to data/C (or --out DIR).
With --plan the result is also checked for completeness against the presets of that plan.

Exit code 0: merged (and complete, if --plan was given); 1: nothing to merge or incomplete;
2: the sources contradict each other (nothing is to be used before that is understood).
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np  # noqa: E402

import run_all  # noqa: E402
from tc import collecting, jobs, merging, presets  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def expected_samples(plan):
    """{file name: {W: number of samples}} of a complete run of the plan."""
    want = {}
    for quantity, preset in run_all.PLANS[plan]:
        blocks = (presets.MARKER_PRESETS if quantity == "marker" else presets.SPECTRAL_PRESETS)[preset]
        for t in jobs.make_tasks(blocks, quantity, preset, "", jobs.DEFAULT_CHUNK[quantity]):
            name = jobs.family_name(quantity, t["kind"], t["m"], t["EF"], t["L"], t["pbc"]) + ".npz"
            per_w = want.setdefault(name, {})
            per_w[t["W"]] = per_w.get(t["W"], 0) + t["s1"] - t["s0"]
    return want


def check_complete(results, plan):
    """Prints what is missing; returns the number of incomplete or missing files."""
    want = expected_samples(plan)
    got = {r["name"]: dict(zip((float(w) for w in r["W"]), (int(n) for n in r["nsamp"]))) for r in results}
    bad = 0
    for name in sorted(want):
        if name not in got:
            print(f"MISSING    {name}")
            bad += 1
            continue
        short = [(w, got[name].get(w, 0), n) for w, n in sorted(want[name].items()) if got[name].get(w, 0) < n]
        if short:
            bad += 1
            shown = ", ".join(f"W={w:g}: {have}/{n}" for w, have, n in short[:6])
            print(f"INCOMPLETE {name}: {shown}" + (f" and {len(short) - 6} more" if len(short) > 6 else ""))
    extra = sorted(set(got) - set(want))
    if extra:
        print(f"note: {len(extra)} files are not part of plan '{plan}': " + ", ".join(extra[:4])
              + (" ..." if len(extra) > 4 else ""))
    return bad, len(want)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sources", nargs="+", help="zips written by run_all.py, or directories of collected files")
    ap.add_argument("--out", default=os.path.join(REPO, "data", "C"), help="output directory (default: data/C)")
    ap.add_argument("--plan", choices=sorted(run_all.PLANS), help="check completeness against this plan")
    args = ap.parse_args()

    for src in args.sources:
        if not os.path.exists(src):
            print(f"not found: {src}")
            return 1
    out_abs = os.path.abspath(args.out)
    if any(os.path.isdir(s) and os.path.abspath(s) == out_abs for s in args.sources):
        print("the output directory must not be one of the sources")
        return 1
    try:
        results = merging.merge_sources(args.sources, args.out)
    except merging.MergeError as err:
        print(f"\nCONFLICT  {err}\n\nnothing of this merge is to be used until the difference is understood.")
        return 2
    if not results:
        print("no C_*.npz files in the sources")
        return 1

    for src in args.sources:
        info = merging.run_info(src)
        if not info:
            continue
        if "sample_range" in info:
            first, cap = info["sample_range"]
        else:  # written by version 0.2: the cap of the round that was packed
            rounds, k = info.get("rounds") or [], info.get("finished_round") or 0
            first, cap = 0, (int(rounds[k - 1]) if 0 < k <= len(rounds) and rounds[k - 1] != "full" else None)
        span = f"samples {first or 0} and beyond" if cap is None else f"samples {first or 0} to {cap - 1}"
        chunks = f", {info['chunks_done']} of {info['chunks_total']} chunks" if "chunks_total" in info else ""
        acc = info.get("acceptance")
        print(f"{os.path.basename(os.path.normpath(src))}: plan '{info.get('plan')}', {span}{chunks}"
              + (f", acceptance {'passed' if acc['passed'] else 'FAILED'} ({acc['samples']} samples)" if acc else "")
              + f"; numpy {info.get('numpy')}, scipy {info.get('scipy')}, {info.get('machine')}")
    print(f"merged {len(results)} files from {len(args.sources)} sources into {collecting.rel(args.out)}")
    print(f"{'file':40s} {'samples per W':>14s}  per source")
    for r in results:
        n = r["nsamp"]
        per_src = ", ".join(f"{lab}: {tot}" for lab, tot in zip(r["sources"], r["source_samples"]))
        print(f"{r['name']:40s} {f'{n.min()}-{n.max()}':>14s}  {per_src}")
    overlap = sum(r["overlap"] for r in results)
    worst = max(r["worst"] for r in results)
    if overlap:
        print(f"\n{overlap} samples were present in more than one source; they agree "
              f"(largest difference {worst:.1e})")
    else:
        print("\nno sample was present in more than one source")
    markers = [r for r in results if r["quantity"] == "marker"]
    if markers:
        sums = max(float(np.nanmax(np.abs(r["arrays"]["csum"]))) for r in markers)
        print(f"checks: max |sum of the marker over a sample| = {sums:.1e} (must be < 1e-9)")
    short = [(r["name"], len(r["short_mean_map"])) for r in results if r["short_mean_map"]]
    if short:
        print(f"note: the sources overlap partly at {sum(n for _, n in short)} (file, W) points in {len(short)} files. "
              f"All per-sample data are complete; only the stored mean marker map (cmap_mean) averages fewer samples "
              f"there, as recorded in cmap_nsamp.")
    if args.plan:
        bad, total = check_complete(results, args.plan)
        if bad:
            print(f"\n{bad} of {total} files of plan '{args.plan}' are missing or incomplete (the merged files are "
                  f"valid, the statistics are just not complete yet)")
            return 1
        print(f"\nall {total} files of plan '{args.plan}' hold the full number of samples")
    return 0


if __name__ == "__main__":
    sys.exit(main())
