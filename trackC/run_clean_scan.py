#!/usr/bin/env python3
"""Bulk-averaged Chern marker of the CLEAN model against the mass m (open L x L sample, E_F = 0).

    python trackC/run_clean_scan.py            # L = 24, m = 1.9 ... 3.0  ->  data/C/C_marker_clean_m1.9-3_E0_L24.npz

Used to test the mass-renormalisation picture at weak disorder: the disorder-averaged marker at
strength W is compared with the clean marker at the Born mass mbar = m - s_D (W^2/12) I(m)
(figs/C/marker_born_mass.py). One diagonalisation per m, no random numbers; about half a minute.
"""
import argparse
import json
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np  # noqa: E402

from tc import collecting, marker, model, runner  # noqa: E402

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
M_GRID = np.round(np.concatenate([np.arange(1.90, 2.30, 0.02), np.arange(2.30, 3.01, 0.05)]), 4)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--size", type=int, default=24)
    ap.add_argument("--out", default=os.path.join(REPO, "data", "C"))
    args = ap.parse_args()
    L = args.size
    rows = []
    for m in M_GRID:
        H = model.build_dense(L, float(m), np.zeros(L * L), "s0")   # W = 0: the disorder type is irrelevant
        s = marker.marker_sample(H, L, 0.0)
        rows.append((s["cbar"], s["csum"], s["etop"], s["nocc"], s["ring"]))
    params = dict(track="C", quantity="marker", disorder="none (clean)", m=[float(x) for x in M_GRID], E_F=0.0, L=L,
                  boundary="open", W=0.0, samples=1,
                  marker="c(r) = -4 pi Im sum_alpha <r alpha|P x Q y P|r alpha>, P = states with E < E_F",
                  bulk_region="cbar: central (L/2) x (L/2) block; ring[d]: square ring at depth d",
                  eigensolver="scipy.linalg.eigh(driver='evr', subset_by_value=(-inf, E_F))")
    os.makedirs(args.out, exist_ok=True)
    path = os.path.join(args.out, f"C_marker_clean_m{M_GRID[0]:g}-{M_GRID[-1]:g}_E0_L{L}.npz")
    np.savez_compressed(path, params=json.dumps(params), code_version=runner.code_version(), m=M_GRID,
                        cbar=np.array([r[0] for r in rows]), csum=np.array([r[1] for r in rows]),
                        etop=np.array([r[2] for r in rows]), nocc=np.array([r[3] for r in rows]),
                        ring=np.array([r[4] for r in rows]))
    print(f"{collecting.rel(path)}: {len(rows)} values of m, max |sum of the marker| = "
          f"{max(abs(r[1]) for r in rows):.1e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
