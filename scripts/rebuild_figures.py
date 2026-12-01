"""Rebuild the 17 figures cited in the joint manuscript from its numerical data."""
import json
import os
from pathlib import Path
import runpy
import sys

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))
from trackB.plot_results import ADDITIONS, ORIGINAL_SUITES, read_ensembles
from trackB.review_current import draw_maps


def run_script(path):
    plt.rcdefaults()
    runpy.run_path(str(path), run_name="__main__")
    plt.close("all")


def main():
    bulk = SRC / "bulk"
    track_b = SRC / "trackB"
    for group in ("bulk", "trackB"):
        (ROOT / "figs" / group).mkdir(parents=True, exist_ok=True)
    scba = runpy.run_path(str(bulk / "scba_maps.py"))
    with np.load(ROOT / "data" / "bulk" / "scba_maps.npz") as a:
        scba["plot"](a["strengths"], a["energies"], a["sigma"], a["mass_lines"],
                     a["bare_mass_boundary"], float(a["real_branch_i2"]))
    for script in ("marker_figure.py", "spectra_plot.py", "overview.py"):
        run_script(bulk / script)

    run_script(track_b / "B-device-schematic.py")
    plt.rcdefaults()
    with np.load(ROOT / "data/trackB/B_review_current.npz") as a:
        geometry = json.loads(str(a["metadata"]))
        maps = [dict(jx=jx, caroli=g) for jx, g in zip(a["jx"], a["caroli"])]
        draw_maps(maps, geometry["L"], geometry["M"])

    plt.rcdefaults()
    diagrams = runpy.run_path(str(track_b / "build_prb_physics_schematics.py"))
    diagrams["setup_style"]()
    diagrams["build_schem1_edge_and_valley"]()
    diagrams["build_schem2_feynman_and_matrix"]()

    plt.rcdefaults()
    tested = runpy.run_path(str(track_b / "build_prb_trackB_figures.py"))
    tested["setup_style"]()
    rows, _ = read_ensembles(ORIGINAL_SUITES)
    added, _ = read_ensembles(ADDITIONS)
    tested["build_weak_disorder_fig"](rows, added)
    tested["build_edge_topology_fig"](rows)
    tested["build_strong_disorder_fig"](rows, added)
    tested["build_appendix_benchmarks"](rows)
    run_script(track_b / "build_prb_extended_figures.py")


if __name__ == "__main__":
    main()
