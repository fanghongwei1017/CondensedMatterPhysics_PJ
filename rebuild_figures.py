"""Rebuild the figures cited in the manuscript from this source archive."""
import json
import os
from pathlib import Path
import runpy
import sys

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from trackB.plot_results import ADDITIONS, ORIGINAL_SUITES, read_ensembles
from trackB.review_current import draw_maps


def run_script(path):
    plt.rcdefaults()
    runpy.run_path(str(ROOT / path), run_name="__main__")


def main():
    local = ROOT / "prb_calculations"
    prb = ROOT / "figs/trackB"
    local_data = ROOT / "data/prb_local"
    scba = runpy.run_path(str(local / "scba_maps.py"))
    with np.load(local_data / "scba_maps.npz") as a:
        scba["plot"](a["strengths"], a["energies"], a["sigma"], a["mass_lines"],
                     a["bare_mass_boundary"], float(a["real_branch_i2"]))
    for script in ("marker_figure.py", "spectra_plot.py", "overview.py"):
        run_script(local / script)

    run_script(prb / "B-device-schematic.py")
    plt.rcdefaults()
    with np.load(ROOT / "data/trackB/B_review_current.npz") as a:
        geometry = json.loads(str(a["metadata"]))
        maps = [dict(jx=jx, caroli=g) for jx, g in zip(a["jx"], a["caroli"])]
        draw_maps(maps, geometry["L"], geometry["M"])

    plt.rcdefaults()
    diagrams = runpy.run_path(str(prb / "build_prb_physics_schematics.py"))
    diagrams["setup_style"]()
    diagrams["build_schem1_edge_and_valley"]()
    diagrams["build_schem2_feynman_and_matrix"]()

    plt.rcdefaults()
    tested = runpy.run_path(str(prb / "build_prb_trackB_figures.py"))
    tested["setup_style"]()
    rows, _ = read_ensembles(ORIGINAL_SUITES)
    added, _ = read_ensembles(ADDITIONS)
    tested["build_weak_disorder_fig"](rows, added)
    tested["build_edge_topology_fig"](rows)
    tested["build_strong_disorder_fig"](rows, added)
    tested["build_appendix_benchmarks"](rows)
    run_script(prb / "build_prb_extended_figures.py")


if __name__ == "__main__":
    main()
