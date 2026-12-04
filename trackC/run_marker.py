#!/usr/bin/env python3
"""Local Chern marker, open L x L samples.  Examples:

    python trackC/run_marker.py --list
    python trackC/run_marker.py --preset quick                 # one-minute check of the installation
    python trackC/run_marker.py --preset main --bench          # time estimate on this machine
    python trackC/run_marker.py --preset main --workers 8      # production; rerun to resume
    python trackC/run_marker.py --preset main --status
"""
import os
import sys

# one linear-algebra thread per worker process; must be set before numpy is imported
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from tc import runner  # noqa: E402

if __name__ == "__main__":
    sys.exit(runner.main("marker"))
