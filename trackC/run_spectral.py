#!/usr/bin/env python3
"""Levels and inverse participation ratios near E_F, periodic L x L samples.  Examples:

    python trackC/run_spectral.py --preset quick
    python trackC/run_spectral.py --preset main --bench
    python trackC/run_spectral.py --preset main --workers 8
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
    sys.exit(runner.main("spec"))
