"""Parameter sets for the production runs (CONVENTIONS.md, section 3).

A preset is a list of blocks; a block is one family of runs
    dict(kinds=[...], m=..., sizes=[...], W=[...], samples=...)
The marker presets use open boundaries, the spectral presets periodic ones.
"""
import numpy as np


def _grid(*parts):
    vals = set()
    for p in parts:
        vals.update(round(float(v), 4) for v in np.atleast_1d(p))
    return sorted(vals)


# main grid: 0 - 8 in steps of 0.5, refined to 0.25 in 2 - 4 and 5 - 7, plus the strong-disorder end
W_MAIN = _grid(np.arange(0, 8.01, 0.5), np.arange(2, 4.01, 0.25), np.arange(5, 7.01, 0.25), [8.5, 10, 12, 15])
W_COARSE = _grid(np.arange(0, 8.01, 1.0), [10, 12, 15])
W_BENCH = _grid([4, 5, 5.5, 5.75, 6, 6.25, 6.5, 7, 8])
W_SPEC = _grid(np.arange(1, 8.01, 0.5), [5.75, 6.25, 6.75, 9, 10, 11, 12, 13, 15, 18])

MARKER_PRESETS = {
    # one-minute end-to-end check; its output is compared with trackC/reference/
    "quick": [
        dict(kinds=["s0", "sz", "sx"], m=2.2, sizes=[12, 16], W=[0, 2, 3, 4, 5, 6, 7, 8], samples=6),
    ],
    # low-statistics dry run of the main preset at small sizes (what was run in the cloud)
    "pilot": [
        dict(kinds=["s0", "sz"], m=2.2, sizes=[16, 24], W=W_MAIN, samples=10),
        dict(kinds=["sx"], m=2.2, sizes=[16, 24], W=W_COARSE, samples=10),
    ],
    # C-3, main result: trivial side m = 2.2
    "main": [
        dict(kinds=["s0", "sz"], m=2.2, sizes=[24, 32, 40], W=W_MAIN, samples=50),
        dict(kinds=["sx"], m=2.2, sizes=[24, 32, 40], W=W_COARSE, samples=50),
    ],
    # sy is equivalent to sx by a 90-degree rotation; one size is enough to show it
    "sy": [
        dict(kinds=["sy"], m=2.2, sizes=[24], W=W_COARSE, samples=50),
    ],
    # C-2, literature benchmark: m = -1, s0 disorder, W_c = 6.01 +- 0.02 (arXiv:2606.03426)
    "bench": [
        dict(kinds=["s0"], m=-1.0, sizes=[16, 24, 32], W=W_BENCH, samples=100),
        dict(kinds=["s0"], m=-1.0, sizes=[40], W=W_BENCH, samples=50),
    ],
    # optional (C-8): topological side m = 1.8; sx disorder destroys the Chern phase early
    "topo": [
        dict(kinds=["s0", "sz", "sx"], m=1.8, sizes=[24, 32], W=_grid(np.arange(0, 5.01, 0.5)), samples=30),
    ],
    # optional (C-9): a few points at L = 48 (about 1.5 GB of memory per worker)
    "big": [
        dict(kinds=["s0", "sz"], m=2.2, sizes=[48], W=[3, 4, 5, 6, 6.5, 7, 8], samples=20),
    ],
}

SPECTRAL_PRESETS = {
    "quick": [
        dict(kinds=["s0", "sz"], m=2.2, sizes=[16, 24], W=[3, 5, 7, 9, 12], samples=10, k=16),
    ],
    "pilot": [
        dict(kinds=["s0", "sz"], m=2.2, sizes=[24, 32], W=[3, 4, 5, 6, 7, 8, 9, 10, 12, 15], samples=20, k=24),
    ],
    # C-4: levels and IPR near E_F = 0, s0 against sz
    "main": [
        dict(kinds=["s0", "sz"], m=2.2, sizes=[32, 48, 64], W=W_SPEC, samples=100, k=32),
    ],
    "big": [
        dict(kinds=["s0", "sz"], m=2.2, sizes=[96], W=[6, 7, 8, 9, 10, 12, 15], samples=50, k=32),
    ],
}


def fmt_num(v):
    """2.2 -> '2.2', -1.0 -> '-1', 0.0 -> '0' (used in file names)."""
    return f"{float(v):g}"
