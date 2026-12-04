#!/usr/bin/env python3
"""Write the 4 x 4 reference Hamiltonian of CONVENTIONS.md section 8 (last item) for the three-way check.

The disorder values do NOT use a track seed (those differ between tracks by design): they are
    V = numpy.random.default_rng(12345).uniform(-W/2, W/2, 16),   W = 3, in site order i = x * 4 + y
Parameters: m = 2.2, sz disorder, open and periodic boundaries.
Each track builds the same matrix with its own code and compares element by element with
    trackC/reference/H_ref_L4_open.npy   and   trackC/reference/H_ref_L4_pbc.npy

    python trackC/dump_reference_matrix.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np  # noqa: E402

from tc import model  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))

if __name__ == "__main__":
    L, m, W, kind = 4, 2.2, 3.0, "sz"
    V = np.random.default_rng(12345).uniform(-W / 2, W / 2, L * L)
    os.makedirs(os.path.join(HERE, "reference"), exist_ok=True)
    print("V =", np.array2string(V, precision=6, max_line_width=100))
    for pbc in (False, True):
        H = model.build_dense(L, m, V, kind, pbc=pbc)
        name = f"H_ref_L4_{'pbc' if pbc else 'open'}.npy"
        np.save(os.path.join(HERE, "reference", name), H)
        E = np.linalg.eigvalsh(H)
        print(f"{name}: shape {H.shape}, sum |H|^2 = {np.sum(np.abs(H) ** 2):.10f}, "
              f"lowest eigenvalue = {E[0]:.10f}, smallest |E| = {np.abs(E).min():.10f}")
    print("block H[r + x, r] for r = (0, 0):  (rows 8-9, columns 0-1)\n", H[8:10, 0:2])
    print("block H[r + y, r] for r = (0, 0):  (rows 2-3, columns 0-1)\n", H[2:4, 0:2])
