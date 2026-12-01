"""Cross-check the clean strip with Kwant's scattering matrix."""

from __future__ import annotations

from math import isfinite

import kwant
import numpy as np

from .clean_strip import (
    IDENTITY_2,
    LEAD_MASS,
    LEAD_POTENTIAL,
    SIGMA_Z,
    TX,
    TY,
    arguments,
    clean_conductance,
)

AGREEMENT_TOLERANCE = 1e-8


def build_system(
    width: int,
    length: int,
    mass: float,
    *,
    onsite_delta: np.ndarray | None = None,
    periodic_y: bool = False,
    lead_mass: float = LEAD_MASS,
    lead_potential: float = LEAD_POTENTIAL,
) -> kwant.system.FiniteSystem:
    """Build the same device site by site, independently of the RGF blocks."""
    lattice = kwant.lattice.square(norbs=2)
    sample = kwant.Builder()
    onsite = mass * SIGMA_Z

    for x in range(length):
        for y in range(width):
            site = lattice(x, y)
            sample[site] = onsite if onsite_delta is None else onsite + onsite_delta[x, y]
            if x > 0:
                sample[site, lattice(x - 1, y)] = TX
            if y > 0:
                sample[site, lattice(x, y - 1)] = TY
        if periodic_y:
            sample[lattice(x, 0), lattice(x, width - 1)] = TY

    left = kwant.Builder(kwant.TranslationalSymmetry((-1, 0)))
    lead_onsite = lead_mass * SIGMA_Z + lead_potential * IDENTITY_2
    for y in range(width):
        site = lattice(0, y)
        left[site] = lead_onsite
        left[site, lattice(-1, y)] = TX
        if y > 0:
            left[site, lattice(0, y - 1)] = TY
    if periodic_y:
        left[lattice(0, 0), lattice(0, width - 1)] = TY

    sample.attach_lead(left)
    sample.attach_lead(left.reversed())
    return sample.finalized()


def main() -> None:
    args = arguments(__doc__)
    print(f"Kwant {kwant.__version__} | W=0 | M={args.width} | L={args.length} | E_F={args.energy:g}")
    print("     m               RGF             Kwant          |delta|   lead modes")
    max_difference = 0.0

    for mass in args.mass:
        rgf = clean_conductance(args.width, args.length, mass, args.energy, args.lead_eta)
        system = build_system(args.width, args.length, mass)
        scattering = kwant.smatrix(system, args.energy)
        kwant_value = scattering.transmission(1, 0)
        modes = scattering.num_propagating(0)
        difference = abs(rgf - kwant_value)
        if not isfinite(difference):
            raise SystemExit(f"Non-finite conductance at m={mass:g}")
        max_difference = max(max_difference, difference)
        print(f"{mass:6g}   {rgf:15.10g}   {kwant_value:15.10g}   {difference:12.4g}   {modes:10d}")

    if max_difference > AGREEMENT_TOLERANCE:
        raise SystemExit(f"FAIL: maximum absolute difference {max_difference:.4g} exceeds 1e-8.")
    print(f"PASS: maximum absolute difference {max_difference:.4g} <= 1e-8.")


if __name__ == "__main__":
    main()
