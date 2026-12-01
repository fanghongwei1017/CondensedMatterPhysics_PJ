"""Image the dominant transmission eigenchannel with and without an edge."""

from __future__ import annotations

import json
from pathlib import Path

import kwant
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .plot_results import FIG_DIR
from .run_sweeps import DATA_DIR
from .clean_strip import IDENTITY_2
from .strip_transport import DISORDER, SAMPLE_ETA, random_field
from .verify_kwant import build_system


def eigenchannel(system: kwant.system.FiniteSystem, width: int, length: int):
    """Build the state with a unit incident flux in the best transmitting input."""
    scattering = kwant.smatrix(system, 0, check_hermiticity=False)
    _, singular_values, right_adj = np.linalg.svd(scattering.submatrix(1, 0))
    coefficients = right_adj[0].conj()
    incoming_states = kwant.wave_function(system, 0, check_hermiticity=False)(0)
    state = (coefficients @ incoming_states).reshape(-1, 2)
    site_density = np.sum(np.abs(state) ** 2, axis=1)
    profile = np.empty((width, length))
    for density, site in zip(site_density, system.sites):
        x, y = site.tag
        profile[y, x] = density
    return profile, singular_values[0] ** 2, scattering.transmission(1, 0)


def main() -> None:
    plt.style.use(Path(__file__).with_name("t04_transport.mplstyle"))
    width, length, mass, strength, trial = 40, 120, 2.2, 4, 0
    field = random_field(length, width, strength, "sigmaz", trial)
    # The same tiny absorption as in the scans regularizes near-bound states.
    onsite = field[..., None, None] * DISORDER["sigmaz"] - 1j * SAMPLE_ETA * IDENTITY_2
    profiles, eigenvalues, conductances = [], [], []
    for periodic in (False, True):
        device = build_system(width, length, mass, periodic_y=periodic, onsite_delta=onsite)
        profile, eigenvalue, conductance = eigenchannel(device, width, length)
        profiles.append(profile)
        eigenvalues.append(eigenvalue)
        conductances.append(conductance)
    normalization = np.max(profiles)
    central = profiles[0][:, length // 4:3 * length // 4]
    edge_fraction = (central[:4].sum() + central[-4:].sum()) / central.sum()
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    metadata = dict(M=width, L=length, m=mass, E_F=0, D="sigmaz", W=strength, realization=trial,
                    boundary_order=["open", "periodic"], kwant=kwant.__version__, eta_sample=SAMPLE_ETA,
                    seed="SeedSequence([2, 1, 4000, 0])", incoming_flux=1)
    np.savez_compressed(
        DATA_DIR / "B_edge_eigenchannel.npz", metadata=json.dumps(metadata), field=field,
        density=profiles, max_transmission=eigenvalues, conductance=conductances,
        edge_fraction_central=edge_fraction,
    )
    fig, axes = plt.subplots(2, 1, figsize=(6.8, 4.25), sharex=True, layout="constrained")
    for i, (ax, profile, g, title) in enumerate(zip(axes, profiles, conductances, ("Open strip", "Cylinder"))):
        image = ax.imshow(
            profile / normalization, origin="lower", aspect="auto", interpolation="nearest",
            extent=(-0.5, length - 0.5, -0.5, width - 0.5), cmap="magma",
            norm=mpl.colors.PowerNorm(0.48, vmin=0, vmax=1),
        )
        mantissa, exponent = f"{g:.2e}".split("e")
        amount = f"{g:.5f}" if g > 0.1 else rf"{mantissa}\times 10^{{{int(exponent)}}}"
        ax.set_title(f"({chr(97 + i)})  {title}    $g={amount}$", loc="left", fontsize=11)
        ax.set_ylabel("Transverse site $y$")
        ax.set_yticks((0, 10, 20, 30, 39))
        ax.tick_params(labelsize=9)
    axes[-1].set_xlabel(r"Longitudinal site $x$ (left lead $\to$ right lead)")
    axes[-1].set_xticks((0, 20, 40, 60, 80, 100, 119))
    bar = fig.colorbar(image, ax=list(axes), pad=0.025)
    bar.set_label("Relative wave intensity (common scale)", fontsize=9)
    bar.ax.tick_params(labelsize=9)
    fig.savefig(FIG_DIR / "B-edge-profile.pdf")
    fig.savefig(FIG_DIR / "B-edge-profile.png", dpi=235)
    plt.close(fig)
    print(f"Open/cylinder g: {conductances}; central open-strip edge fraction: {edge_fraction:.4%}")


if __name__ == "__main__":
    main()
