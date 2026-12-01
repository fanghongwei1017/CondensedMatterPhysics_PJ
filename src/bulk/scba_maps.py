"""Reproduce the SCBA mass and spectral diagnostics in the joint manuscript.

Run from any directory with Python, NumPy, SciPy and Matplotlib installed.
The calculation analytically integrates over ky and uses midpoint quadrature
over kx. A positive imaginary energy selects the retarded solution.
"""
from __future__ import annotations

from pathlib import Path
import csv

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
import numpy as np
from scipy.optimize import brentq, root


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "bulk"
FIGS = ROOT / "figs" / "bulk"
ETA = 0.005
N_KX = 384


class BrillouinZone:
    def __init__(self, nk):
        kx = (np.arange(nk) + 0.5) * np.pi / nk
        self.cx = np.cos(kx)
        self.sx2 = np.sin(kx) ** 2

    def local_green(self, z, mass):
        # The determinant at fixed kx is a + b cos(ky). Select the square
        # root for which the pole inside the unit circle has |b/(a+q)| < 1.
        h = mass + self.cx
        a = z * z - self.sx2 - 1.0 - h * h
        b = -2.0 * h
        q = np.sqrt((a + b) * (a - b) + 0j)
        q = np.where((a * q.conj()).real < 0.0, -q, q)
        return np.array([(z / q).mean(), ((h - b / (a + q)) / q).mean()])

    def self_energy(self, w, energy, eta, sign, start, bare=2.2):
        variance = w * w / 12.0
        if not variance:
            return np.zeros(2, dtype=complex)
        def fixed(sigma):
            g = self.local_green(energy + 1j * eta - sigma[0], bare + sigma[1])
            return variance * np.array([g[0], sign * g[1]])
        def residual(x):
            sigma = np.ascontiguousarray(x).view(np.complex128)
            return (fixed(sigma) - sigma).view(np.float64)
        def physical(sigma):
            return max((sigma[0] + sigma[1]).imag, (sigma[0] - sigma[1]).imag) < 1e-10
        estimate = np.asarray(start, dtype=complex)
        sol = root(residual, estimate.view(np.float64), method="hybr", tol=1e-10)
        candidate = sol.x.view(np.complex128)
        if physical(candidate) and np.max(np.abs(fixed(candidate) - candidate)) < 1e-9:
            return candidate
        # A damped resolvent iteration preserves causality in each orbital.
        # It also recovers the physical solution if the root solver selects
        # another algebraic branch close to a band edge.
        if not physical(estimate):
            estimate = np.array([-0.1j, 0j])
        for _ in range(6000):
            target = fixed(estimate)
            if np.max(np.abs(estimate - target)) < 1e-10 and physical(target):
                return target
            estimate = 0.5 * (estimate + target)
        raise RuntimeError(f"SCBA failed to converge at {w=}, {energy=}, {eta=}, {sign=}.")

    def mass_two_boundary(self, w, eta):
        var = w * w / 12.0
        if not var:
            return 2.0, 2.0
        def residual(rate):
            g0, _ = self.local_green(1j * rate, 2.0)
            return rate - eta + var * g0.imag
        rate = brentq(residual, eta, eta + 1.1 * np.sqrt(var), xtol=1e-13)
        _, gz = self.local_green(1j * rate, 2.0)
        return 2.0 - var * gz.real, 2.0 + var * gz.real


def energy_maps(bz, strengths, energies, sign):
    sigma = np.zeros((len(energies), len(strengths), 2), dtype=complex)
    for iw, w in enumerate(strengths):
        for ie, energy in enumerate(energies):
            guess = sigma[ie - 1, iw] if ie else sigma[0, max(0, iw - 1)]
            sigma[ie, iw] = bz.self_energy(w, energy, ETA, sign, guess)
    return sigma


def write_checks(bz, fine, strengths, energies, maps):
    rows = []
    for sign, array in zip((1, -1), maps):
        for w, e in ((1.0, 0.3), (2.5, 0.0), (3.0, 0.1), (4.0, 0.0),
                     (4.0, 0.15), (4.5, 0.25), (5.0, 0.0), (5.5, 0.4)):
            iw, ie = np.argmin(abs(strengths - w)), np.argmin(abs(energies - e))
            w, e = strengths[iw], energies[ie]
            initial = array[ie, iw]
            for grid, nk, eta in ((bz, N_KX, ETA), (fine, N_KX * 2, ETA),
                                  (fine, N_KX * 2, ETA / 2)):
                part = grid.self_energy(w, e, eta, sign, initial)
                initial = part
                rows.append(dict(sign=sign, w=w, energy=e, nkx=nk, eta=eta,
                                 mbar=2.2 + part[1].real, ebar=e - part[0].real,
                                 gamma=-part[0].imag))
    with (DATA / "scba_resolution.csv").open("w", encoding="utf-8", newline="") as f:
        table = csv.DictWriter(f, fieldnames=rows[0])
        table.writeheader()
        table.writerows(rows)


def plot(strengths, energies, maps, masses, boundary, i2):
    plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix",
                         "font.size": 9.5, "axes.titlesize": 10.5, "legend.fontsize": 8,
                         "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(2, 2, figsize=(7.0, 4.65), layout="constrained")
    blue, red, gray = "#23649b", "#b94736", "#596675"
    labels = (r"$\sigma_0,\sigma_z$", r"$\sigma_x,\sigma_y$")
    p = ax[0, 0]
    for y, color, label in zip(masses.T, (blue, red), labels):
        p.plot(strengths, y, color=color, label=label, lw=1.8)
    p.axhline(2, color=gray, ls=":", lw=1.1)
    p.set(xlim=(0, strengths[-1]), xlabel="$W$", ylabel=r"$\bar m$",
          title=r"(a)  Renormalized mass, $m=2.2$, $E_F=0$")
    p.legend(loc="upper left", frameon=False)

    p = ax[0, 1]
    for idx, (sign, color) in enumerate(zip((1, -1), (blue, red))):
        p.plot(strengths, boundary[:, idx], color=color, lw=1.8)
        p.plot(strengths, 2 + sign * strengths**2 / 12 * i2, color=color, ls="--", lw=1.1)
        p.plot(np.sqrt(12 * 0.2 / i2), 2 + sign * 0.2, "o", ms=3.5, color=color)
    p.set(xlim=(0, strengths[-1]), xlabel="$W$", ylabel="Bare mass $m$",
          title=r"(b)  Mass-inversion reference, $E_F=0$")
    p.legend(handles=[
        Line2D([], [], color=gray, lw=1.6, label="Retarded branch"),
        Line2D([], [], color=gray, lw=1.2, ls="--", label=r"$\Gamma=0$ branch"),
    ], loc="upper left", frameon=False)

    full_energy = np.r_[-energies[:0:-1], energies]
    for col, (sigma, label) in enumerate(zip(maps, labels)):
        p = ax[1, col]
        mbar = 2.2 + sigma[:, :, 1].real
        ebar = energies[:, None] - sigma[:, :, 0].real
        gamma = np.maximum(0, -sigma[:, :, 0].imag)
        def symmetric(z):
            return np.concatenate([z[:0:-1], z], axis=0)
        color = p.pcolormesh(strengths, full_energy, symmetric(np.maximum(gamma, 1e-4)),
                             shading="nearest", cmap="YlGnBu", norm=LogNorm(1e-4, 1.0),
                             rasterized=True)
        if (mbar.min() < 2 < mbar.max()):
            p.contour(strengths, full_energy, symmetric(mbar), [2.0], colors=[red], linewidths=1.2)
        edge = abs(mbar - 2) - abs(ebar)
        p.contour(strengths, full_energy, symmetric(edge), [0.0], colors=["#342a3e"],
                  linestyles="--", linewidths=1.1)
        p.set(xlim=(0, strengths[-1]), ylim=(full_energy[0], full_energy[-1]), xlabel="$W$",
              ylabel="$E_F$", title=f"({'cd'[col]})  {label}, $m=2.2$")
    fig.colorbar(color, ax=ax[1, :], shrink=0.94, pad=0.025,
                 label=r"$-\mathrm{Im}\,\Sigma_0$", ticks=[1e-4, 1e-3, 1e-2, 1e-1, 1])
    fig.savefig(FIGS / "scba_diagnostics.pdf", dpi=260)
    plt.close(fig)


def main():
    DATA.mkdir(exist_ok=True, parents=True)
    FIGS.mkdir(exist_ok=True, parents=True)
    bz, fine = BrillouinZone(N_KX), BrillouinZone(2 * N_KX)
    strengths = np.linspace(0.0, 5.5, 111)
    energies = np.linspace(0.0, 0.45, 91)
    maps = [energy_maps(bz, strengths, energies, sign) for sign in (1, -1)]
    # Small-eta E=0 lines are distinct from the finite-eta energy maps.
    mass_eta = 1e-5
    masses = np.empty((strengths.size, 2))
    for iw, w in enumerate(strengths):
        for j, sign in enumerate((1, -1)):
            guess = maps[j][0, iw]
            s = fine.self_energy(w, 0.0, mass_eta, sign, guess)
            masses[iw, j] = 2.2 + s[1].real
    boundary = np.array([fine.mass_two_boundary(w, mass_eta) for w in strengths])
    # The existing continuous-BZ quadrature resolves the narrow critical
    # region that a fixed momentum grid at E=0 would miss.
    with (ROOT / "data" / "trackB" / "B_review_scba_grid.csv").open() as f:
        i2 = next(float(row["i_at_two"]) for row in csv.DictReader(f) if row["nk"] == "continuum")
    np.savez_compressed(DATA / "scba_maps.npz", strengths=strengths, energies=energies,
                        signs=[1, -1], sigma=np.asarray(maps), eta=ETA, nkx=N_KX,
                        mass_lines=masses, bare_mass_boundary=boundary, mass_eta=mass_eta,
                        mass_nkx=2 * N_KX, real_branch_i2=i2)
    write_checks(bz, fine, strengths, energies, maps)
    plot(strengths, energies, maps, masses, boundary, i2)


if __name__ == "__main__":
    main()
