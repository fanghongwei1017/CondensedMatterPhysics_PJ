"""Verify the generalized Born invariants (s(D), eps(D)) and PHS kinetic fragility."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import json
from math import acos, cos, exp, log, pi, sin, sqrt
from pathlib import Path

import kwant
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import solve

from .clean_strip import (
    DEFAULT_LEAD_ETA, IDENTITY_2, LEAD_MASS, LEAD_POTENTIAL,
    SIGMA_X, SIGMA_Y, SIGMA_Z, TX, TY, lead_self_energies,
)
from .plot_results import FIG_DIR
from .run_sweeps import DATA_DIR
from .strip_transport import SAMPLE_ETA, _periodic_contacts

DISORDER_B = (IDENTITY_2 - SIGMA_Z) / 2
SEED_GEN = 31


def gen_field(length: int, width: int, strength: float, tag: int, realization: int) -> np.ndarray:
    seed = np.random.SeedSequence([SEED_GEN, tag, round(strength * 1000), realization])
    return np.random.default_rng(seed).uniform(-strength / 2, strength / 2, (length, width))


def full_slice_hamiltonian(
    width: int, mass: float, potential: float = 0.0, *, periodic_y: bool = False, t0: float = 0.0,
) -> np.ndarray:
    onsite = potential * IDENTITY_2 + mass * SIGMA_Z
    hop_y = TY - 0.5 * t0 * IDENTITY_2
    h = np.kron(np.eye(width), onsite)
    if width > 1:
        upper = np.diag(np.ones(width - 1), 1)
        h += np.kron(upper, hop_y.conj().T) + np.kron(upper.T, hop_y)
    if periodic_y and width > 2:
        corner = np.zeros((width, width))
        corner[0, width - 1] = 1.0
        h += np.kron(corner, hop_y) + np.kron(corner.T, hop_y.conj().T)
    return h


def general_rgf_log_g(
    field: np.ndarray,
    matrix: np.ndarray,
    mass: float,
    energy: float,
    *,
    periodic_y: bool = False,
    t0: float = 0.0,
    sample_eta: float = SAMPLE_ETA,
    lead_eta: float = DEFAULT_LEAD_ETA,
    cache: dict | None = None,
) -> float:
    """Block-RGF supporting arbitrary Hermitian 2x2 disorder D and kinetic asymmetry t0."""
    length, width = field.shape
    key = (width, mass, energy, periodic_y, t0, sample_eta, lead_eta)
    if cache is not None and key in cache:
        z_layer, hop_x, sigma_l, sigma_r, gamma_l, gamma_r = cache[key]
    else:
        layer = full_slice_hamiltonian(width, mass, periodic_y=periodic_y, t0=t0)
        z_layer = (energy + 1j * sample_eta) * np.eye(2 * width, dtype=complex) - layer
        hop_x = np.kron(np.eye(width), TX - 0.5 * t0 * IDENTITY_2)
        if periodic_y:
            left_orb, right_orb = _periodic_contacts(
                np.arange(width), energy, lead_eta, LEAD_MASS, LEAD_POTENTIAL,
            )
            proj_u = np.array([[1, -1j], [1j, 1]]) / 2
            proj_v = proj_u.conj()
            sigma_l = np.kron(left_orb, proj_u)
            sigma_r = np.kron(right_orb, proj_v)
        else:
            lead_h0 = full_slice_hamiltonian(
                width, LEAD_MASS, LEAD_POTENTIAL, periodic_y=False, t0=0.0,
            )
            lead_hop = np.kron(np.eye(width), TX)
            try:
                sigma_l, sigma_r = lead_self_energies(lead_h0, lead_hop, energy, lead_eta)
            except RuntimeError:
                sigma_l, sigma_r = lead_self_energies(lead_h0, lead_hop, energy, 1e-9)
        gamma_l = 1j * (sigma_l - sigma_l.conj().T)
        gamma_r = 1j * (sigma_r - sigma_r.conj().T)
        if cache is not None:
            cache[key] = (z_layer, hop_x, sigma_l, sigma_r, gamma_l, gamma_r)

    eye = np.eye(2 * width, dtype=complex)
    log_scale = 0.0
    r_n = None
    p_n = None
    for x in range(length):
        k_n = z_layer.copy()
        pot = field[x]
        k_n[0::2, 0::2] -= np.diag(pot * matrix[0, 0])
        k_n[1::2, 1::2] -= np.diag(pot * matrix[1, 1])
        k_n[0::2, 1::2] -= np.diag(pot * matrix[0, 1])
        k_n[1::2, 0::2] -= np.diag(pot * matrix[1, 0])
        if x == 0:
            k_n -= sigma_l
        if x == length - 1:
            k_n -= sigma_r
        if x == 0:
            r_n = solve(k_n, eye, check_finite=False)
            p_n = r_n.copy()
        else:
            r_n = solve(k_n - hop_x @ r_n @ hop_x.conj().T, eye, check_finite=False)
            p_n = r_n @ (hop_x @ p_n)
        norm = float(np.linalg.norm(p_n))
        if norm > 0 and (norm < 1e-4 or norm > 1e4):
            p_n = p_n / norm
            log_scale += log(norm)
    val = float(np.real(np.trace(gamma_r @ p_n @ gamma_l @ p_n.conj().T)))
    return log(max(val, 1e-300)) + 2.0 * log_scale


def kwant_general_check(
    field: np.ndarray, matrix: np.ndarray, mass: float, energy: float,
    *, periodic_y: bool = False, t0: float = 0.0,
) -> float:
    length, width = field.shape
    lat = kwant.lattice.square(norbs=2)
    syst = kwant.Builder()
    hop_x = TX - 0.5 * t0 * IDENTITY_2
    hop_y = TY - 0.5 * t0 * IDENTITY_2
    for x in range(length):
        for y in range(width):
            site = lat(x, y)
            syst[site] = (
                mass * SIGMA_Z + field[x, y] * matrix - 1j * SAMPLE_ETA * IDENTITY_2
            )
            if x > 0:
                syst[site, lat(x - 1, y)] = hop_x
            if y > 0:
                syst[site, lat(x, y - 1)] = hop_y
        if periodic_y and width > 2:
            syst[lat(x, 0), lat(x, width - 1)] = hop_y

    left = kwant.Builder(kwant.TranslationalSymmetry((-1, 0)))
    lead_onsite = LEAD_POTENTIAL * IDENTITY_2 + LEAD_MASS * SIGMA_Z
    for y in range(width):
        site = lat(0, y)
        left[site] = lead_onsite
        left[site, lat(-1, y)] = TX
        if y > 0:
            left[site, lat(0, y - 1)] = TY
    if periodic_y and width > 2:
        left[lat(0, 0), lat(0, width - 1)] = TY

    syst.attach_lead(left)
    syst.attach_lead(left.reversed())
    return float(
        kwant.smatrix(syst.finalized(), energy, check_hermiticity=False).transmission(1, 0)
    )


def scba_general_gap_edges(mass: float, strength: float, matrix: np.ndarray, nk: int = 160) -> tuple[float, float]:
    """Find the effective band edges E_-, E_+ where |Im Sigma_0 + Im Sigma_z| turns on."""
    ks = 2 * np.pi * (np.arange(nk) + 0.5) / nk - np.pi
    kx, ky = np.meshgrid(ks, ks, indexing="ij")
    s2 = np.sin(kx) ** 2 + np.sin(ky) ** 2
    cc = np.cos(kx) + np.cos(ky)
    energies = np.linspace(-0.75, 0.75, 301)
    rates = []
    sigma = np.zeros((2, 2), dtype=complex)
    for e in energies:
        for _ in range(400):
            z0 = e + 1j * 1e-5 - 0.5 * (sigma[0, 0] + sigma[1, 1])
            sz = 0.5 * (sigma[0, 0] - sigma[1, 1])
            dz = mass + sz + cc
            den = z0 * z0 - s2 - dz * dz
            g0 = np.mean(z0 / den)
            gz = np.mean(dz / den)
            gloc = g0 * IDENTITY_2 + gz * SIGMA_Z
            new_sigma = (strength ** 2 / 12.0) * (matrix @ gloc @ matrix)
            if np.max(np.abs(new_sigma - sigma)) < 1e-8:
                sigma = new_sigma
                break
            sigma = 0.5 * sigma + 0.5 * new_sigma
        rates.append(-0.5 * float(np.imag(sigma[0, 0] + sigma[1, 1])))
    rates = np.array(rates)
    in_gap = energies[rates < 2e-3]
    if len(in_gap) == 0:
        return (np.nan, np.nan)
    return float(in_gap[0]), float(in_gap[-1])


def _worker_orbital(args: tuple) -> dict:
    kind, energy, width, length, mass, strength, count = args
    matrix = (IDENTITY_2 + SIGMA_Z) / 2 if kind == "A" else DISORDER_B
    tag = 1 if kind == "A" else 2
    cache: dict = {}
    logs = np.empty(count)
    for r in range(count):
        field = gen_field(length, width, strength, tag, r)
        logs[r] = general_rgf_log_g(field, matrix, mass, energy, periodic_y=False, cache=cache)
    vals = np.exp(logs)
    return dict(
        kind=kind, energy=energy, mean=float(vals.mean()),
        sem=float(vals.std(ddof=1) / sqrt(count)),
        typical=float(np.exp(logs.mean())),
    )


def _worker_theta(args: tuple) -> dict:
    theta_over_pi, width, length, mass, strength, count = args
    theta = theta_over_pi * pi
    matrix = cos(theta) * SIGMA_Z + sin(theta) * SIGMA_X
    cache: dict = {}
    logs = np.empty(count)
    for r in range(count):
        field = gen_field(length, width, strength, 3, r)
        logs[r] = general_rgf_log_g(field, matrix, mass, 0.0, periodic_y=False, cache=cache)
    vals = np.exp(logs)
    return dict(
        theta_over_pi=theta_over_pi,
        s_val=cos(2 * theta),
        mean=float(vals.mean()),
        sem=float(vals.std(ddof=1) / sqrt(count)),
    )


def _worker_phs(args: tuple) -> dict:
    t0, width, mass, strength, count = args
    length = 3 * width
    cache: dict = {}
    logs = np.empty(count)
    for r in range(count):
        field = gen_field(length, width, strength, 4, r)
        logs[r] = general_rgf_log_g(
            field, SIGMA_Z, mass, 0.0, periodic_y=True, t0=t0, cache=cache,
        )
    vals = np.exp(logs)
    return dict(
        t0=t0, width=width, length=length,
        mean=float(vals.mean()), sem=float(vals.std(ddof=1) / sqrt(count)),
        typical=float(np.exp(logs.mean())),
        log_mean=float(logs.mean()), log_sem=float(logs.std(ddof=1) / sqrt(count)),
    )


def plot_generalized_born(out: dict) -> None:
    res_orb = out["orbital_scan"]
    res_th = out["theta_scan"]
    res_phs = out["phs_scan"]
    gap_a = out["scba_gap_A"]
    gap_b = out["scba_gap_B"]
    theta_star_over_pi = out["theta_star_over_pi"]
    widths = sorted({r["width"] for r in res_phs})

    plt.style.use(Path(__file__).with_name("t04_transport.mplstyle"))
    fig, axes = plt.subplots(1, 3, figsize=(10.2, 3.15), layout="constrained")

    # Panel (a): Orbital-selective window shift
    ax = axes[0]
    for kind, color, marker, label in (
        ("A", "#1f6fb2", "o", r"$D_A=\mathrm{diag}(1,0)$ ($\varepsilon=+\frac{1}{2}$)"),
        ("B", "#c95b16", "s", r"$D_B=\mathrm{diag}(0,1)$ ($\varepsilon=-\frac{1}{2}$)"),
    ):
        sub = [r for r in res_orb if r["kind"] == kind]
        xs = [r["energy"] for r in sub]
        ys = [r["mean"] for r in sub]
        es = [r["sem"] for r in sub]
        ax.errorbar(xs, ys, yerr=es, fmt=f"{marker}-", color=color, ms=3.8, lw=1.2, capsize=2, label=label)
    ax.axvline(-0.2, color="#1f6fb2", ls="--", lw=0.9, alpha=0.75)
    ax.axvline(+0.2, color="#c95b16", ls="--", lw=0.9, alpha=0.75)
    ax.axhline(1.0, color="0.55", ls=":", lw=0.8)
    if np.all(np.isfinite(gap_a)):
        ax.axvspan(gap_a[0], gap_a[1], color="#1f6fb2", alpha=0.10)
    if np.all(np.isfinite(gap_b)):
        ax.axvspan(gap_b[0], gap_b[1], color="#c95b16", alpha=0.10)
    ax.set_title(r"(a) Energy shift $\varepsilon(D)\neq 0$ ($W=5$)", loc="left", fontsize=9.5)
    ax.set_xlabel(r"Fermi energy $E_F$")
    ax.set_ylabel(r"Mean conductance $\langle g\rangle$")
    ax.set_ylim(-0.04, 1.30)
    ax.legend(
        loc="upper center", bbox_to_anchor=(0.5, 0.99), fontsize=6.3, ncol=1,
        frameon=True, facecolor="white", framealpha=0.92, edgecolor="none",
    )

    # Panel (b): Continuous Hermitian angle interpolation
    ax = axes[1]
    xs = [r["theta_over_pi"] for r in res_th]
    ys = [r["mean"] for r in res_th]
    es = [r["sem"] for r in res_th]
    ax.errorbar(xs, ys, yerr=es, fmt="o-", color="#1c7c54", ms=4.0, lw=1.25, capsize=2,
                label=r"$D(\theta)=\cos\theta\,\sigma_z+\sin\theta\,\sigma_x$")
    ax.axvline(theta_star_over_pi, color="#9e1c26", ls="--", lw=1.0,
               label=rf"SCBA $s(\theta_*)=W_*^2/W^2$ ($\theta_*={theta_star_over_pi:.2f}\pi$)")
    ax.axhline(1.0, color="0.55", ls=":", lw=0.8)
    ax.set_title(r"(b) Sign invariant $s(D)=\cos 2\theta$ ($W=4.5$)", loc="left", fontsize=9.5)
    ax.set_xlabel(r"Mixing angle $\theta/\pi$")
    ax.set_ylabel(r"Mean conductance $\langle g\rangle$")
    ax.set_ylim(-0.04, 1.12)
    ax.legend(
        loc="upper right", fontsize=6.4,
        frameon=True, facecolor="white", framealpha=0.92, edgecolor="none",
    )

    # Panel (c): Kinetic PHS-breaking on class-D random mass
    ax = axes[2]
    styles = [
        (0.0, "#c95b16", "o-", r"$t_0=0$ (exact PHS, class D)"),
        (0.05, "#3b6fb6", "s--", r"$t_0=0.05$ (PHS broken)"),
        (0.12, "#6c4f9e", "^-.", r"$t_0=0.12$ (PHS broken)"),
    ]
    for t0, color, fmt, label in styles:
        sub = [r for r in res_phs if abs(r["t0"] - t0) < 1e-9]
        ms = [r["width"] for r in sub]
        gt = [r["typical"] for r in sub]
        lo = [r["typical"] - exp(r["log_mean"] - r["log_sem"]) for r in sub]
        hi = [exp(r["log_mean"] + r["log_sem"]) - r["typical"] for r in sub]
        ax.errorbar(ms, gt, yerr=[lo, hi], fmt=fmt, color=color, ms=4.0, lw=1.2, capsize=2, label=label)
    ax.set_yscale("log")
    ax.set_ylim(8e-6, 0.45)
    ax.set_title(r"(c) Kinetic PHS breaking ($\sigma_z,\ W=8.5$)", loc="left", fontsize=9.5)
    ax.set_xlabel(r"Cylinder width $M$ ($L=3M$)")
    ax.set_ylabel(r"Typical conductance $g_{\mathrm{typ}}$")
    ax.set_xticks(widths)
    ax.legend(
        loc="center right", bbox_to_anchor=(0.99, 0.62), fontsize=6.5,
        frameon=True, facecolor="white", framealpha=0.92, edgecolor="none",
    )

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / "B-generalized-born.pdf")
    fig.savefig(FIG_DIR / "B-generalized-born.png", dpi=250)
    plt.close(fig)


def main() -> None:
    import sys
    if "--replot" in sys.argv and (DATA_DIR / "B_generalized_born.json").exists():
        with open(DATA_DIR / "B_generalized_born.json", encoding="utf-8") as fp:
            plot_generalized_born(json.load(fp))
        print("Replotted B-generalized-born.pdf from cached JSON.")
        return

    # 1. Kwant spot checks first
    f_test = gen_field(30, 12, 5.0, 1, 0)
    mat_mix = cos(0.18 * pi) * SIGMA_Z + sin(0.18 * pi) * SIGMA_X
    g_rgf_1 = exp(general_rgf_log_g(f_test, mat_mix, 2.2, -0.25, periodic_y=False, t0=0.0))
    g_kw_1 = kwant_general_check(f_test, mat_mix, 2.2, -0.25, periodic_y=False, t0=0.0)
    f_test2 = gen_field(36, 12, 8.5, 4, 1)
    g_rgf_2 = exp(general_rgf_log_g(f_test2, SIGMA_Z, 2.2, 0.0, periodic_y=True, t0=0.10))
    g_kw_2 = kwant_general_check(f_test2, SIGMA_Z, 2.2, 0.0, periodic_y=True, t0=0.10)
    err1, err2 = abs(g_rgf_1 - g_kw_1), abs(g_rgf_2 - g_kw_2)
    print(f"Kwant check (mixed D, E=-0.25): RGF={g_rgf_1:.10f}, Kwant={g_kw_1:.10f}, diff={err1:.2e}")
    print(f"Kwant check (t0=0.10, cylinder): RGF={g_rgf_2:.10f}, Kwant={g_kw_2:.10f}, diff={err2:.2e}")
    if max(err1, err2) > 1e-7:
        raise RuntimeError("Kwant verification failed!")

    gap_a = scba_general_gap_edges(2.2, 5.0, (IDENTITY_2 + SIGMA_Z) / 2)
    gap_b = scba_general_gap_edges(2.2, 5.0, DISORDER_B)
    print(f"SCBA gap edges at m=2.2, W=5.0: D_A -> {gap_a}, D_B -> {gap_b}")

    energies = [
        -0.65, -0.55, -0.45, -0.35, -0.30, -0.25, -0.20, -0.15, -0.10,
        0.0, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.45, 0.55, 0.65,
    ]
    thetas = [0.0, 0.06, 0.12, 0.16, 0.18, 0.20, 0.22, 0.25, 0.30, 0.38, 0.50]
    t0_list = [0.0, 0.12] if "--quick" in sys.argv else [0.0, 0.05, 0.12]
    widths = [20, 40, 60, 80]

    tasks_orb = [(k, e, 40, 120, 2.2, 5.0, 80) for k in ("A", "B") for e in energies]
    tasks_th = [(th, 40, 120, 2.2, 4.5, 80) for th in thetas]
    tasks_phs = [(t0, w, 2.2, 8.5, 100) for t0 in t0_list for w in widths]

    with ProcessPoolExecutor(max_workers=8) as pool:
        res_orb = list(pool.map(_worker_orbital, tasks_orb))
        res_th = list(pool.map(_worker_theta, tasks_th))
        res_phs = list(pool.map(_worker_phs, tasks_phs))

    theta_star_over_pi = 0.5 * acos((2.49707 / 4.5) ** 2) / pi
    out = dict(
        kwant_checks=dict(mixed_diff=err1, phs_t0_diff=err2),
        scba_gap_A=gap_a,
        scba_gap_B=gap_b,
        theta_star_over_pi=theta_star_over_pi,
        orbital_scan=res_orb,
        theta_scan=res_th,
        phs_scan=res_phs,
    )
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    with open(DATA_DIR / "B_generalized_born.json", "w", encoding="utf-8") as fp:
        json.dump(out, fp, indent=2)

    plot_generalized_born(out)
    print("Saved B-generalized-born.pdf and B_generalized_born.json successfully.")


if __name__ == "__main__":
    main()
