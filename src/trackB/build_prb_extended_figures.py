"""Build extended PRB figures: clean edge states & leads, SCBA/mixing, 2D wave imaging, strong mechanisms, and metamaterials."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
FIG_DIR = ROOT / "figs" / "trackB"
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "examples"))

from src.trackB.plot_results import COLORS, DATA_DIR, LABELS, SPECTRUM
from stage3_rgf_instrument import Tx, Ty, compute_lead_self_energies, rgf_conductance, sigma_0, sigma_z
from stage7_wave_imaging_and_dos import compute_injected_wave_profile


def strip_hamiltonian_ky_open(kx: float, M: int, m: float) -> np.ndarray:
    """2M x 2M open-boundary strip Bloch Hamiltonian H_strip(k_x)."""
    h_row = m * sigma_z + np.exp(-1.0j * kx) * Tx + np.exp(+1.0j * kx) * Tx.conj().T
    H = np.kron(np.eye(M, dtype=complex), h_row)
    for y in range(M - 1):
        H[2 * (y + 1) : 2 * (y + 2), 2 * y : 2 * (y + 1)] += Ty
        H[2 * y : 2 * (y + 1), 2 * (y + 1) : 2 * (y + 2)] += Ty.conj().T
    return H


def setup_style() -> None:
    plt.style.use(Path(__file__).with_name("t04_transport.mplstyle"))
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "stix",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.labelsize": 9.0,
            "axes.titlesize": 8.8,
            "legend.fontsize": 7.0,
        }
    )


def save_both(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{stem}.pdf")
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=240)
    plt.close(fig)


def read_csv_rows(name: str) -> list[dict]:
    with (DATA_DIR / name).open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def build_clean_and_leads_fig() -> None:
    """2x2 figure: clean strip bands, typical chiral edge wavefunctions, lead valley dispersion, and G(m) matching."""
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.65), layout="constrained")

    # (a) Clean strip spectrum at m = 1.5, M = 30
    ax = axes[0, 0]
    ax.set_title(r"(a)  Clean strip bands ($m=1.5,\ M=30,\ C=-1$)", loc="left", pad=3)
    M = 30
    kxs = np.linspace(0.0, 2.0 * np.pi, 181)
    bands = np.zeros((len(kxs), 2 * M))
    bot_w = np.zeros((len(kxs), 2 * M))
    top_w = np.zeros((len(kxs), 2 * M))
    for i, kx in enumerate(kxs):
        ev, evec = np.linalg.eigh(strip_hamiltonian_ky_open(kx, M, m=1.5))
        bands[i] = ev
        prob = np.abs(evec) ** 2
        prob_y = prob[0::2, :] + prob[1::2, :]
        bot_w[i] = np.sum(prob_y[:4, :], axis=0)
        top_w[i] = np.sum(prob_y[-4:, :], axis=0)
    x_pi = kxs / np.pi
    for b in range(2 * M):
        ax.plot(x_pi, bands[:, b], color="0.78", lw=0.55, zorder=1)
    for i in range(len(kxs) - 1):
        for b in range(2 * M):
            if abs(bands[i, b]) < 0.72:
                if bot_w[i, b] > 0.6:
                    ax.plot(x_pi[i : i + 2], bands[i : i + 2, b], color=COLORS["sigmaz"], lw=1.7, zorder=3)
                elif top_w[i, b] > 0.6:
                    ax.plot(x_pi[i : i + 2], bands[i : i + 2, b], color=COLORS["sigma0"], lw=1.7, zorder=3)
    ax.plot([], [], color=COLORS["sigmaz"], lw=1.7, label=r"Bottom edge ($v_x=+1$)")
    ax.plot([], [], color=COLORS["sigma0"], lw=1.7, label=r"Top edge ($v_x=-1$)")
    ax.axhline(0.0, ls=":", color="0.5", lw=0.75)
    ax.set(xlabel=r"Longitudinal momentum $k_x/\pi$", ylabel=r"Energy $E(k_x)$", xlim=(0.2, 1.8), ylim=(-1.6, 1.6))
    ax.legend(loc="upper right", fontsize=6.7)

    # (b) Typical chiral edge wavefunctions at k_x = pi + 0.12
    ax = axes[0, 1]
    ax.set_title(r"(b)  Chiral edge states ($k_x=\pi+0.12$)", loc="left", pad=3)
    ev_c, evec_c = np.linalg.eigh(strip_hamiltonian_ky_open(np.pi + 0.12, M, m=1.5))
    mid = np.argsort(np.abs(ev_c))[:2]
    ys = np.arange(M)
    for idx in mid:
        vec = evec_c[:, idx].reshape(M, 2)
        py = np.sum(np.abs(vec) ** 2, axis=1)
        if np.sum(py[:5]) > 0.5:
            ax.plot(ys, py, "o-", ms=3.0, lw=1.2, color=COLORS["sigmaz"], label=r"Bottom ($\chi_-,\ \langle\sigma_x\rangle=-1$)")
        else:
            ax.plot(ys, py, "s-", ms=3.0, lw=1.2, color=COLORS["sigma0"], label=r"Top ($\chi_+,\ \langle\sigma_x\rangle=+1$)")
    layer_ratio = abs(1.5 + np.cos(np.pi + 0.12))
    boundary_distance = np.linspace(0, 9, 181)
    envelope = (1 - layer_ratio**2) * layer_ratio**(2 * boundary_distance)
    ax.plot(boundary_distance, envelope, ":", color="#222222", lw=1.0, label="Semi-infinite lattice")
    ax.set(xlabel=r"Transverse site $y$", ylabel=r"Probability $|\psi(y)|^2$", xlim=(-0.5, 29.5))
    ax.legend(loc="upper center", fontsize=6.5)

    # (c) Lead dispersion at k_y = pi
    ax = axes[1, 0]
    ax.set_title(r"(c)  Lead valley matching at $k_y=\pi$", loc="left", pad=3)
    k_lead = np.linspace(-np.pi, np.pi, 241)
    for sgn in (+1, -1):
        eb_match = -1.0 + sgn * np.sqrt(np.sin(k_lead) ** 2 + (2.0 + np.cos(k_lead) - 1.0) ** 2)
        eb_bad = -2.0 + sgn * np.sqrt(np.sin(k_lead) ** 2 + (1.0 + np.cos(k_lead) - 1.0) ** 2)
        ax.plot(
            k_lead / np.pi, eb_match, "-", color=COLORS["sigma0"], lw=1.35,
            label=r"Matched $(m_{\mathrm{lead}}=2,u=-1)$" if sgn == 1 else None,
        )
        ax.plot(
            k_lead / np.pi, eb_bad, "--", color="#b22222", lw=1.2,
            label=r"Mismatched $(m_{\mathrm{lead}}=1,u=-2)$" if sgn == 1 else None,
        )
    ax.axhline(0.0, ls=":", color="#222222", lw=0.9)
    ax.set(xlabel=r"Lead momentum $k_x/\pi$", ylabel=r"$E_{\mathrm{lead}}(k_x,\pi)$", xlim=(-1.0, 1.0), ylim=(-3.4, 1.4))
    ax.legend(loc="upper center", fontsize=6.5)

    # (d) Clean conductance G(m) across valleys
    ax = axes[1, 1]
    ax.set_title(r"(d)  Clean strip $G(m)$ ($M=18,\ L=36$)", loc="left", pad=3)
    m_grid = np.linspace(-2.5, 2.7, 27)
    zero_v = np.zeros((36, 18))
    for ml, ul, col, ls_c, mk, lbl in (
        (2.0, -1.0, COLORS["sigma0"], "-", "o", r"$m_{\mathrm{lead}}=+2$ ($(\pi,\pi)$ valley)"),
        (-2.0, -1.0, COLORS["sigmax"], "-.", "^", r"$m_{\mathrm{lead}}=-2$ ($(0,0)$ valley)"),
        (1.0, -2.0, "#b22222", "--", "s", r"Mismatched $(1,-2)$"),
    ):
        sl, sr, _ = compute_lead_self_energies(0.0, 18, m_lead=ml, u_lead=ul)
        g_vals = [rgf_conductance(0.0, 18, 36, float(mv), zero_v, sigma_0, sl, sr) for mv in m_grid]
        ax.plot(m_grid, g_vals, ls=ls_c, marker=mk, ms=2.6, lw=1.1, color=col, label=lbl)
    for mc in (-2.0, 0.0, 2.0):
        ax.axvline(mc, ls=":", color="0.6", lw=0.75)
    ax.set(xlabel=r"Clean mass $m$", ylabel=r"$G\ (e^2/h)$", xlim=(-2.55, 2.75), ylim=(-0.05, 1.08))
    ax.legend(loc="center", bbox_to_anchor=(0.48, 0.52), fontsize=6.3, frameon=True, facecolor="white", framealpha=0.88, edgecolor="none")

    save_both(fig, "prb_B_clean_and_leads")


def build_scba_and_mixing_fig() -> None:
    """2x2 figure: M(2-m_bar) rescaling, SCBA scattering rate onset W_Gamma, full E_F scan for D_{A,B}, and D(theta)."""
    gb = json.loads((DATA_DIR / "B_generalized_born.json").read_text(encoding="utf-8"))
    scba_tr = read_csv_rows("B_review_scba_transport.csv")
    scba_rt = [r for r in read_csv_rows("B_review_scba_rate.csv") if abs(float(r["eta"]) - 1e-8) < 1e-12]

    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.65), layout="constrained")

    # (a) Edge conductance rescaled by x = M(2 - m_bar)
    ax = axes[0, 0]
    ax.set_title(r"(a)  Penetration scaling $x=M(2-\bar{m})$", loc="left", pad=3)
    ax.axhline(1.0, ls=":", color="0.6", lw=0.8)
    mk_map = {40: "o", 60: "s", 80: "^"}
    for kind in ("sigma0", "sigmaz"):
        for mw in (40, 60, 80):
            sub = sorted(
                (
                    r for r in scba_tr
                    if r["kind"] == kind and int(r["width"]) == mw and float(r["mass"]) == 2.2 and 0.0 <= float(r["x"]) <= 5.6
                ),
                key=lambda r: float(r["x"]),
            )
            if not sub:
                continue
            lbl = f"{LABELS[kind]}, $M={mw}$" if mw in (40, 80) else None
            ax.errorbar(
                [float(r["x"]) for r in sub],
                [float(r["mean"]) for r in sub],
                yerr=[float(r["sem"]) for r in sub],
                color=COLORS[kind],
                marker=mk_map[mw],
                mfc="white" if mw == 80 else COLORS[kind],
                ls="-" if mw == 40 else ("--" if mw == 80 else ":"),
                lw=1.0,
                ms=3.0,
                capsize=1.4,
                label=lbl,
            )
    ax.set(xlabel=r"Scaled width $M(2-\bar{m})$", ylabel=r"$\langle G\rangle\ (e^2/h)$", xlim=(-0.1, 5.6), ylim=(-0.04, 1.06))
    ax.legend(loc="lower right", fontsize=6.5)

    # (b) Crossing SCBA scattering rate onset W_Gamma = 4.854
    ax = axes[0, 1]
    ax.set_title(r"(b)  Conductance and SCBA broadening", loc="left", pad=3)
    ax.axvline(4.854, ls="--", color="#444444", lw=0.95, label=r"$W_\Gamma=4.854$")
    sum_rows = read_csv_rows("B_summary.csv") + read_csv_rows("B_scan_additions.csv")
    for kind, mk in (("sigma0", "o"), ("sigmaz", "s")):
        sub80 = sorted(
            (
                r for r in sum_rows
                if r["suite"] == "main" and r["kind"] == kind and int(r["width"]) == 80 and 4.45 <= float(r["strength"]) <= 6.3
            ),
            key=lambda r: float(r["strength"]),
        )
        ax.errorbar(
            [float(r["strength"]) for r in sub80],
            [float(r["mean"]) for r in sub80],
            yerr=[float(r["sem"]) for r in sub80],
            color=COLORS[kind],
            marker=mk,
            lw=1.1,
            ms=3.1,
            capsize=1.5,
            label=f"{LABELS[kind]} ($M=80$)",
        )
    ax2 = ax.twinx()
    ax2.spines["right"].set_visible(True)
    w_rt = [float(r["w"]) for r in scba_rt]
    gam_rt = [float(r["gamma"]) for r in scba_rt]
    ax2.semilogy(w_rt, gam_rt, "-.", color="#7a1f5c", lw=1.15, label=r"$-\mathrm{Im}\,\Sigma_0$ (SCBA)")
    ax2.set_ylabel(r"$-\mathrm{Im}\,\Sigma_0$", color="#7a1f5c", fontsize=8.4)
    ax2.tick_params(axis="y", labelcolor="#7a1f5c")
    ax.set(xlabel="Disorder width $W$", ylabel=r"$\langle G\rangle\ (e^2/h)$", xlim=(4.48, 6.28), ylim=(0.42, 1.05))
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="lower left", fontsize=6.3)

    # (c) Mirror-symmetric E_F scan for single-orbital D_A and D_B
    ax = axes[1, 0]
    ax.set_title(r"(c)  Single-orbital $D_{A,B}$ windows ($W=5,\ M=40$)", loc="left", pad=3)
    ax.axvspan(gb["scba_gap_A"][0], gb["scba_gap_A"][1], color=COLORS["sigma0"], alpha=0.14, label="SCBA gap ($D_A$)")
    ax.axvspan(gb["scba_gap_B"][0], gb["scba_gap_B"][1], color=COLORS["sigmaz"], alpha=0.14, label="SCBA gap ($D_B$)")
    ax.axvline(-0.20, ls=":", color=COLORS["sigma0"], lw=0.9)
    ax.axvline(+0.20, ls=":", color=COLORS["sigmaz"], lw=0.9)
    for k_orb, col, mk, lbl in (("A", COLORS["sigma0"], "o", r"$D_A=\mathrm{diag}(1,0)$"), ("B", COLORS["sigmaz"], "s", r"$D_B=\mathrm{diag}(0,1)$")):
        sub = sorted((r for r in gb["orbital_scan"] if r["kind"] == k_orb), key=lambda r: r["energy"])
        ax.errorbar(
            [r["energy"] for r in sub],
            [r["mean"] for r in sub],
            yerr=[r["sem"] for r in sub],
            color=col,
            marker=mk,
            ms=2.8,
            lw=1.1,
            capsize=1.4,
            label=lbl,
        )
    ax.set(xlabel="Fermi energy $E_F$", ylabel=r"$\langle G\rangle\ (e^2/h)$", ylim=(-0.05, 1.30))
    ax.legend(loc="upper center", ncol=2, fontsize=6.2, frameon=True, facecolor="white", framealpha=0.90, edgecolor="none")

    # (d) Continuous orbital mixing D(theta) = cos(theta) sigma_z + sin(theta) sigma_x
    ax = axes[1, 1]
    ax.set_title(r"(d)  Orbital mixing $D(\theta)=\cos\theta\,\sigma_z+\sin\theta\,\sigma_x$", loc="left", pad=3)
    t_sub = sorted(gb["theta_scan"], key=lambda r: r["theta_over_pi"])
    ax.errorbar(
        [r["theta_over_pi"] for r in t_sub],
        [r["mean"] for r in t_sub],
        yerr=[r["sem"] for r in t_sub],
        color="#19815e",
        marker="o",
        ms=3.4,
        lw=1.2,
        capsize=1.8,
        label=r"$W=4.5,\ 40\times 120$",
    )
    ax.axvline(gb["theta_star_over_pi"], ls="--", color="#555555", lw=0.95, label=r"Longitudinal ref. $\theta_*=0.20\pi$")
    ax.set(xlabel=r"Mixing angle $\theta/\pi$", ylabel=r"$\langle G\rangle\ (e^2/h)$", ylim=(-0.05, 1.08))
    ax.legend(loc="upper right", fontsize=6.6)

    save_both(fig, "prb_B_scba_and_mixing")


def build_wave_imaging_fig() -> None:
    """2x2 figure: 2D real-space left-injected wave density log10 n_inj(x,y) across 4 regimes."""
    M_img, L_img = 24, 56
    rng = np.random.default_rng(20261130)
    U_unit = rng.uniform(-0.5, 0.5, size=(L_img, M_img))

    den_clean, g_clean = compute_injected_wave_profile(0.0, M_img, L_img, 2.2, 0.0 * U_unit, sigma_0)
    den_tai, g_tai = compute_injected_wave_profile(0.0, M_img, L_img, 2.2, 4.0 * U_unit, sigma_0)
    den_locA, g_locA = compute_injected_wave_profile(0.0, M_img, L_img, 2.2, 8.5 * U_unit, sigma_0)
    den_metD, g_metD = compute_injected_wave_profile(0.0, M_img, L_img, 2.2, 8.5 * U_unit, sigma_z)

    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.35), sharex=True, sharey=True, layout="constrained")
    panels = [
        (axes[0, 0], den_clean, rf"(a)  Clean strip ($W=0$, $g={g_clean:.1e}$)"),
        (axes[0, 1], den_tai, rf"(b)  Plateau ($W=4,\ \sigma_0$, $g={g_tai:.4f}$)"),
        (axes[1, 0], den_locA, rf"(c)  Scalar disorder ($W=8.5,\ \sigma_0$, $g={g_locA:.1e}$)"),
        (axes[1, 1], den_metD, rf"(d)  Random mass ($W=8.5,\ \sigma_z$, $g={g_metD:.3f}$)"),
    ]
    im = None
    for ax, den, title in panels:
        ax.set_title(title, loc="left", fontsize=8.4, pad=3)
        im = ax.imshow(
            np.log10(np.maximum(den, 1e-7)),
            origin="lower",
            aspect="auto",
            cmap="inferno",
            vmin=-5.5,
            vmax=-0.3,
            extent=[0, L_img, 0, M_img - 1],
        )
    axes[1, 0].set_xlabel("Longitudinal column $x$")
    axes[1, 1].set_xlabel("Longitudinal column $x$")
    axes[0, 0].set_ylabel("Transverse row $y$")
    axes[1, 0].set_ylabel("Transverse row $y$")
    fig.colorbar(im, ax=list(axes.flat), label=r"$\log_{10} n_{\mathrm{inj}}(x,y)$", pad=0.02, shrink=0.92)
    save_both(fig, "prb_B_wave_imaging")


def build_strong_mechanisms_fig() -> None:
    """2x2 figure: <G> vs G_typ cylinder, Var(ln G) scaling, symmetric contact & ln M fit, and -t0 PHS breaking."""
    gb = json.loads((DATA_DIR / "B_generalized_born.json").read_text(encoding="utf-8"))
    cyl_rows = read_csv_rows("B_review_strong_cylinder.csv")
    sc_rows = read_csv_rows("B_review_strong_scaling.csv")
    ct_rows = read_csv_rows("B_review_contacts_summary.csv")
    fit_rows = read_csv_rows("B_review_strong_fits.csv")

    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.65), layout="constrained")

    # (a) <G> vs G_typ on M=40 sigma_0 cylinder
    ax = axes[0, 0]
    ax.set_title(r"(a)  Mean vs. typical ($D=\sigma_0$ cyl., $M=40$)", loc="left", pad=3)
    cyl_rows.sort(key=lambda r: float(r["strength"]))
    wc = [float(r["strength"]) for r in cyl_rows]
    ax.errorbar(wc, [float(r["mean"]) for r in cyl_rows], yerr=[float(r["sem"]) for r in cyl_rows], fmt="o-", ms=3.2, lw=1.15, capsize=1.6, color=COLORS["sigma0"], label=r"Arithmetic $\langle G\rangle$")
    typ_c = np.array([float(r["typical"]) for r in cyl_rows])
    lse_c = np.array([float(r["log_sem"]) for r in cyl_rows])
    ax.errorbar(wc, typ_c, yerr=[typ_c * (1 - np.exp(-lse_c)), typ_c * np.expm1(lse_c)], fmt="s--", mfc="white", ms=3.2, lw=1.15, capsize=1.6, color="#0d3f66", label=r"Typical $G_{\mathrm{typ}}$")
    ax.set(xlabel="Disorder width $W$", ylabel=r"Conductance $(e^2/h)$", xlim=(5.65, 8.1))
    ax.legend(loc="upper left", fontsize=6.8)

    # (b) Variance Var(ln G) flow across W=6..15 for sigma_z
    ax = axes[0, 1]
    ax.set_title(r"(b)  Log-variance $\mathrm{Var}(\ln G)$ ($D=\sigma_z$)", loc="left", pad=3)
    for wv, mk, col, ls_c in (
        (8.5, "o", "#1766a8", "-"),
        (10.0, "s", "#218775", "-"),
        (12.0, "^", "#a77511", "--"),
        (13.0, "D", "#bc5627", "-."),
        (15.0, "v", "#963e86", ":"),
    ):
        sub = sorted(
            (r for r in sc_rows if abs(float(r["strength"]) - wv) < 1e-6 and r["suite"] in ("size", "strong_tail")),
            key=lambda r: int(r["width"]),
        )
        ws = [int(r["width"]) for r in sub]
        var_ln = [(float(r["log_sem"]) ** 2) * int(r["count"]) for r in sub]
        ax.plot(ws, var_ln, ls=ls_c, marker=mk, ms=3.3, lw=1.1, color=col, label=f"$W={wv:g}$")
    ax.set(xlabel="Transverse size $M$ ($L=3M$)", ylabel=r"$\mathrm{Var}[\ln(G/(e^2/h))]$", yscale="log", xticks=(20, 40, 60, 80))
    ax.legend(ncol=2, loc="center right", fontsize=6.5)

    # (c) Symmetric wire contact check + weighted ln M fit at W=8.5
    ax = axes[1, 0]
    ax.set_title(r"(c)  Contact symmetry & $\ln M$ fit ($W=8.5,\ \sigma_z$)", loc="left", pad=3)
    ct_rows.sort(key=lambda r: int(r["width"]))
    w_ct = [int(r["width"]) for r in ct_rows]
    ax.plot(w_ct, [float(r["typical_qwz"]) for r in ct_rows], "o-", ms=3.5, lw=1.15, color=COLORS["sigmaz"], label=r"$G_{\mathrm{typ}}$, doped QWZ leads")
    ax.plot(w_ct, [float(r["typical_wire"]) for r in ct_rows], "s--", mfc="white", ms=3.5, lw=1.15, color="#743317", label=r"$G_{\mathrm{typ}}$, PHS $\sigma_z$-wire leads")
    # Also show <G> cylinder 4-point fit line on same panel for completeness
    add_cyl = sorted(
        (r for r in read_csv_rows("B_scan_additions.csv") if r["suite"] == "bulk_size" and r["kind"] == "sigmaz"),
        key=lambda r: int(r["width"]),
    )
    ax.errorbar(
        [int(r["width"]) for r in add_cyl],
        [float(r["mean"]) for r in add_cyl],
        yerr=[float(r["sem"]) for r in add_cyl],
        fmt="^:",
        ms=3.3,
        lw=1.0,
        capsize=1.6,
        color="#1766a8",
        label=r"$\langle G\rangle$ cyl. ($N=160$)",
    )
    f_pbc = [r for r in fit_rows if r["periodic_y"] == "True" and int(r["min_width"]) == 20][0]
    m_dense = np.linspace(20, 80, 50)
    ax.plot(m_dense, float(f_pbc["intercept_at_M40"]) + float(f_pbc["slope"]) * np.log(m_dense / 40.0), "-", lw=0.9, color="#1766a8", alpha=0.65)
    ax.set(xlabel="Cylinder width $M$ (log scale)", ylabel=r"Conductance $(e^2/h)$", xscale="log", xticks=(20, 40, 60, 80), xticklabels=("20", "40", "60", "80"), ylim=(0.08, 0.50))
    ax.minorticks_off()
    ax.legend(loc="lower right", fontsize=6.2)

    # (d) Explicit lattice PHS breaking via -t0(cos kx + cos ky) sigma_0
    ax = axes[1, 1]
    ax.set_title(r"(d)  PHS breaking $-t_0(\cos k_x+\cos k_y)\sigma_0$ ($W=8.5$)", loc="left", pad=3)
    for t0_val, col, mk, ls_c in ((0.0, COLORS["sigmaz"], "o", "-"), (0.05, "#1766a8", "s", "--"), (0.12, "#8452a3", "^", "-.")):
        sub = sorted((r for r in gb["phs_scan"] if abs(r["t0"] - t0_val) < 1e-9), key=lambda r: r["width"])
        ws = [r["width"] for r in sub]
        typ = np.array([r["typical"] for r in sub])
        lse = np.array([r["log_sem"] for r in sub])
        ax.errorbar(ws, typ, yerr=[typ * (1 - np.exp(-lse)), typ * np.expm1(lse)], ls=ls_c, marker=mk, ms=3.3, lw=1.15, capsize=1.6, color=col, label=f"$t_0={t0_val:g}$")
    ax.set(xlabel="Cylinder width $M$ ($L=3M$)", ylabel=r"$G_{\mathrm{typ}}\ (e^2/h)$", yscale="log", xticks=(20, 40, 60, 80))
    ax.legend(loc="center right", bbox_to_anchor=(0.98, 0.56), fontsize=6.8)

    save_both(fig, "prb_B_strong_mechanisms")


def build_exp_counterparts_fig() -> None:
    """1x3 figure: photonic waveguide index vs bond disorder, sublattice quasienergy shift, and circuit Q_eff threshold."""
    ph = json.loads((DATA_DIR / "B_photonic_counterpart.json").read_text(encoding="utf-8"))
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.38), layout="constrained")

    # (a) Photonic filtered chiral edge intensity
    ax = axes[0]
    ax.set_title("(a)  Helical waveguides", loc="left", fontsize=8.5, pad=3)
    for mode, col, mk, ls_c, lbl in (
        ("AB", "#1766a8", "o", "-", "Index ($A,B$ indep.)"),
        ("sigma_0", "#218775", "s", "--", r"Index ($\sigma_0$)"),
        ("sigma_z", "#c46113", "^", "-.", r"Index ($\sigma_z$)"),
        ("bond", "#8452a3", "d", ":", "Bond jitter"),
    ):
        sub = sorted((r for r in ph["photonic_w_scan"] if r["mode"] == mode), key=lambda r: r["w"])
        if not sub:
            continue
        ax.errorbar(
            [r["w"] for r in sub],
            [1e3 * r["chiral_mean"] for r in sub],
            yerr=[1e3 * r["chiral_sem"] for r in sub],
            color=col,
            marker=mk,
            ls=ls_c,
            ms=2.8,
            lw=1.05,
            capsize=1.4,
            label=lbl,
        )
    ax.set(xlabel=r"Disorder $w\ (\mathrm{cm}^{-1})$", ylabel=r"Edge weight $(10^{-3})$")
    ax.legend(loc="upper left", fontsize=6.1)

    # (b) Sublattice-selective quasienergy shift
    ax = axes[1]
    ax.set_title("(b)  Sublattice-selective shift", loc="left", fontsize=8.5, pad=3)
    bott = ph["photonic_bott_eps_scan"]
    for key, col, mk, ls_c, lbl in (
        ("AB", "#535b70", "o", "-", "Both ($A,B$)"),
        ("A_only", "#1766a8", "s", "--", "$A$ only"),
        ("B_only", "#c46113", "^", "-.", "$B$ only"),
    ):
        sub = bott[key]
        if isinstance(sub, dict):
            eps = sub["eps"]
            val = sub["mean"]
            err = sub["sem"]
        else:
            eps = [r["eps"] for r in sub]
            val = [r["mean"] for r in sub]
            err = [r["sem"] for r in sub]
        ax.errorbar(eps, val, yerr=err, color=col, marker=mk, ls=ls_c, ms=2.6, lw=1.05, capsize=1.3, label=lbl)
    ax.axvline(0.0, ls=":", color="0.55", lw=0.8)
    ax.set(xlabel=r"Quasienergy $\varepsilon\ (\mathrm{cm}^{-1})$", ylabel=r"$\langle 1-|C_B(\varepsilon)|\rangle$", ylim=(-0.05, 1.18))
    ax.legend(loc="upper left", fontsize=6.0)

    # (c) Dimensionless transmission in the uniform-loss model
    ax = axes[2]
    ax.set_title("(c)  Uniform-loss model", loc="left", fontsize=8.5, pad=3)
    cq = sorted(ph["circuit_q_scan"], key=lambda r: r["q_eff"])
    qs = [r["q_eff"] for r in cq]
    ax.errorbar(qs, [r["tai_mean"] for r in cq], yerr=[r["tai_sem"] for r in cq], fmt="o-", ms=3.0, lw=1.15, capsize=1.3, color=COLORS["sigma0"], label=r"Strip $\langle g\rangle$")
    ax.set_xscale("log")
    ax2 = ax.twinx()
    ax2.spines["right"].set_visible(True)
    gtyp = np.array([r["classd_gtyp"] for r in cq])
    sem = np.array([r["classd_lsem"] for r in cq])
    ax2.errorbar(qs, gtyp, yerr=(gtyp * (-np.expm1(-sem)), gtyp * np.expm1(sem)), fmt="s--", mfc="white", ms=3.0, lw=1.15, capsize=1.3, color=COLORS["sigmaz"], label=r"Cylinder $g_{\mathrm{typ}}$")
    ax2.set_yscale("log")
    ax2.set_ylabel(r"Cylinder $g_{\mathrm{typ}}$", color=COLORS["sigmaz"], fontsize=8.2)
    ax2.tick_params(axis="y", labelcolor=COLORS["sigmaz"])
    ax.set(xlabel=r"Quality factor $Q_{\mathrm{eff}}$", ylabel=r"Strip $\langle g\rangle$", ylim=(0.0, 1.05))
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="lower right", fontsize=6.0)

    save_both(fig, "prb_B_exp_counterparts")


def main() -> None:
    setup_style()
    build_clean_and_leads_fig()
    build_scba_and_mixing_fig()
    build_wave_imaging_fig()
    build_strong_mechanisms_fig()
    build_exp_counterparts_fig()
    print("Successfully built all 5 extended PRB figures in figs/trackB/.")


if __name__ == "__main__":
    main()
