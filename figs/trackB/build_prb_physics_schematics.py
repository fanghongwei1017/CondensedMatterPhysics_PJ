"""Generate 4 publication-grade PRB conceptual physics schematics for the T04 QWZ-TAI paper."""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Circle, FancyArrowPatch, FancyBboxPatch, Rectangle
import numpy as np

FIG_DIR = Path(__file__).resolve().parent

# Consistent PRB palette matching data figures
C_BLUE = "#1766a8"    # sigma_0 / orbital A / top edge
C_ORANGE = "#c46113"  # sigma_z / orbital B / bottom edge
C_GREEN = "#19815e"   # sigma_x / matched / resonant link
C_PURPLE = "#8452a3"  # sigma_y / INIC / crossed
C_DARK = "#1f2937"
C_GRAY = "#6b7280"
C_LIGHT_BLUE = "#eaf3fb"
C_LIGHT_ORANGE = "#fdf1e6"
C_LIGHT_GREEN = "#e8f6f0"
C_RED = "#b91c1c"


def setup_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "stix",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "font.size": 8.0,
            "axes.titlesize": 8.3,
            "axes.labelsize": 8.0,
        }
    )


def save_both(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIG_DIR / f"{stem}.pdf", bbox_inches="tight", pad_inches=0.04)
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=240, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)


def add_arrow(ax, p1, p2, color=C_DARK, lw=1.2, style="-|>", rad=0.0, ls="-", ms=9, zorder=4):
    arr = FancyArrowPatch(
        p1,
        p2,
        connectionstyle=f"arc3,rad={rad}",
        arrowstyle=style,
        mutation_scale=ms,
        lw=lw,
        linestyle=ls,
        color=color,
        zorder=zorder,
    )
    ax.add_patch(arr)
    return arr


def build_schem1_edge_and_valley() -> None:
    """Schematic 1 (Sec. II): Two-orbital QWZ lattice, Jackiw-Rebbi boundary domain wall, and BZ valley lead matching."""
    fig = plt.figure(figsize=(7.15, 3.60), layout="constrained")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.06, 1.12, 1.08], wspace=0.06)

    # =========================================================================
    # (a) Two-orbital QWZ lattice & chiral hopping with open y-boundaries
    # =========================================================================
    ax = fig.add_subplot(gs[0, 0])
    ax.set_title(r"(a)  QWZ two-orbital lattice", loc="left", fontweight="bold", pad=4)
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")

    # Vacuum strips at top and bottom
    ax.add_patch(Rectangle((0.3, 0.12), 9.4, 0.98, facecolor="#e5e7eb", edgecolor="none", zorder=1))
    ax.add_patch(Rectangle((0.3, 8.90), 9.4, 0.98, facecolor="#e5e7eb", edgecolor="none", zorder=1))
    ax.text(5.0, 0.60, r"Vacuum ($y<0,\ M_{\mathrm{out}}>0$)", ha="center", va="center", fontsize=6.9, color="#4b5563")
    ax.text(5.0, 9.39, r"Vacuum ($y>L_y,\ M_{\mathrm{out}}>0$)", ha="center", va="center", fontsize=6.9, color="#4b5563")

    # Chiral edge beams along y=0 and y=L_y
    ax.add_patch(Rectangle((0.5, 1.18), 9.0, 0.58, facecolor=C_ORANGE, alpha=0.18, zorder=1))
    ax.add_patch(Rectangle((0.5, 8.24), 9.0, 0.58, facecolor=C_BLUE, alpha=0.18, zorder=1))
    add_arrow(ax, (1.0, 1.47), (9.0, 1.47), color=C_ORANGE, lw=2.0, ms=10.5, zorder=5)
    add_arrow(ax, (9.0, 8.53), (1.0, 8.53), color=C_BLUE, lw=2.0, ms=10.5, zorder=5)
    ax.text(5.0, 1.84, r"Bottom chiral mode ($v_x=+1,\ \chi_-$)", ha="center", va="bottom", fontsize=6.8, color=C_ORANGE)
    ax.text(5.0, 8.15, r"Top chiral mode ($v_x=-1,\ \chi_+$)", ha="center", va="top", fontsize=6.8, color=C_BLUE)

    # 3x2 unit cells in the interior to show A/B orbitals & T_x, T_y clearly
    xs = [2.0, 5.0, 8.0]
    ys = [3.45, 6.05]
    for cx in xs:
        for cy in ys:
            box = FancyBboxPatch(
                (cx - 0.88, cy - 0.60),
                1.76,
                1.20,
                boxstyle="round,pad=0.05,rounding_size=0.22",
                facecolor="#ffffff",
                edgecolor="#9ca3af",
                lw=0.85,
                zorder=2,
            )
            ax.add_patch(box)
            ax.add_patch(Circle((cx - 0.40, cy), 0.26, facecolor=C_BLUE, edgecolor="white", lw=0.7, zorder=4))
            ax.add_patch(Circle((cx + 0.40, cy), 0.26, facecolor=C_ORANGE, edgecolor="white", lw=0.7, zorder=4))
            ax.text(cx - 0.40, cy, "A", color="white", ha="center", va="center", fontsize=6.6, fontweight="bold", zorder=5)
            ax.text(cx + 0.40, cy, "B", color="white", ha="center", va="center", fontsize=6.6, fontweight="bold", zorder=5)

    # Hopping arrows T_x and T_y + on-site disorder tag in clean open spaces
    for cy in ys:
        add_arrow(ax, (2.96, cy), (4.04, cy), color=C_GREEN, lw=1.25, ms=8.0)
        add_arrow(ax, (5.96, cy), (7.04, cy), color=C_GREEN, lw=1.25, ms=8.0)
    for cx in xs:
        add_arrow(ax, (cx, 4.13), (cx, 5.37), color=C_DARK, lw=1.15, ms=8.0)

    ax.text(3.5, 6.82, r"$T_x=\frac{1}{2}(\sigma_z+\mathrm{i}\sigma_x)$", ha="center", va="bottom", fontsize=6.7, color=C_GREEN)
    ax.text(8.0, 6.82, r"$m\sigma_z+V_{\mathbf{r}}D$", ha="center", va="bottom", fontsize=6.7, color=C_PURPLE, fontweight="bold")
    ax.text(5.16, 4.75, r"$T_y=\frac{1}{2}(\sigma_z+\mathrm{i}\sigma_y)$", ha="left", va="center", fontsize=6.6, color=C_DARK)

    # =========================================================================
    # (b) Jackiw-Rebbi mass domain wall M(y) and pseudospin selection
    # =========================================================================
    ax = fig.add_subplot(gs[0, 1])
    ax.set_title(r"(b)  Domain-wall locking", loc="left", fontweight="bold", pad=4)

    y = np.linspace(-2.2, 12.2, 500)
    Ly = 10.0
    M_prof = 0.85 * (1.0 - 1.65 * 0.5 * (np.tanh(y / 0.35) - np.tanh((y - Ly) / 0.35)))

    ax.axvspan(-2.2, 0.0, color="#e5e7eb", alpha=0.7, zorder=0)
    ax.axvspan(Ly, 12.2, color="#e5e7eb", alpha=0.7, zorder=0)
    ax.axvspan(0.0, Ly, color=C_LIGHT_GREEN, alpha=0.55, zorder=0)
    ax.axhline(0.0, color="0.45", ls=":", lw=0.85, zorder=1)
    ax.axvline(0.0, color="0.55", ls="--", lw=0.8, zorder=1)
    ax.axvline(Ly, color="0.55", ls="--", lw=0.8, zorder=1)

    ax.plot(y, M_prof, color=C_DARK, lw=1.5, label=r"Local mass $M(y)$", zorder=3)

    xi_in, xi_out = 1.75, 0.75
    psi_bot = np.where(y >= 0, np.exp(-y / xi_in), np.exp(y / xi_out)) * 0.86
    psi_top = np.where(y <= Ly, np.exp(-(Ly - y) / xi_in), np.exp(-(y - Ly) / xi_out)) * 0.86
    ax.fill_between(y, 0, psi_bot, color=C_ORANGE, alpha=0.25, zorder=2)
    ax.plot(y, psi_bot, color=C_ORANGE, lw=1.45, label=r"$|\psi_{\mathrm{bot}}|$ ($\chi_-,\ E=+q_x$)", zorder=4)
    ax.fill_between(y, 0, psi_top, color=C_BLUE, alpha=0.23, zorder=2)
    ax.plot(y, psi_top, color=C_BLUE, lw=1.45, label=r"$|\psi_{\mathrm{top}}|$ ($\chi_+,\ E=-q_x$)", zorder=4)

    # Unphysical diverging branch at y=0 (chi_+) placed cleanly to the left of legend
    y_div = np.linspace(0.0, 1.85, 60)
    psi_div = 0.24 * np.exp(y_div / 1.35)
    ax.plot(y_div, psi_div, ls="--", color=C_RED, lw=1.05, zorder=3)
    ax.text(1.25, 1.02, r"$\chi_+$ ($\times$)", fontsize=6.4, color=C_RED, ha="center", va="bottom", fontweight="bold")

    ax.plot([0.0, Ly], [0.0, 0.0], "o", ms=4.6, mfc="#fbbf24", mec=C_DARK, mew=0.9, zorder=5)
    ax.text(5.0, -0.44, r"Inverted: $M_{\mathrm{in}}=m-2<0$", ha="center", va="top", fontsize=6.7, color=C_GREEN)
    ax.text(5.0, -0.76, r"$\xi = |v|/|m-2|$", ha="center", va="top", fontsize=6.7, color=C_DARK)

    ax.set_xlim(-2.1, 12.1)
    ax.set_ylim(-1.05, 1.44)
    ax.set_xticks([0.0, 5.0, 10.0])
    ax.set_xticklabels([r"$0$", r"$L_y/2$", r"$L_y$"])
    ax.set_yticks([-0.5, 0.0, 0.85])
    ax.set_yticklabels([r"$M_{\mathrm{in}}$", r"$0$", r"$M_{\mathrm{out}}$"])
    ax.set_xlabel(r"Transverse coordinate $y$")
    ax.legend(loc="upper right", bbox_to_anchor=(0.98, 0.99), fontsize=5.9, frameon=True, facecolor="white", framealpha=0.92, edgecolor="none")

    # =========================================================================
    # (c) BZ valleys & Lead valley momentum matching at k_y = pi
    # =========================================================================
    ax = fig.add_subplot(gs[0, 2])
    ax.set_title(r"(c)  BZ $(\pi,\pi)$ & lead matching", loc="left", fontweight="bold", pad=4)
    ax.set_xlim(0, 10.2)
    ax.set_ylim(0, 10)
    ax.axis("off")

    bz_x0, bz_y0, bz_w, bz_h = 1.35, 5.40, 4.0, 3.80
    ax.add_patch(Rectangle((bz_x0, bz_y0), bz_w, bz_h, facecolor="#f8fafc", edgecolor=C_DARK, lw=1.0))
    cx_bz, cy_bz = bz_x0 + bz_w / 2, bz_y0 + bz_h / 2
    ax.plot([bz_x0, bz_x0 + bz_w], [cy_bz, cy_bz], ":", color="0.65", lw=0.7)
    ax.plot([cx_bz, cx_bz], [bz_y0, bz_y0 + bz_h], ":", color="0.65", lw=0.7)

    ax.plot([bz_x0, bz_x0 + bz_w], [bz_y0 + bz_h, bz_y0 + bz_h], "-", color=C_ORANGE, lw=2.0)
    ax.text(bz_x0 + bz_w + 0.25, bz_y0 + bz_h, r"$k_y=\pi$ slice", va="center", ha="left", fontsize=6.7, color=C_ORANGE)

    ax.plot(cx_bz, cy_bz, "s", ms=4.0, color=C_GREEN)
    ax.text(cx_bz + 0.16, cy_bz - 0.20, r"$\Gamma(0,0)$" + "\n" + r"$m=-2$", fontsize=6.0, color=C_GREEN, va="top")
    ax.plot([bz_x0 + bz_w, cx_bz], [cy_bz, bz_y0 + bz_h], "^", ms=3.8, color=C_GRAY)
    ax.plot(bz_x0 + bz_w, bz_y0 + bz_h, "o", ms=6.0, mfc=C_ORANGE, mec=C_RED, mew=1.1, zorder=5)
    ax.text(bz_x0 + bz_w + 0.25, bz_y0 + bz_h - 0.88, r"$M_{\mathrm{BZ}}(\pi,\pi)$" + "\nInverts at\n" + r"$m=2$", fontsize=6.3, color=C_RED, va="center")
    ax.text(bz_x0 + bz_w / 2, bz_y0 - 0.32, r"$k_x \in [-\pi,\pi]$", ha="center", va="top", fontsize=6.4, color=C_DARK)

    # Lower sub-diagram: Lead -> Sample wave matching at k_y = pi
    ax.add_patch(FancyBboxPatch((0.25, 0.30), 4.75, 3.90, boxstyle="round,pad=0.04,rounding_size=0.16", facecolor=C_LIGHT_BLUE, edgecolor=C_BLUE, lw=0.9))
    ax.add_patch(FancyBboxPatch((5.30, 0.30), 4.65, 3.90, boxstyle="round,pad=0.04,rounding_size=0.16", facecolor=C_LIGHT_ORANGE, edgecolor=C_ORANGE, lw=0.9))
    ax.text(2.62, 3.88, "Left Lead", ha="center", va="center", fontsize=6.8, fontweight="bold", color=C_BLUE)
    ax.text(7.62, 3.88, r"Sample ($0<\bar{m}<2$)", ha="center", va="center", fontsize=6.7, fontweight="bold", color=C_ORANGE)

    xw = np.linspace(0.50, 4.85, 120)
    yw = 2.68 + 0.22 * np.sin(5.2 * xw)
    ax.plot(xw, yw, color=C_GREEN, lw=1.35)
    add_arrow(ax, (4.85, 2.68), (9.55, 2.68), color=C_GREEN, lw=1.55, ms=9.0)
    ax.text(2.62, 3.16, r"Matched $(2,-1)$: real $k_x$", ha="center", fontsize=5.85, color=C_GREEN)
    ax.text(7.62, 3.10, r"$T \to 1$ ($G=e^2/h$)", ha="center", fontsize=6.1, color=C_GREEN)

    xw2 = np.linspace(0.50, 4.75, 100)
    yw2 = 1.22 + 0.18 * np.sin(5.0 * xw2)
    ax.plot(xw2, yw2, color=C_RED, lw=1.05, ls="--")
    add_arrow(ax, (4.65, 0.85), (0.95, 0.85), color=C_RED, lw=1.15, ms=8.0)
    xe = np.linspace(5.30, 7.05, 60)
    ye = 1.10 + 0.34 * np.exp(-(xe - 5.30) / 0.42)
    ax.plot(xe, ye, color=C_RED, lw=1.15)
    ax.text(2.62, 1.62, r"Mismatched $(1,-2)$: gap", ha="center", fontsize=5.8, color=C_RED)
    ax.text(7.75, 1.12, "Evanescent\n" + r"($G \ll e^2/h$)", ha="center", va="center", fontsize=6.0, color=C_RED)

    save_both(fig, "prb_schem_edge_and_valley")


def build_schem2_feynman_and_matrix() -> None:
    """Schematic 2 (Sec. III): SCBA rainbow vs crossed diagrams, commutator Dirac cones, TAI-I/TAI-II, and D_A pinning."""
    fig, axes = plt.subplots(2, 2, figsize=(7.15, 4.50), layout="constrained")

    # =========================================================================
    # (a) Dyson equation: nested SCBA rainbow diagrams vs crossed Cooperon
    # =========================================================================
    ax = axes[0, 0]
    ax.set_title(r"(a)  SCBA rainbow sum vs. crossed diagrams", loc="left", fontweight="bold", pad=3)
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6.4)
    ax.axis("off")

    ax.text(0.15, 5.88, r"Included in SCBA ($\Sigma^{(\sigma_0)} \equiv \Sigma^{(\sigma_z)}$):", fontsize=6.8, fontweight="bold", color=C_BLUE)
    y_top = 3.72
    add_arrow(ax, (0.25, y_top + 0.08), (1.70, y_top + 0.08), color=C_BLUE, lw=1.4, ms=8)
    add_arrow(ax, (0.25, y_top - 0.08), (1.70, y_top - 0.08), color=C_BLUE, lw=1.4, ms=8)
    ax.text(0.98, y_top - 0.52, r"$\langle G^R\rangle$", ha="center", fontsize=7.2, color=C_BLUE)
    ax.text(2.00, y_top, r"$=$", ha="center", va="center", fontsize=8.8)
    add_arrow(ax, (2.30, y_top), (3.50, y_top), color=C_DARK, lw=1.15, ms=8)
    ax.text(2.90, y_top - 0.52, r"$G_0^R$", ha="center", fontsize=7.2, color=C_DARK)
    ax.text(3.80, y_top, r"$+$", ha="center", va="center", fontsize=8.8)

    x_rb0, x_rb1 = 4.20, 9.55
    ax.plot([x_rb0, x_rb1], [y_top, y_top], color=C_DARK, lw=1.2)
    add_arrow(ax, (9.1, y_top), (9.7, y_top), color=C_BLUE, lw=1.4, ms=8)
    arc_outer = Arc(((4.65 + 8.65) / 2, y_top), 4.0, 2.05, angle=0, theta1=0, theta2=180, ls="--", lw=1.15, color=C_ORANGE)
    arc_inner = Arc(((5.65 + 7.65) / 2, y_top), 2.0, 1.10, angle=0, theta1=0, theta2=180, ls="--", lw=1.05, color=C_ORANGE)
    ax.add_patch(arc_outer)
    ax.add_patch(arc_inner)
    for xv in (4.65, 5.65, 7.65, 8.65):
        ax.plot(xv, y_top, "o", ms=3.8, color=C_ORANGE, zorder=5)
        ax.text(xv, y_top - 0.42, r"$D$", ha="center", fontsize=6.6, color=C_ORANGE)
    ax.text(6.65, y_top + 1.18, r"$\langle V^2\rangle = W^2/12$ (non-crossing)", ha="center", fontsize=6.3, color=C_ORANGE)

    ax.plot([0.15, 9.85], [2.65, 2.65], ":", color="0.72", lw=0.8)

    ax.text(0.15, 2.15, r"Omitted beyond SCBA (distinguishes $\sigma_0$ vs. $\sigma_z$):", fontsize=6.7, fontweight="bold", color=C_PURPLE)
    yb = 0.68
    ax.plot([0.9, 5.5], [yb, yb], color=C_DARK, lw=1.2)
    arc_c1 = Arc((2.7, yb), 2.6, 1.65, angle=0, theta1=0, theta2=180, ls="--", lw=1.15, color=C_PURPLE)
    arc_c2 = Arc((3.7, yb), 2.6, 1.65, angle=0, theta1=0, theta2=180, ls="--", lw=1.15, color=C_RED)
    ax.add_patch(arc_c1)
    ax.add_patch(arc_c2)
    for xv, col in ((1.4, C_PURPLE), (2.4, C_RED), (4.0, C_PURPLE), (5.0, C_RED)):
        ax.plot(xv, yb, "s", ms=3.5, color=col, zorder=5)
    ax.text(5.85, 1.08, "Crossed Cooperon\n& rare clusters\n" + r"$\Rightarrow$ localization", ha="left", va="center", fontsize=6.3, color=C_PURPLE)

    # =========================================================================
    # (b) Matrix commutator sign law & Dirac-cone mass evolution
    # =========================================================================
    ax = axes[0, 1]
    ax.set_title(r"(b)  Commutator sign law $D\sigma_z D = s_D\sigma_z$", loc="left", fontweight="bold", pad=3)
    ax.set_xlim(0, 10.5)
    ax.set_ylim(-2.15, 2.35)
    ax.axis("off")

    q = np.linspace(-1.05, 1.05, 120)
    c1 = 1.75
    e1 = np.sqrt(q**2 + 0.85**2)
    ax.plot(c1 + q, +e1, color=C_GREEN, lw=1.4)
    ax.plot(c1 + q, -e1, color=C_GREEN, lw=1.4)
    add_arrow(ax, (c1, 0.35), (c1, 0.82), color=C_GREEN, lw=1.1, ms=7)
    add_arrow(ax, (c1, -0.35), (c1, -0.82), color=C_GREEN, lw=1.1, ms=7)
    ax.text(c1, 1.88, r"$\{D,\sigma_z\}=0$" + "\n" + r"($\sigma_{x,y},\ s_D=-1$)", ha="center", fontsize=6.5, color=C_GREEN, fontweight="bold")
    ax.text(c1, -1.88, r"$\bar{m} > m > 2$" + "\nGap widens\n(No TAI)", ha="center", fontsize=6.2, color=C_GREEN)

    c2 = 5.15
    e2 = np.sqrt(q**2 + 0.38**2)
    ax.plot(c2 + q, +e2, color=C_DARK, lw=1.35)
    ax.plot(c2 + q, -e2, color=C_DARK, lw=1.35)
    ax.text(c2, 1.88, "Clean start\n" + r"($m=2.2,\ C=0$)", ha="center", fontsize=6.5, color=C_DARK, fontweight="bold")
    ax.text(c2, -1.88, r"$M_0=m-2>0$" + "\nTrivial insulator\n" + r"(with $+q^2\sigma_z/2$)", ha="center", fontsize=6.2, color=C_DARK)

    c3 = 8.65
    e3 = np.sqrt(q**2 + 0.52**2)
    ax.plot(c3 + q, +e3, color=C_BLUE, lw=1.4)
    ax.plot(c3 + q, -e3, color=C_BLUE, lw=1.4)
    qe = np.linspace(-0.75, 0.75, 50)
    ax.plot(c3 + qe, +0.9 * qe, color=C_ORANGE, lw=1.55)
    ax.plot(c3 + qe, -0.9 * qe, ls="--", color=C_BLUE, lw=1.25)
    ax.text(c3, 1.88, r"$[D,\sigma_z]=0$" + "\n" + r"($\sigma_{0,z},\ s_D=+1$)", ha="center", fontsize=6.5, color=C_ORANGE, fontweight="bold")
    ax.text(c3, -1.88, r"$\bar{m} < 2\ (C=-1)$" + "\nBand inversion!\nChiral TAI edge", ha="center", fontsize=6.2, color=C_ORANGE)

    add_arrow(ax, (4.0, 0.0), (2.9, 0.0), color=C_GREEN, lw=1.2, ms=8.5)
    add_arrow(ax, (6.3, 0.0), (7.5, 0.0), color=C_ORANGE, lw=1.2, ms=8.5)

    # =========================================================================
    # (c) TAI-I (spectral gap) vs TAI-II (mobility gap) across W_Gamma = 4.854
    # =========================================================================
    ax = axes[1, 0]
    ax.set_title(r"(c)  TAI-I (spectral gap) $\to$ TAI-II (mobility gap)", loc="left", fontweight="bold", pad=3)
    ax.set_xlim(0, 10)
    ax.set_ylim(-1.6, 1.75)
    ax.axis("off")

    E = np.linspace(-1.45, 1.45, 300)
    dos1 = np.where(np.abs(E) > 0.48, 1.35 * np.sqrt(np.maximum(0, np.abs(E) - 0.48)) * np.exp(-0.55 * (np.abs(E) - 0.48)), 0.0)
    ax.fill_betweenx(E, 0.8, 0.8 + dos1 * 2.3, color=C_BLUE, alpha=0.25)
    ax.plot(0.8 + dos1 * 2.3, E, color=C_BLUE, lw=1.25)
    ax.plot([0.8, 0.8], [-1.45, 1.45], color=C_DARK, lw=0.9)
    ax.plot([1.05, 1.05], [-0.48, 0.48], color=C_ORANGE, lw=2.0)
    ax.plot([0.65, 3.6], [0.0, 0.0], ":", color=C_DARK, lw=0.8)
    ax.text(2.1, 1.52, r"TAI-I ($W_*<W<4.85$)", ha="center", fontsize=6.7, fontweight="bold", color=C_BLUE)
    ax.text(2.35, 0.08, "Spectral gap\n(only chiral edge)", ha="center", va="bottom", fontsize=6.1, color=C_ORANGE)

    add_arrow(ax, (4.05, 0.0), (5.25, 0.0), color=C_DARK, lw=1.2, ms=8.5)
    ax.text(4.65, 0.22, r"$W > W_\Gamma$" + "\n" + r"$\mathrm{Im}\,\Sigma_0 \neq 0$", ha="center", fontsize=6.2, color="#7a1f5c")

    dos2_ext = np.where(np.abs(E) > 0.65, 1.3 * np.sqrt(np.maximum(0, np.abs(E) - 0.65)) * np.exp(-0.6 * (np.abs(E) - 0.65)), 0.0)
    dos2_loc = 0.42 * np.exp(-0.8 * E**2)
    tot2 = np.maximum(dos2_ext * 2.3, dos2_loc * 2.3)
    ax.fill_betweenx(E, 5.7, 5.7 + tot2, where=(np.abs(E) <= 0.72), color="#d97706", alpha=0.22, hatch="///", edgecolor="#b45309", lw=0.0)
    ax.fill_betweenx(E, 5.7, 5.7 + tot2, where=(np.abs(E) > 0.68), color=C_BLUE, alpha=0.25)
    ax.plot(5.7 + tot2, E, color=C_DARK, lw=1.2)
    ax.plot([5.7, 5.7], [-1.45, 1.45], color=C_DARK, lw=0.9)
    ax.plot([5.92, 5.92], [-0.70, 0.70], color=C_ORANGE, lw=2.2)
    ax.plot([5.55, 9.4], [0.0, 0.0], ":", color=C_DARK, lw=0.8)
    ax.text(7.6, 1.52, r"TAI-II ($4.85<W<5.5$)", ha="center", fontsize=6.7, fontweight="bold", color="#b45309")
    ax.text(8.25, 0.02, "Localized bulk\n(Mobility gap!)\n" + r"Edge $G=e^2/h$", ha="center", va="center", fontsize=6.1, color="#92400e", bbox=dict(boxstyle="round,pad=0.12", facecolor="white", alpha=0.82, edgecolor="none"))

    # =========================================================================
    # (d) Single-orbital D_A = diag(1,0) pinning & window shift
    # =========================================================================
    ax = axes[1, 1]
    ax.set_title(r"(d)  Single-orbital $D_A=\mathrm{diag}(1,0)$ pinning", loc="left", fontweight="bold", pad=3)
    ax.set_xlim(0, 10)
    ax.set_ylim(-0.78, 0.68)
    ax.axhline(0.0, ls=":", color="0.55", lw=0.8)
    ax.axhline(-0.20, ls="--", color=C_ORANGE, lw=0.95)

    ax.plot([1.0, 2.45], [0.20, 0.20], color=C_BLUE, lw=2.2)
    ax.plot([1.0, 2.45], [-0.20, -0.20], color=C_ORANGE, lw=2.2)
    ax.text(1.72, 0.25, r"$|(\pi,\pi),A\rangle$ ($+0.20$)", ha="center", va="bottom", fontsize=6.3, color=C_BLUE)
    ax.text(1.72, -0.34, r"$|(\pi,\pi),B\rangle$ ($-0.20$)", ha="center", va="top", fontsize=6.3, color=C_ORANGE)
    ax.text(1.72, 0.54, "Clean ($W=0$)", ha="center", fontsize=6.7, fontweight="bold", color=C_DARK)

    add_arrow(ax, (2.75, 0.0), (4.10, -0.15), color=C_BLUE, lw=1.2, ms=8.5)
    ax.text(3.42, 0.06, r"$+V_{\mathbf{r}}D_A$", ha="center", fontsize=6.5, color=C_BLUE)

    ax.add_patch(Rectangle((4.45, -0.20), 1.95, 0.58, facecolor=C_BLUE, alpha=0.22, edgecolor=C_BLUE, lw=0.8))
    ax.text(5.42, 0.10, "Shaken $A$-states\n(swallow $E_F=0$)", ha="center", va="center", fontsize=6.0, color=C_BLUE)
    ax.plot([4.35, 6.55], [-0.20, -0.20], color=C_ORANGE, lw=2.4)
    ax.plot(6.55, -0.20, "o", ms=4.5, color=C_ORANGE)
    # Place pinned label cleanly ABOVE y = -0.20 with white pill background so dashed line never crosses text!
    ax.text(
        6.78,
        -0.06,
        r"$D_A|B\rangle=0$" + "\nPinned at $-0.20$!",
        ha="left",
        va="center",
        fontsize=6.2,
        color=C_ORANGE,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.92),
    )

    ax.add_patch(Rectangle((4.45, -0.43), 1.95, 0.23, facecolor=C_LIGHT_GREEN, edgecolor=C_GREEN, lw=1.0))
    ax.text(5.42, -0.315, "Shifted TAI gap\n" + r"$G = e^2/h$", ha="center", va="center", fontsize=6.1, color=C_GREEN, fontweight="bold")
    ax.add_patch(Rectangle((4.45, -0.68), 1.95, 0.25, facecolor=C_GRAY, alpha=0.20, edgecolor=C_GRAY, lw=0.7))
    ax.text(5.42, 0.54, r"$D_A$ ($W=5$)", ha="center", fontsize=6.7, fontweight="bold", color=C_BLUE)

    ax.add_patch(FancyBboxPatch((6.85, -0.68), 2.85, 0.34, boxstyle="round,pad=0.04,rounding_size=0.08", facecolor=C_LIGHT_ORANGE, edgecolor=C_ORANGE, lw=0.8))
    ax.text(8.28, -0.51, r"Mirror $D_B$: $E_F > +0.20$", ha="center", va="center", fontsize=6.1, color=C_ORANGE)

    ax.set_yticks([-0.4, -0.2, 0.0, 0.2])
    ax.set_yticklabels([r"$-0.4$", r"$-0.2$", r"$0$", r"$+0.2$"])
    ax.set_xticks([])
    ax.set_ylabel(r"Energy $E_F$")

    save_both(fig, "prb_schem_feynman_and_matrix")


def build_schem3_phases_and_classD() -> None:
    """Schematic 3 (Secs. IV-V): Multi-scale phase panorama, cross-edge stepping-stone tunneling, & Majorana-Shockley percolation."""
    fig = plt.figure(figsize=(7.15, 4.65), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.02, 1.25], hspace=0.10, wspace=0.06)

    # =========================================================================
    # (a) Top full-width: Multi-scale disorder phase panorama (m = 2.2, E_F = 0)
    # =========================================================================
    ax = fig.add_subplot(gs[0, :])
    ax.set_title(r"(a)  Multi-scale phase panorama across disorder strength $W$ ($m=2.2,\ E_F=0$)", loc="left", fontweight="bold", pad=4)
    ax.set_xlim(0, 15.2)
    ax.set_ylim(0.15, 3.85)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)

    def draw_bar(y0, segs):
        h = 0.80
        for w0, w1, col, alpha, txt, tcol, fsz in segs:
            ax.add_patch(Rectangle((w0, y0), w1 - w0, h, facecolor=col, alpha=alpha, edgecolor=C_DARK, lw=0.75))
            ax.text((w0 + w1) / 2, y0 + h / 2, txt, ha="center", va="center", fontsize=fsz, color=tcol, fontweight="bold")

    draw_bar(
        2.80,
        [
            (0.0, 2.50, "#e5e7eb", 0.9, "Trivial ($C=0$)", C_DARK, 6.4),
            (2.50, 4.85, "#dbeafe", 0.95, "TAI-I ($Q=-1$)", C_BLUE, 6.4),
            (4.85, 5.95, "#bfdbfe", 0.95, "TAI-II", "#1e40af", 6.1),
            (5.95, 15.0, "#f3f4f6", 0.95, r"Class-A Anderson Localized Insulator ($G_{\mathrm{typ}}\propto \mathrm{e}^{-2L/\xi}$)", C_GRAY, 6.4),
        ],
    )
    draw_bar(
        1.60,
        [
            (0.0, 2.50, "#e5e7eb", 0.9, "Trivial ($C=0$)", C_DARK, 6.4),
            (2.50, 4.85, "#ffedd5", 0.95, "TAI-I ($Q=-1$)", C_ORANGE, 6.4),
            (4.85, 5.95, "#fed7aa", 0.95, "TAI-II", "#9a3412", 6.1),
            (5.95, 12.5, "#fef3c7", 0.95, "Class-D Zero-Mode Diffusive Phase\n(Majorana-Shockley percolation)", "#92400e", 6.0),
            (12.5, 15.0, "#f3f4f6", 0.95, "Class-D\nLocalized", C_GRAY, 5.9),
        ],
    )
    draw_bar(
        0.40,
        [
            (0.0, 15.0, "#ecfdf5", 0.85, r"Anticommuting $\{D,\sigma_z\}=0$ ($\sigma_x,\sigma_y$): Effective mass $\bar{m}$ increases $\Rightarrow$ Trivial / Localized ($Q=0$)", C_GREEN, 6.4),
        ],
    )

    for xv in (2.50, 4.85, 12.5):
        ax.axvline(xv, ymin=0.32, ymax=0.96, ls="--", color=C_DARK, lw=0.85)
    ax.set_yticks([0.80, 2.00, 3.20])
    ax.set_yticklabels([r"$D=\sigma_x,\sigma_y$", r"$D=\sigma_z$ (D)", r"$D=\sigma_0$ (A)"], fontsize=7.5, fontweight="bold")
    ax.set_xticks([0, 2.5, 4.85, 6.0, 8.5, 12.5, 15.0])
    ax.set_xlabel(r"Disorder full width $W$")

    # =========================================================================
    # (b) Bottom-left: Finite-width cross-edge stepping-stone tunneling (W=4, L>>M)
    # =========================================================================
    ax = fig.add_subplot(gs[1, 0])
    ax.set_title(r"(b)  Cross-edge tunneling ($W=4,\ L \gg M$)", loc="left", fontweight="bold", pad=3)
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6.45)
    ax.axis("off")

    ax.add_patch(FancyBboxPatch((0.4, 3.50), 9.2, 2.35, boxstyle="round,pad=0.03,rounding_size=0.12", facecolor="#f8fafc", edgecolor=C_BLUE, lw=0.95))
    add_arrow(ax, (9.2, 5.58), (0.8, 5.58), color=C_BLUE, lw=1.7, ms=9.0)
    add_arrow(ax, (0.8, 3.78), (9.2, 3.78), color=C_ORANGE, lw=1.7, ms=9.0)
    for px, py, r in ((3.2, 4.50, 0.30), (5.0, 4.90, 0.28), (7.1, 4.60, 0.27)):
        ax.add_patch(Circle((px, py), r, facecolor=C_RED, alpha=0.25, edgecolor=C_RED, lw=0.9))
    add_arrow(ax, (2.6, 3.84), (3.1, 4.30), color=C_RED, lw=1.05, ls="--", ms=7.2, rad=0.15)
    add_arrow(ax, (3.45, 4.62), (4.75, 4.86), color=C_RED, lw=1.05, ls="--", ms=7.2, rad=-0.1)
    add_arrow(ax, (5.15, 5.12), (5.8, 5.52), color=C_RED, lw=1.05, ls="--", ms=7.2, rad=0.15)
    ax.text(5.0, 6.00, r"$D=\sigma_0$ (broken PHS): puddle-assisted backscattering ($G_{\mathrm{typ}}\downarrow$)", ha="center", fontsize=6.1, color=C_BLUE, fontweight="bold")

    ax.add_patch(FancyBboxPatch((0.4, 0.40), 9.2, 2.35, boxstyle="round,pad=0.03,rounding_size=0.12", facecolor="#fffbeb", edgecolor=C_ORANGE, lw=0.95))
    add_arrow(ax, (9.2, 2.48), (0.8, 2.48), color=C_BLUE, lw=1.8, ms=9.0)
    add_arrow(ax, (0.8, 0.68), (9.2, 0.68), color=C_ORANGE, lw=1.8, ms=9.0)
    ax.text(5.0, 1.58, r"PHS $\pm E$ symmetry protects mobility gap $\Rightarrow$ decoupled", ha="center", va="center", fontsize=6.1, color="#92400e")
    ax.text(5.0, 2.90, r"$D=\sigma_z$ (exact PHS): $G_{\mathrm{typ}}=0.9998$ even at $L=1920$", ha="center", fontsize=6.1, color=C_ORANGE, fontweight="bold")

    # =========================================================================
    # (c) Bottom-right: Strong disorder Class-D Majorana-Shockley zero-mode percolation
    # =========================================================================
    ax = fig.add_subplot(gs[1, 1])
    ax.set_title(r"(c)  Class-D Majorana-Shockley percolation ($W=8.5$)", loc="left", fontweight="bold", pad=3)
    ax.set_xlim(0, 10.2)
    ax.set_ylim(0, 6.45)
    ax.axis("off")

    ax.add_patch(Rectangle((0.08, 0.55), 0.46, 5.25, facecolor=C_LIGHT_BLUE, edgecolor=C_BLUE, lw=0.8))
    ax.add_patch(Rectangle((6.82, 0.55), 0.46, 5.25, facecolor=C_LIGHT_BLUE, edgecolor=C_BLUE, lw=0.8))
    ax.text(0.31, 3.18, "Lead L", rotation=90, ha="center", va="center", fontsize=6.1, color=C_BLUE, fontweight="bold")
    ax.text(7.05, 3.18, "Lead R", rotation=90, ha="center", va="center", fontsize=6.1, color=C_BLUE, fontweight="bold")
    ax.add_patch(Rectangle((0.54, 0.55), 6.28, 5.25, facecolor="#f8fafc", edgecolor=C_DARK, lw=0.9))

    gx = np.linspace(0.56, 6.80, 140)
    gy = np.linspace(0.57, 5.78, 120)
    GX, GY = np.meshgrid(gx, gy)
    islands = [(1.65, 3.85, 0.68), (3.15, 2.15, 0.72), (4.55, 4.15, 0.70), (5.80, 2.65, 0.66)]
    M_field = np.ones_like(GX) * 0.45
    for x0, y0, r0 in islands:
        M_field -= 1.05 * np.exp(-((GX - x0) ** 2 + (GY - y0) ** 2) / (r0**2))

    ax.contourf(GX, GY, M_field, levels=[-2.0, 0.0], colors=[C_ORANGE], alpha=0.25)
    ax.contour(GX, GY, M_field, levels=[0.0], colors=[C_ORANGE], linewidths=1.45)

    pts = [(0.54, 3.85), (1.65, 3.85), (3.15, 2.15), (4.55, 4.15), (5.80, 2.65), (6.82, 2.65)]
    for p_a, p_b in zip(pts[:-1], pts[1:]):
        add_arrow(ax, p_a, p_b, color=C_GREEN, lw=1.55, style="-|>", ms=8.2, rad=0.08)

    ax.text(1.75, 4.95, r"$M(\mathbf{r})<0$ island" + "\n" + r"($E\approx 0$ bound mode)", ha="center", fontsize=5.8, color=C_ORANGE, fontweight="bold")
    ax.text(3.68, 0.82, r"Resonant $E_F=0$ percolation ($G_{\mathrm{typ}}$ grows)", ha="center", fontsize=5.75, color=C_GREEN, fontweight="bold")

    ax.add_patch(FancyBboxPatch((7.50, 0.65), 2.52, 5.05, boxstyle="round,pad=0.05,rounding_size=0.15", facecolor="#fef2f2", edgecolor=C_RED, lw=0.9))
    ax.text(8.76, 5.22, "Break PHS:", ha="center", fontsize=6.6, fontweight="bold", color=C_RED)
    ax.text(8.76, 4.18, r"1. Detune $E_F \neq 0$" + "\n" + r"($L > L_E \sim \sqrt{\mathcal{D}/|E_F|}$)", ha="center", fontsize=5.9, color=C_DARK)
    ax.text(8.76, 2.88, "2. Kinetic term\n" + r"$-t_0(\cos k_x\!+\!\cos k_y)\sigma_0$", ha="center", fontsize=5.8, color=C_DARK)
    ax.text(8.76, 1.45, r"Links detune ($\times$)" + "\n" + r"$\Downarrow$" + "\nClass-A Loc.!", ha="center", fontsize=6.2, fontweight="bold", color=C_RED)

    save_both(fig, "prb_schem_phases_and_classD")


def build_schem4_metamaterials() -> None:
    """Schematic 4 (Sec. VI): Helical photonic waveguide array & active two-node QWZ topolectrical circuit."""
    fig = plt.figure(figsize=(7.15, 3.45), layout="constrained")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.02, 1.18], wspace=0.06)

    # =========================================================================
    # (a) Femtosecond-laser-written helical photonic waveguide array
    # =========================================================================
    ax = fig.add_subplot(gs[0, 0])
    ax.set_title(r"(a)  Helical photonic waveguide array", loc="left", fontweight="bold", pad=4)
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 8.4)
    ax.axis("off")

    # Propagation axis z arrow on left with rotated vertical label (zero overlap with top box!)
    add_arrow(ax, (0.85, 1.15), (0.85, 6.75), color=C_DARK, lw=1.25, ms=9)
    ax.text(0.35, 3.95, r"Propagation $z$ (effective time $t$)", rotation=90, ha="center", va="center", fontsize=6.5, color=C_DARK, fontweight="bold")

    z = np.linspace(1.2, 6.65, 250)
    wgs = [
        (2.25, C_BLUE, "A"),
        (3.95, C_ORANGE, "B"),
        (5.65, C_BLUE, "A"),
        (7.35, C_ORANGE, "B"),
    ]
    for x0, col, sub in wgs:
        xh = x0 + 0.28 * np.sin(2.0 * np.pi * (z - 1.2) / 2.15)
        ax.plot(xh, z, color=col, lw=2.0, zorder=3)
        ax.add_patch(Circle((x0, 1.15), 0.26, facecolor=col, edgecolor="white", lw=0.7, zorder=4))
        ax.text(x0, 1.15, sub, color="white", ha="center", va="center", fontsize=6.6, fontweight="bold", zorder=5)

    ax.text(4.80, 0.42, r"Bipartite sublattices $A$ ($+\Delta_0$) and $B$ ($-\Delta_0$)", ha="center", fontsize=6.3, color=C_DARK)

    add_arrow(ax, (8.25, 2.1), (8.25, 4.25), color=C_DARK, lw=0.95, style="<->", ms=7.2)
    ax.text(8.45, 3.18, "Helix\npitch $Z$", ha="left", va="center", fontsize=6.3, color=C_DARK)

    add_arrow(ax, (2.50, 3.75), (3.70, 3.75), color=C_PURPLE, lw=1.1, style="<->", ms=7.2)
    ax.text(3.10, 4.02, r"$\delta d \leftrightarrow \sigma_{x,y}$", ha="center", fontsize=6.1, color=C_PURPLE, fontweight="bold")

    ax.add_patch(FancyBboxPatch((1.15, 7.05), 8.65, 1.12, boxstyle="round,pad=0.04,rounding_size=0.14", facecolor=C_LIGHT_GREEN, edgecolor=C_GREEN, lw=0.85))
    ax.text(
        5.48,
        7.61,
        r"Index $\delta n_{A,B}$:  $\delta n_A\!=\!\delta n_B \leftrightarrow \sigma_0$,   $\delta n_A\!=\!-\delta n_B \leftrightarrow \sigma_z$"
        + "\n"
        + r"Selective $\delta n_A\neq 0,\ \delta n_B=0 \leftrightarrow D_A$ (shifts Bott window to $\varepsilon<0$!)",
        ha="center",
        va="center",
        fontsize=6.0,
        color=C_DARK,
    )

    # =========================================================================
    # (b) Two-node active QWZ topolectrical circuit blueprint
    # =========================================================================
    ax = fig.add_subplot(gs[0, 1])
    ax.set_title(r"(b)  Two-node active QWZ topolectrical circuit", loc="left", fontweight="bold", pad=4)
    ax.set_xlim(0, 11.4)
    ax.set_ylim(0, 8.4)
    ax.axis("off")

    ax.add_patch(FancyBboxPatch((0.55, 1.75), 6.55, 6.00, boxstyle="round,pad=0.05,rounding_size=0.2", facecolor="#f8fafc", edgecolor=C_DARK, lw=0.95, ls="--"))
    ax.text(3.82, 7.42, r"Unit cell $\mathbf{r}=(x,y)$", ha="center", fontsize=6.8, fontweight="bold", color=C_DARK)

    na = (2.40, 5.75)
    nb = (2.40, 3.15)
    ax.add_patch(Circle(na, 0.34, facecolor=C_BLUE, edgecolor="white", lw=0.9, zorder=5))
    ax.add_patch(Circle(nb, 0.34, facecolor=C_ORANGE, edgecolor="white", lw=0.9, zorder=5))
    ax.text(na[0], na[1], r"$V_A$", color="white", ha="center", va="center", fontsize=6.9, fontweight="bold", zorder=6)
    ax.text(nb[0], nb[1], r"$V_B$", color="white", ha="center", va="center", fontsize=6.9, fontweight="bold", zorder=6)

    for (nx, ny), col, tag in ((na, C_BLUE, r"$+C_m\!+\!\delta C_A$"), (nb, C_ORANGE, r"$-C_m\!+\!\delta C_B$")):
        ax.plot([nx - 0.34, 1.18], [ny, ny], color=col, lw=1.2)
        ax.plot([1.18, 1.18], [ny - 0.25, ny + 0.25], color=col, lw=1.6)
        ax.plot([1.00, 1.00], [ny - 0.25, ny + 0.25], color=col, lw=1.6)
        ax.plot([1.00, 0.74], [ny, ny], color=col, lw=1.2)
        ax.plot([0.74, 0.74], [ny - 0.32, ny + 0.32], color=C_DARK, lw=1.2)
        ax.plot([0.62, 0.62], [ny - 0.20, ny + 0.20], color=C_DARK, lw=1.0)
        ax.text(1.45, ny + 0.36, tag, ha="center", fontsize=5.9, color=col, fontweight="bold")

    ax.plot([2.40, 2.40], [5.41, 4.72], color=C_PURPLE, lw=1.2)
    ax.plot([2.40, 2.40], [4.18, 3.49], color=C_PURPLE, lw=1.2)
    ax.add_patch(FancyBboxPatch((1.65, 4.18), 1.50, 0.54, boxstyle="round,pad=0.02,rounding_size=0.08", facecolor="#f3e8ff", edgecolor=C_PURPLE, lw=0.9))
    ax.text(2.40, 4.45, r"$\delta C_x$ / INIC", ha="center", va="center", fontsize=5.9, color=C_PURPLE, fontweight="bold")
    ax.text(3.30, 4.45, r"$\leftrightarrow V_{\mathbf{r}}\sigma_{x,y}$", ha="left", va="center", fontsize=6.1, color=C_PURPLE)

    ax.plot([2.74, 4.60], [5.75, 5.75], color=C_GREEN, lw=1.25)
    ax.add_patch(FancyBboxPatch((4.60, 5.38), 2.18, 0.74, boxstyle="round,pad=0.03,rounding_size=0.1", facecolor=C_LIGHT_GREEN, edgecolor=C_GREEN, lw=0.95))
    ax.text(5.69, 5.75, r"$\pm C_0/2$ ($\frac{1}{2}\sigma_z$)", ha="center", va="center", fontsize=6.1, color=C_GREEN, fontweight="bold")
    add_arrow(ax, (6.80, 5.75), (7.95, 5.75), color=C_GREEN, lw=1.3, ms=8.5)

    ax.plot([2.74, 4.60], [3.15, 3.15], color=C_ORANGE, lw=1.25)
    ax.add_patch(FancyBboxPatch((4.60, 2.75), 2.18, 0.80, boxstyle="round,pad=0.03,rounding_size=0.1", facecolor=C_LIGHT_ORANGE, edgecolor=C_ORANGE, lw=0.95))
    ax.text(5.69, 3.15, "Op-amp INIC\n" + r"($\frac{\mathrm{i}}{2}\sigma_{x,y}$ chiral)", ha="center", va="center", fontsize=5.9, color=C_ORANGE, fontweight="bold")
    add_arrow(ax, (6.80, 3.15), (7.95, 3.15), color=C_ORANGE, lw=1.3, ms=8.5)
    ax.text(8.05, 4.45, "Neighbor\n" + r"$\mathbf{r}+\hat{\mathbf{x}},\hat{\mathbf{y}}$", ha="left", va="center", fontsize=6.3, color=C_DARK, fontweight="bold")

    ax.add_patch(FancyBboxPatch((0.35, 0.22), 10.80, 1.25, boxstyle="round,pad=0.04,rounding_size=0.14", facecolor=C_LIGHT_BLUE, edgecolor=C_BLUE, lw=0.85))
    ax.text(
        5.75,
        0.84,
        r"Hardware map:  $\delta C_A\!=\!+\delta C_B \Rightarrow \sigma_0$ (Class A),   $\delta C_A\!=\!-\delta C_B \Rightarrow \sigma_z$ (Class D at $\omega_0$)"
        + "\n"
        + r"Ohmic loss $\eta_{\mathrm{eff}}\simeq 1/(2Q_{\mathrm{eff}})$:  TAI edge survives $Q_{\mathrm{eff}}\!\sim\!150$; Class-D bulk needs $Q_{\mathrm{eff}}\!\gtrsim\!5\times 10^3$",
        ha="center",
        va="center",
        fontsize=5.85,
        color=C_DARK,
    )

    save_both(fig, "prb_schem_metamaterials")


def main() -> None:
    setup_style()
    build_schem1_edge_and_valley()
    build_schem2_feynman_and_matrix()
    build_schem3_phases_and_classD()
    build_schem4_metamaterials()
    print("Successfully built all 4 refined PRB physics schematics in figs/trackB/.")


if __name__ == "__main__":
    main()
