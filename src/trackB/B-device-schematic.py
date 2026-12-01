"""Draw the geometry and numerical procedure used for the QWZ transport study."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle


INK = "#172c40"
GRAY = "#415264"
LEAD = "#dfeaf4"
LEAD_GRID = "#91a9c0"
BODY = "#f6e9d6"
BODY_GRID = "#ae8c5b"
DISORDER = "#97552e"
TEAL = "#087a79"
RULE = "#b7c5d2"


def label(ax, x, y, value, **kwargs):
    options = {"ha": "center", "va": "center", "color": INK, "fontsize": 8.2}
    options.update(kwargs)
    ax.text(x, y, value, **options)


def arrow(ax, start, stop, color=INK, style="-|>", **kwargs):
    options = {"mutation_scale": 7, "lw": 0.8, "color": color, "arrowstyle": style}
    options.update(kwargs)
    ax.add_patch(FancyArrowPatch(start, stop, **options))


def device(ax):
    label(ax, 0.16, 3.27, "(a)  Two-terminal device", ha="left", fontweight="bold", fontsize=9.4)
    x0, x1, x2, x3 = 0.56, 1.45, 3.37, 4.27
    bottom, top = 1.79, 2.62
    for left, right, color in ((x0, x1, LEAD), (x1, x2, BODY), (x2, x3, LEAD)):
        ax.add_patch(Rectangle((left, bottom), right - left, top - bottom, facecolor=color, lw=0))

    rows = [1.91, 2.10, 2.29, 2.48]
    left_columns = [0.64, 0.83, 1.02, 1.21, 1.40]
    sample_columns = [1.59, 1.79, 1.99, 2.19, 2.39, 2.59, 2.79, 2.99, 3.19]
    right_columns = [3.39, 3.59, 3.79, 3.99, 4.19]
    for columns, color, endpoints in (
        (left_columns, LEAD_GRID, (x0, x1)),
        (sample_columns, BODY_GRID, (x1, x2)),
        (right_columns, LEAD_GRID, (x2, x3)),
    ):
        for row in rows:
            ax.plot(endpoints, [row, row], lw=0.45, color=color)
            ax.scatter(columns, [row] * len(columns), s=3, color=color, lw=0, zorder=4)
        for column in columns:
            ax.plot([column, column], [rows[0], rows[-1]], lw=0.45, color=color)

    ax.scatter(
        sample_columns * len(rows),
        [row for row in rows for _ in sample_columns],
        s=10,
        color=DISORDER,
        edgecolor="#ffffff",
        linewidth=0.35,
        zorder=5,
    )

    for contact in (x1, x2):
        ax.plot([contact, contact], [bottom - 0.08, top + 0.10], lw=0.85, ls="--", color=TEAL, zorder=6)
    label(ax, x1, 2.83, r"$\Sigma_{\mathrm{L}}$", color=TEAL)
    label(ax, x2, 2.83, r"$\Sigma_{\mathrm{R}}$", color=TEAL)
    label(ax, (x1 + x2) / 2, 2.93, r"QWZ sample  $m\sigma_z+V_{n,y}D$", fontsize=8.6)
    label(ax, (x0 + x1) / 2, 2.95, "Left lead", fontsize=8.2)
    label(ax, (x2 + x3) / 2, 2.95, "Right lead", fontsize=8.2)
    arrow(ax, (x0 + 0.30, 2.74), (x0 - 0.06, 2.74), GRAY)
    arrow(ax, (x3 - 0.30, 2.74), (x3 + 0.06, 2.74), GRAY)
    label(ax, x0 + 0.44, 2.74, r"$-\infty$", color=GRAY, fontsize=7.6)
    label(ax, x3 - 0.44, 2.74, r"$+\infty$", color=GRAY, fontsize=7.6)

    arrow(ax, (x1, 1.62), (x2, 1.62), style="<->", shrinkA=0, shrinkB=0)
    label(ax, (x1 + x2) / 2, 1.62, r"$L$ columns", bbox={"fc": "white", "ec": "none", "pad": 2.0})
    arrow(ax, (0.39, bottom), (0.39, top), style="<->", shrinkA=0, shrinkB=0)
    label(ax, 0.25, (top + bottom) / 2, r"$M$ rows", rotation=90)
    arrow(ax, (3.85, 1.43), (4.27, 1.43))
    arrow(ax, (3.85, 1.43), (3.85, 1.69))
    label(ax, 4.35, 1.43, r"$x$", fontsize=8)
    label(ax, 3.85, 1.74, r"$y$", fontsize=8)


def boundary_cases(ax):
    label(ax, 4.62, 3.27, "(b)  Transverse boundaries", ha="left", fontweight="bold", fontsize=9.4)
    for y, heading, periodic in ((2.65, "Open strip", False), (1.92, "Periodic cylinder", True)):
        label(ax, 4.72, y + 0.20, heading, ha="left")
        edges = [4.73, 5.14, 5.93, 6.34]
        low, high = y - 0.23, y + 0.05
        for left, right, color in zip(edges[:-1], edges[1:], (LEAD, BODY, LEAD)):
            ax.add_patch(Rectangle((left, low), right - left, high - low, facecolor=color, edgecolor=RULE, lw=0.45))
            center = (left + right) / 2
            ax.plot([center - 0.08, center - 0.08], [low, high], lw=0.45, color=RULE)
            if periodic:
                arrow(
                    ax, (center, high), (center, low), TEAL, style="-",
                    connectionstyle="arc3,rad=-0.58", shrinkA=0, shrinkB=0, lw=0.95,
                )
                ax.scatter([center, center], [low, high], color=TEAL, s=7, zorder=5, lw=0)
        label(ax, 6.40, high, r"$M-1$", ha="left", color=GRAY, fontsize=7.6)
        label(ax, 6.40, low, r"$0$", ha="left", color=GRAY, fontsize=7.6)
        if periodic:
            label(ax, 4.72, low - 0.17, "Wrap in sample and both leads", ha="left", color=GRAY, fontsize=7.3)


def workflow(ax):
    label(ax, 0.16, 1.13, "(c)  Conductance calculation", ha="left", fontweight="bold", fontsize=9.4)
    boxes = [
        ("Disorder sample", r"Draw $\{V_{n,y}\}$", "at fixed $D,W$"),
        ("Lead embedding", r"Compute $\Sigma_{\mathrm{L}},\Sigma_{\mathrm{R}}$", "at $E_F$"),
        ("Green function", r"Recurse for $G^r_{L-1,0}$", "Sparse fallback"),
        ("Caroli trace", r"$g=G/(e^2/h)$", "for this sample"),
        ("Statistics", r"$\langle g\rangle$, $\exp\langle\ln g\rangle$", r"Scan $W$, $M$, or $E_F$"),
    ]
    width, gap = 1.135, 0.185
    for index, (title, expression, detail) in enumerate(boxes):
        x = 0.16 + index * (width + gap)
        ax.add_patch(Rectangle((x, 0.15), width, 0.72, fc="#f5f8fa", ec=RULE, lw=0.68))
        center = x + width / 2
        label(ax, center, 0.70, title, fontweight="bold", fontsize=7.6)
        label(ax, center, 0.49, expression, fontsize=8.0)
        label(ax, center, 0.30, detail, color=GRAY, fontsize=7.4)
        if index + 1 < len(boxes):
            arrow(ax, (x + width + 0.018, 0.51), (x + width + gap - 0.018, 0.51), TEAL, shrinkA=0, shrinkB=0)


def main():
    fig_dir = Path(__file__).resolve().parents[2] / "figs" / "trackB"
    fig_dir.mkdir(parents=True, exist_ok=True)
    destination = fig_dir / "B-device-schematic"
    plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.fontset": "stix", "pdf.fonttype": 42})
    page = plt.figure(figsize=(6.8, 3.50), facecolor="white")
    ax = page.add_axes([0, 0, 1, 1], xlim=(0, 6.8), ylim=(0, 3.5), frameon=False)
    ax.set_axis_off()
    device(ax)
    boundary_cases(ax)
    workflow(ax)
    page.savefig(destination.with_suffix(".pdf"), metadata={"Title": "QWZ two-terminal device and conductance calculation"})
    page.savefig(destination.with_suffix(".png"), dpi=360)
    plt.close(page)


if __name__ == "__main__":
    main()
