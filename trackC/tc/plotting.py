"""Shared pieces of the Track C figure scripts (figs/C/*.py).

Colours and markers follow CONVENTIONS.md section 6: they are bound to the disorder type.
Sample sizes L are told apart by shade (light = small, full colour = largest).
"""
import os

import matplotlib
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np

from . import analysis, collecting

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA_C = os.path.join(REPO, "data", "C")
COLUMN = 3.375  # single-column width of Physical Review B, inches

COLORS = {"s0": "#2a78d6", "sz": "#eb6834", "sx": "#1baf7a", "sy": "#eda100"}
MARKERS = {"s0": "o", "sz": "s", "sx": "^", "sy": "v"}
HOLLOW = {"sy"}
LABELS = {"s0": r"$\sigma_0$", "sz": r"$\sigma_z$", "sx": r"$\sigma_x$", "sy": r"$\sigma_y$"}
GREY = "#6b6b6b"


#: copy of common/paper.mplstyle, used only when that file is absent (package unpacked outside the repo)
FALLBACK_STYLE = {
    "figure.figsize": (3.375, 2.6), "figure.dpi": 150,
    "font.family": "STIXGeneral", "mathtext.fontset": "stix",
    "axes.linewidth": 0.6, "lines.linewidth": 1.2, "lines.markersize": 4, "lines.markeredgewidth": 0.8,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.top": True, "ytick.right": True,
}


def use_style():
    """Team style (common/paper.mplstyle) plus the few settings these figures rely on.

    Starts from matplotlib's built-in defaults, so that a figure does not depend on a personal matplotlibrc
    or on settings left behind by other code in the same session."""
    plt.rcdefaults()
    style = os.path.join(REPO, "common", "paper.mplstyle")
    if os.path.exists(style):
        plt.style.use(style)
    else:
        plt.rcParams.update(FALLBACK_STYLE)
    plt.rcParams.update({
        "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
        "legend.frameon": False, "legend.handlelength": 1.6, "legend.borderaxespad": 0.3,
        "axes.spines.top": True, "axes.spines.right": True,
        "axes.titlelocation": "left", "axes.titleweight": "normal",
        "savefig.dpi": 400, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def shade(color, t):
    """Mix a colour with white: t = 0 keeps it, t = 1 gives white."""
    rgb = np.array(mcolors.to_rgb(color))
    return tuple(rgb + (1.0 - rgb) * t)


def size_shades(kind, sizes, lightest=0.55):
    """One shade per size, light for the smallest and the full colour for the largest."""
    sizes = sorted(sizes)
    if len(sizes) == 1:
        return {sizes[0]: COLORS[kind]}
    ts = np.linspace(lightest, 0.0, len(sizes))
    return {L: shade(COLORS[kind], t) for L, t in zip(sizes, ts)}


def find(data_dir, quantity, kind, m, EF=0.0, pbc=False):
    """Collected files of one family for all sizes: {L: (params, arrays)}."""
    return analysis.find(data_dir, quantity, kind, m, EF=EF, pbc=pbc)


def samples_note(families):
    """'50 samples per point' (or a range) from the nsamp arrays, ignoring the clean point W = 0."""
    counts = []
    for params, arr in families:
        counts.extend(int(n) for n, w in zip(arr["nsamp"], arr["W"]) if w > 0)
    if not counts:
        return ""
    lo, hi = min(counts), max(counts)
    return f"{lo} samples per point" if lo == hi else f"{lo}–{hi} samples per point"


def errorbar(ax, x, y, yerr, kind, color=None, label=None, **kw):
    color = color or COLORS[kind]
    yerr = np.where(np.isfinite(yerr), yerr, 0.0)
    style = dict(color=color, marker=MARKERS[kind], markersize=3.2, linewidth=0.9, elinewidth=0.6,
                 capsize=0, markeredgecolor=color, markeredgewidth=0.6,
                 markerfacecolor="white" if kind in HOLLOW else color, label=label)
    style.update(kw)
    return ax.errorbar(x, y, yerr=yerr, **style)


def value_err(value, err):
    """'-0.998(2)': the value with one significant digit of its error in parentheses."""
    if not np.isfinite(err) or err <= 0:
        return f"{value:.3f}"
    digits = max(0, int(np.ceil(-np.log10(err))))
    e = int(round(err * 10 ** digits))
    if e == 10:  # 0.096 would print as (10): keep one digit
        digits, e = max(digits - 1, 0), 1
    return f"{value:.{digits}f}({e})"


def panel_label(ax, text, loc="upper left"):
    """'(a) ...' inside the frame, the usual Physical Review placement."""
    x, ha = (0.035, "left") if "left" in loc else (0.965, "right")
    y, va = (0.95, "top") if "upper" in loc else (0.05, "bottom")
    ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontsize=plt.rcParams["font.size"])


def save(fig, out):
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    fig.savefig(out)
    print("wrote", collecting.rel(out))


def standard_args(doc, default_name):
    """--data / --out handling shared by the figure scripts. Returns (data_dir, out_path)."""
    import argparse
    ap = argparse.ArgumentParser(description=doc)
    ap.add_argument("--data", default=DATA_C, help="directory with the collected npz files (default: data/C)")
    ap.add_argument("--out", default=None, help="output file (default: next to the script, PDF)")
    args = ap.parse_args()
    out = args.out or os.path.join(REPO, "figs", "C", default_name + ".pdf")
    return args.data, out


matplotlib.rcParams["figure.max_open_warning"] = 0
