"""Analysis of the collected Track C data (data/C/C_*.npz).

Every number of Track C quoted in the paper is computed by these functions: trackC/analyze.py
prints them and writes data/C/C_analysis.json, and the figure scripts call the same functions
with the same defaults, so a figure and the text cannot disagree.

Conventions used throughout
- errors of means are standard errors over disorder samples;
- every other uncertainty is a bootstrap over disorder samples (resampled with replacement,
  independently at every (W, L)), with the fixed seed SEED so that results are reproducible;
- "size slope" means d cbar / d ln L from a weighted straight-line fit over the available sizes.
"""
import glob
import os
import re

import numpy as np
from scipy import optimize, stats

from . import collecting, marker, spectral

SEED = 20261205
NU_QH = 2.59          # localisation-length exponent of the integer quantum Hall transition (Slevin & Ohtsuki 2009)
WC_PUBLISHED = (6.01, 0.02)   # m = -1, s0 disorder: arXiv:2606.03426


def find(data_dir, quantity, kind, m, EF=0.0, pbc=False):
    """Collected files of one family for all sizes: {L: (params, arrays)}, sorted by L."""
    suffix = "pbc" if pbc else ""
    pattern = os.path.join(data_dir, f"C_{quantity}_{kind}_m{m:g}_E{EF:g}_L*{suffix}.npz")
    out = {}
    for path in glob.glob(pattern):
        mt = re.search(r"_L(\d+)(pbc)?\.npz$", os.path.basename(path))
        if mt and bool(mt.group(2)) == pbc:
            out[int(mt.group(1))] = collecting.load(path)
    return dict(sorted(out.items()))


# ----------------------------------------------------------------------------- generic statistics

def weighted_line(x, y, s):
    """Slope of the weighted least-squares line through (x, y +- s) and its standard error."""
    x, y, s = (np.asarray(v, dtype=float) for v in (x, y, s))
    w = 1.0 / s ** 2
    xm = (w * x).sum() / w.sum()
    sxx = (w * (x - xm) ** 2).sum()
    return float((w * (x - xm) * y).sum() / sxx), float(1.0 / np.sqrt(sxx))


def bootstrap_means(values, B, rng):
    """(B, nW) means of resampled disorder samples; values is (nW, samples) with NaN for missing ones."""
    out = np.empty((B, values.shape[0]))
    for i, row in enumerate(values):
        v = row[np.isfinite(row)]
        out[:, i] = v[rng.integers(0, v.size, size=(B, v.size))].mean(axis=1) if v.size > 1 else v[0]
    return out


def _rng(tag):
    return np.random.default_rng([SEED, tag])


# ----------------------------------------------------------------------------- bulk marker

def marker_stats(arr):
    """Per-W statistics of the single-sample bulk marker: dict(W, n, mean, sem, median, sd)."""
    c = arr["cbar"]
    mean, sem = collecting.mean_sem(c)
    n = np.isfinite(c).sum(axis=1)
    sd = sem * np.sqrt(n)   # sample standard deviation (NaN where there is a single sample)
    return dict(W=arr["W"], n=n, mean=mean, sem=sem, median=np.nanmedian(c, axis=1), sd=sd)


def common_grid(fams, sizes=None):
    """W values present for every size, and for each size the indices of those values."""
    sizes = list(sizes or fams)
    W = fams[sizes[0]][1]["W"]
    for L in sizes[1:]:
        W = np.intersect1d(W, fams[L][1]["W"])
    index = {L: np.array([int(np.flatnonzero(fams[L][1]["W"] == w)[0]) for w in W]) for L in sizes}
    return W, index


def size_slopes(fams, sizes=None):
    """d cbar / d ln L at every W of the common grid: array of rows (W, slope, error). NaN where a size has one sample."""
    sizes = list(sizes or fams)
    W, index = common_grid(fams, sizes)
    st = {L: marker_stats(fams[L][1]) for L in sizes}
    x = np.log(np.array(sizes, dtype=float))
    rows = []
    for j, w in enumerate(W):
        y = [st[L]["mean"][index[L][j]] for L in sizes]
        s = [st[L]["sem"][index[L][j]] for L in sizes]
        rows.append((w,) + (weighted_line(x, y, s) if np.isfinite(s).all() else (np.nan, np.nan)))
    return np.array(rows)


def slope_zero(fams, wlo, whi, sizes=None, B=4000, tag=1):
    """Scale-invariant point: W inside [wlo, whi] where the size slope changes sign (linear interpolation
    between neighbouring grid points). Returns dict(W, lo, hi, median, unique): lo..hi is the central 68 % of
    the bootstrap, `unique` the fraction of resamples with exactly one sign change. The grid spacing limits
    the accuracy of the interpolation; the bracketing grid points are returned as `bracket`."""
    sizes = list(sizes or fams)
    W, index = common_grid(fams, sizes)
    keep = np.flatnonzero((W >= wlo - 1e-9) & (W <= whi + 1e-9))
    st = {L: marker_stats(fams[L][1]) for L in sizes}
    x = np.log(np.array(sizes, dtype=float))
    sems = np.array([[st[L]["sem"][index[L][j]] for L in sizes] for j in keep])
    w = 1.0 / sems ** 2
    xm = (w * x).sum(axis=1, keepdims=True) / w.sum(axis=1, keepdims=True)
    sxx = (w * (x - xm) ** 2).sum(axis=1)

    def zero(means):  # means: (len(keep), n_sizes)
        sl = (w * (x - xm) * means).sum(axis=1) / sxx
        idx = np.flatnonzero(np.sign(sl[:-1]) * np.sign(sl[1:]) < 0)
        if idx.size != 1:
            return np.nan, None
        i = idx[0]
        return W[keep][i] - sl[i] * (W[keep][i + 1] - W[keep][i]) / (sl[i + 1] - sl[i]), (W[keep][i], W[keep][i + 1])

    best, bracket = zero(np.array([[st[L]["mean"][index[L][j]] for L in sizes] for j in keep]))
    rng = _rng(tag)
    boots = {L: bootstrap_means(fams[L][1]["cbar"][index[L][keep]], B, rng) for L in sizes}
    zs = np.array([zero(np.stack([boots[L][k] for L in sizes], axis=1))[0] for k in range(B)])
    good = zs[np.isfinite(zs)]
    lo, med, hi = np.percentile(good, [16, 50, 84]) if good.size else (np.nan,) * 3
    return dict(W=float(best), lo=float(lo), hi=float(hi), median=float(med), unique=float(good.size / B),
                bracket=None if bracket is None else [float(b) for b in bracket], window=[wlo, whi], sizes=sizes, B=B)


def _scaling_chi2(wc, nu, W, L, y, s, order):
    x = (W - wc) * L ** (1.0 / nu)
    A = np.vander(x, order + 1, increasing=True) / s[:, None]
    coef, *_ = np.linalg.lstsq(A, y / s, rcond=None)
    r = A @ coef - y / s
    return float(r @ r), coef


def _scaling_fit(W, L, y, s, order, nu, grid):
    f = lambda wc: _scaling_chi2(wc, nu, W, L, y, s, order)[0]
    g = np.array([f(w) for w in grid])
    i = int(np.argmin(g))
    r = optimize.minimize_scalar(f, bounds=(grid[max(i - 1, 0)], grid[min(i + 1, grid.size - 1)]), method="bounded",
                                 options=dict(xatol=1e-5))
    return float(r.x), float(r.fun)


def scaling_fit(fams, wlo, whi, order=3, nu=NU_QH, sizes=None, B=2000, tag=2, grid=None):
    """One-parameter scaling fit  cbar(W, L) = F[(W - W_c) L^(1/nu)],  F a polynomial of the given order,
    nu fixed, weights 1/SEM^2, over the points with wlo <= W <= whi.

    Returns dict(wc, sd, lo, hi, chi2, dof, p, F0, coef, n, ...): sd and lo..hi (central 68 %) from the bootstrap,
    F0 = F(0) the scale-invariant value of the marker, coef the polynomial coefficients (increasing powers),
    edge = fraction of resamples whose minimum sits on the border of the search grid.
    B = 0 gives the fit and its chi2 alone (sd, lo, hi and edge are then NaN)."""
    sizes = list(sizes or fams)
    grid = np.linspace(wlo, whi, 41) if grid is None else np.asarray(grid, dtype=float)
    st = {L: marker_stats(fams[L][1]) for L in sizes}
    keep = {L: np.flatnonzero((st[L]["W"] >= wlo - 1e-9) & (st[L]["W"] <= whi + 1e-9)) for L in sizes}
    W = np.concatenate([st[L]["W"][keep[L]] for L in sizes])
    Ls = np.concatenate([np.full(keep[L].size, float(L)) for L in sizes])
    y = np.concatenate([st[L]["mean"][keep[L]] for L in sizes])
    s = np.concatenate([st[L]["sem"][keep[L]] for L in sizes])
    wc, chi2 = _scaling_fit(W, Ls, y, s, order, nu, grid)
    coef = _scaling_chi2(wc, nu, W, Ls, y, s, order)[1]
    rng = _rng(tag)
    boots = {L: bootstrap_means(fams[L][1]["cbar"][keep[L]], B, rng) for L in sizes}
    wcs = np.array([_scaling_fit(W, Ls, np.concatenate([boots[L][k] for L in sizes]), s, order, nu, grid)[0]
                    for k in range(B)])
    dof = y.size - (order + 1) - 1
    if B > 1:
        sd, lo, hi = float(wcs.std(ddof=1)), float(np.percentile(wcs, 16)), float(np.percentile(wcs, 84))
        edge = float(np.mean((wcs <= grid[1]) | (wcs >= grid[-2])))
    else:
        sd = lo = hi = edge = float("nan")
    return dict(wc=wc, sd=sd, lo=lo, hi=hi,
                chi2=chi2, dof=int(dof), p=float(stats.chi2.sf(chi2, dof)), F0=float(coef[0]),
                coef=[float(c) for c in coef], n=int(y.size), nu=float(nu), order=int(order), window=[wlo, whi],
                sizes=sizes, B=B, edge=edge)


def benchmark_fit(data_dir, **kw):
    """The scaling fit of the literature benchmark (m = -1, s0) with the settings used in the paper."""
    fams = find(data_dir, "marker", "s0", -1.0)
    args = dict(wlo=5.0, whi=7.0, order=3, nu=NU_QH, B=2000, tag=10, grid=np.linspace(5.4, 7.0, 41))
    args.update(kw)
    return scaling_fit(fams, **args)


def bulk_region_dependence(arr, L, i_w, margins):
    """Mean and standard error of the block average when `margin` boundary rings are left out (default block: L/4)."""
    out = []
    for a in margins:
        v = marker.bulk_average_from_rings(arr["ring"][i_w], L, a)
        v = v[np.isfinite(v)]
        out.append((int(a), int(L - 2 * a), float(v.mean()), float(v.std(ddof=1) / np.sqrt(v.size)) if v.size > 1 else np.nan))
    return out


def born_integral(m, nk=2048):
    """I(m) = Brillouin-zone average of d_z / |d|^2, d = (sin kx, sin ky, m + cos kx + cos ky); midpoint rule.
    First-order Born mass: mbar = m - s_D (W^2 / 12) I(m), s_D = +1 for s0, sz and -1 for sx, sy."""
    k = (np.arange(nk) + 0.5) * 2.0 * np.pi / nk
    kx, ky = np.meshgrid(k, k, indexing="ij")
    dz = m + np.cos(kx) + np.cos(ky)
    return float((dz / (np.sin(kx) ** 2 + np.sin(ky) ** 2 + dz ** 2)).mean())


# ----------------------------------------------------------------------------- spectra near E_F

def ratio_stats(evals, symmetric):
    """<r> per W with its standard error over samples (ratios are averaged within a sample first)."""
    mean, sem = [], []
    for per_w in evals:
        r = np.array([spectral.gap_ratios(e, symmetric=symmetric).mean() for e in per_w if np.isfinite(e).all()])
        mean.append(r.mean() if r.size else np.nan)
        sem.append(r.std(ddof=1) / np.sqrt(r.size) if r.size > 1 else np.nan)
    return np.array(mean), np.array(sem)


def energy_reach(evals):
    """Largest |E - E_F| that every sample reaches with its stored levels (per W)."""
    return np.abs(evals).max(axis=2).min(axis=1)


def lowest_level(evals):
    """Mean over samples of the smallest |E - E_F| among the stored levels (per W)."""
    return np.abs(evals).min(axis=2).mean(axis=1)


def ipr_exponent(fams, i_w, sizes=None, B=400, tag=3, e0=None):
    """Effective exponent D2 of the typical IPR, exp<ln IPR> ~ L^-D2, from states inside an energy window common
    to all sizes: |E - E_F| < e0, e0 = the reach of the size that reaches least (the largest one).
    Passing e0 fixes the window instead, e.g. to compare two neighbouring sizes inside the window of all sizes.
    Returns dict(D2, err, e0, states, typ): err is the bootstrap standard deviation, typ the typical IPR per size."""
    sizes = list(sizes or fams)
    data = {L: (np.abs(fams[L][1]["evals"][i_w]), fams[L][1]["ipr"][i_w]) for L in sizes}
    if e0 is None:
        e0 = min(float(ev.max(axis=1).min()) for ev, _ in data.values())
    x = np.log(np.array(sizes, dtype=float))

    def estimate(idx=None):
        y, cnt = [], []
        for L in sizes:
            ev, ip = data[L]
            if idx is not None:
                ev, ip = ev[idx[L]], ip[idx[L]]
            sel = ev < e0
            y.append(np.log(ip[sel]).mean())
            cnt.append(int(sel.sum()))
        return -float(np.polyfit(x, np.array(y), 1)[0]), y, cnt

    d2, y, cnt = estimate()
    rng = _rng(tag)
    ns = {L: data[L][0].shape[0] for L in sizes}
    boots = [estimate({L: rng.integers(0, ns[L], ns[L]) for L in sizes})[0] for _ in range(B)]
    return dict(D2=d2, err=float(np.std(boots, ddof=1)), e0=e0, states=cnt, typ=[float(np.exp(v)) for v in y])


def ipr_exponent_table(fams, kind):
    """ipr_exponent at every W of a family, with the bootstrap streams used throughout (one per W and disorder type).
    Returns a list of dicts in the order of the W grid."""
    sizes = list(fams)
    W = fams[sizes[0]][1]["W"]
    return [dict(W=float(w), **ipr_exponent(fams, i, tag=100 + i + 50 * (kind == "sz"))) for i, w in enumerate(W)]


def dos_fixed_bins(evals, n_states, edges):
    """Density of states per state on fixed bins of |E - E_F| (both signs of E - E_F pooled).

    evals: (samples, k) levels closest to E_F. Bins beyond the reach of the sample that reaches least are NaN,
    so that keeping k levels per sample does not bias the histogram. The error is the standard error over samples.
    Returns (rho, err, reach)."""
    x = np.abs(np.asarray(evals, dtype=float))
    reach = float(x.max(axis=1).min())
    counts = np.array([np.histogram(row, bins=edges)[0] for row in x], dtype=float)
    width = 2.0 * np.diff(edges)
    rho = counts.mean(axis=0) / (n_states * width)
    err = counts.std(axis=0, ddof=1) / np.sqrt(x.shape[0]) / (n_states * width)
    beyond = edges[1:] > reach
    rho[beyond], err[beyond] = np.nan, np.nan
    return rho, err, reach


def level_spacing(rho, n_states):
    """Mean level spacing 1 / (N rho) from the density in the three highest filled bins."""
    top = rho[np.isfinite(rho)][-3:]
    return float(1.0 / (n_states * top.mean()))


DOS_EDGES = np.geomspace(1e-5, 10 ** -1.25, 16)   # 4 bins per decade of |E - E_F|


def dos_curves(fams, w, edges=DOS_EDGES):
    """rho(|E|) of every size at disorder strength w: {L: dict(E, rho, err, reach, delta, bulk)}.
    `bulk` marks the bins above the mean level spacing delta of that size; below it a bin holds
    the statistics of the one or two lowest levels of a finite sample rather than the bulk density."""
    cent = np.sqrt(edges[:-1] * edges[1:])
    out = {}
    for L, (params, arr) in fams.items():
        i = int(np.flatnonzero(arr["W"] == w)[0])
        rho, err, reach = dos_fixed_bins(arr["evals"][i], 2 * L * L, edges)
        delta = level_spacing(rho, 2 * L * L)
        out[L] = dict(E=cent, rho=rho, err=err, reach=reach, delta=delta, bulk=np.isfinite(rho) & (cent > delta))
    return out


def dos_log_fit(curves):
    """Weighted straight line rho = a + b ln|E| through the bulk bins of all sizes (bins with no level left out).
    Returns dict(slope, err, intercept, E_lo, E_hi, bins, rho_lo, rho_hi)."""
    x, y, s = [], [], []
    for c in curves.values():
        ok = c["bulk"] & (c["rho"] > 0)
        x.append(np.log(c["E"][ok])); y.append(c["rho"][ok]); s.append(c["err"][ok])
    x, y, s = (np.concatenate(v) for v in (x, y, s))
    slope, err = weighted_line(x, y, s)
    w = 1.0 / s ** 2
    intercept = float((w * (y - slope * x)).sum() / w.sum())
    return dict(slope=slope, err=err, intercept=intercept, E_lo=float(np.exp(x.min())), E_hi=float(np.exp(x.max())),
                bins=int(x.size), rho_lo=float(y[np.argmin(x)]), rho_hi=float(y[np.argmax(x)]))
