"""Simulate real-world experimental counterparts: Stutzer (Nature 2018) PTAI & Yang (2023) QWZ PCB."""

from __future__ import annotations

import cmath
from concurrent.futures import ProcessPoolExecutor
import json
import math
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eig, eigvals, solve
from scipy.special import jv

from .plot_results import FIG_DIR
from .run_sweeps import DATA_DIR
from .strip_transport import StripTransport, random_field

S3 = math.sqrt(3.0)
C0 = 1.8                # cm^-1 (Stutzer et al., Nature 560, 461 (2018))
OMEGA = 2.0 * math.pi   # cm^-1 (Z = 1 cm)
A0 = 1.26               # k * R * Omega * a
M_CRIT = 1.58535        # cm^-1 (exact clean k_z=0 gap closing)
BONDS = ((0.0, 1.0), (-S3 / 2.0, -0.5), (S3 / 2.0, -0.5))
BOND_ANGLES = tuple(math.atan2(ey, ex) for ex, ey in BONDS)


def sambe_iz_integral(m_delta: float, nk: int = 32, nmax: int = 3) -> float:
    """Exact Hermitian Sambe-space Born integral I_Sambe(m_delta) in cm."""
    dim = 2 * (2 * nmax + 1)
    c0a = 2 * nmax
    c0b = c0a + 1
    b1 = (2.0 * math.pi / S3, 2.0 * math.pi / 3.0)
    b2 = (-2.0 * math.pi / S3, 2.0 * math.pi / 3.0)
    p_mat = np.arange(-nmax, nmax + 1)[:, None] - np.arange(-nmax, nmax + 1)[None, :]
    bessel_mat = jv(p_mat, A0)
    minus_i_p = (-1j) ** p_mat
    diag_n = np.arange(-nmax, nmax + 1) * OMEGA
    rhs = np.zeros((dim, 2), dtype=complex)
    rhs[c0a, 0] = 1.0
    rhs[c0b, 1] = 1.0

    acc = 0.0
    for i in range(nk):
        for j in range(nk):
            u = (i + 0.5) / nk
            v = (j + 0.5) / nk
            kx = u * b1[0] + v * b2[0]
            ky = u * b1[1] + v * b2[1]
            hab_sum = np.zeros_like(p_mat, dtype=complex)
            for (ex, ey), th in zip(BONDS, BOND_ANGLES):
                hab_sum += cmath.exp(1j * (kx * ex + ky * ey)) * np.exp(-1j * p_mat * th)
            hab = C0 * minus_i_p * bessel_mat * hab_sum
            h_sambe = np.zeros((dim, dim), dtype=complex)
            h_sambe[0::2, 0::2] = np.diag(diag_n + m_delta)
            h_sambe[1::2, 1::2] = np.diag(diag_n - m_delta)
            h_sambe[0::2, 1::2] = hab
            h_sambe[1::2, 0::2] = hab.conj().T
            sol = np.linalg.solve(1e-6j * np.eye(dim) - h_sambe, rhs)
            acc += -0.5 * (sol[c0a, 0].real - sol[c0b, 1].real)
    return acc / (nk * nk)


def build_honeycomb_cylinder(n_chains: int = 8, ny: int = 36):
    ly = ny * S3
    coords, sublat = [], []
    for col in range(n_chains):
        y_off = 0.5 * (col % 2) * S3
        for m in range(ny):
            coords.append((1.5 * col, m * S3 + y_off))
            sublat.append(+1.0)
            coords.append((1.5 * col + 0.5, (m + 0.5) * S3 + y_off))
            sublat.append(-1.0)
    coords_arr = np.array(coords)
    sublat_arr = np.array(sublat)
    src, dst, rx, ry = [], [], [], []
    for i in range(len(coords_arr)):
        for j in range(i + 1, len(coords_arr)):
            dx = coords_arr[j, 0] - coords_arr[i, 0]
            dy = coords_arr[j, 1] - coords_arr[i, 1]
            dy -= ly * round(dy / ly)
            if abs(math.hypot(dx, dy) - 1.0) < 1e-5:
                src.extend([i, j])
                dst.extend([j, i])
                rx.extend([dx, -dx])
                ry.extend([dy, -dy])
    return coords_arr, sublat_arr, ly, np.array(src), np.array(dst), np.array(rx), np.array(ry)


_HC_GEOM = build_honeycomb_cylinder()


def run_photonic_sample(
    m_delta: float, w: float, mode: str, seed_int: int, n_per: int = 22,
) -> tuple[float, float]:
    coords, sublat, ly, src, dst, rx, ry = _HC_GEOM
    n_sites = len(coords)
    n_cells = n_sites // 2
    r0 = 2 * 6
    dy0 = (coords[:, 1] - coords[r0, 1]) % ly
    chiral_mask = (coords[:, 0] <= 2.0) & (dy0 >= 3.0 * S3) & (dy0 <= 22.0 * S3)
    anti_mask = (coords[:, 0] <= 2.0) & (dy0 >= ly - 18.0 * S3) & (dy0 <= ly - 3.0 * S3)

    n_sub, dz = 36, 1.0 / 36.0
    hop_ph = [
        [
            np.exp(-1j * (A0 * math.cos(OMEGA * zz) * rx - A0 * math.sin(OMEGA * zz) * ry))
            for zz in (s * dz, (s + 0.5) * dz, (s + 1.0) * dz)
        ]
        for s in range(n_sub)
    ]

    rng = np.random.default_rng(seed_int)
    onsite = m_delta * sublat.copy()
    cb = np.full(len(src), C0)
    if w > 0.0:
        if mode == "AB":
            onsite += w * rng.uniform(-0.5, 0.5, n_sites)
        elif mode == "sigma_z":
            rv = rng.uniform(-0.5, 0.5, n_cells)
            onsite[0::2] += w * rv
            onsite[1::2] -= w * rv
        elif mode == "sigma_0":
            rv = rng.uniform(-0.5, 0.5, n_cells)
            onsite[0::2] += w * rv
            onsite[1::2] += w * rv
        elif mode == "bond":
            vals = np.maximum(0.0, C0 + w * rng.uniform(-0.5, 0.5, len(src) // 2))
            cb[0::2] = vals
            cb[1::2] = vals

    psi = np.zeros(n_sites, dtype=np.complex128)
    psi[r0] = 1.0 / math.sqrt(2.0)
    psi[r0 + 1] = 1.0 / math.sqrt(2.0)
    snaps = np.empty((n_per, n_sites), dtype=np.complex128)
    for n in range(n_per):
        for p0, ph, p1 in hop_ph:
            o1 = onsite * psi
            np.add.at(o1, src, (cb * p0) * psi[dst])
            k1 = -1j * o1
            y2 = psi + 0.5 * dz * k1
            o2 = onsite * y2
            np.add.at(o2, src, (cb * ph) * y2[dst])
            k2 = -1j * o2
            y3 = psi + 0.5 * dz * k2
            o3 = onsite * y3
            np.add.at(o3, src, (cb * ph) * y3[dst])
            k3 = -1j * o3
            y4 = psi + dz * k3
            o4 = onsite * y4
            np.add.at(o4, src, (cb * p1) * y4[dst])
            k4 = -1j * o4
            psi = psi + (dz / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        snaps[n] = psi

    ns = np.arange(1, n_per + 1, dtype=np.float64)
    win = 0.5 * (1.0 - np.cos(2.0 * math.pi * ns / (n_per + 1)))
    win /= np.sum(win)
    g_vec = np.sum(win[:, None] * snaps, axis=0)
    g2 = np.abs(g_vec) ** 2
    return float(np.sum(g2[chiral_mask])), float(np.sum(g2[anti_mask]))


def _build_torus_steps(n1: int = 12, n2: int = 12, nt: int = 28):
    sublat, u1, u2 = [], [], []
    for i1 in range(n1):
        for i2 in range(n2):
            sublat.extend([1.0, -1.0])
            u1.extend([i1 / n1, i1 / n1])
            u2.extend([i2 / n2, (i2 + 1.0 / 3.0) / n2])
    sublat_arr = np.array(sublat)
    exp_u1 = np.exp(2j * math.pi * np.array(u1))
    exp_u2 = np.exp(2j * math.pi * np.array(u2))
    n_tot = len(sublat_arr)
    bonds_d = [((0, 0), (0.0, 1.0)), ((0, -1), (-0.5 * S3, -0.5)), ((1, -1), (0.5 * S3, -0.5))]
    dz = 1.0 / nt
    h_steps = []
    for s in range(nt):
        z = (s + 0.5) * dz
        ax_f, ay_f = A0 * math.cos(OMEGA * z), -A0 * math.sin(OMEGA * z)
        h = np.zeros((n_tot, n_tot), dtype=complex)
        for i1 in range(n1):
            for i2 in range(n2):
                ia = 2 * (i1 * n2 + i2)
                for (d1, d2), (ex, ey) in bonds_d:
                    jb = 2 * (((i1 + d1) % n1) * n2 + ((i2 + d2) % n2)) + 1
                    ph = C0 * cmath.exp(-1j * (ax_f * ex + ay_f * ey))
                    h[ia, jb] = ph
                    h[jb, ia] = ph.conjugate()
        h_steps.append(h)
    return sublat_arr, exp_u1, exp_u2, dz, h_steps


_TORUS_CACHE = None


def _worker_bott_one(args: tuple) -> np.ndarray:
    global _TORUS_CACHE
    if _TORUS_CACHE is None:
        _TORUS_CACHE = _build_torus_steps(12, 12, 28)
    sublat_arr, exp_u1, exp_u2, dz, h_steps = _TORUS_CACHE
    mode, m_delta, w, eps_tuple, seed_int = args
    n_tot = len(sublat_arr)
    rng = np.random.default_rng(seed_int)
    ons = m_delta * sublat_arr.copy()
    if mode == "AB":
        ons += w * rng.uniform(-0.5, 0.5, n_tot)
    elif mode == "A_only":
        ons[0::2] += w * rng.uniform(-0.5, 0.5, n_tot // 2)
    elif mode == "B_only":
        ons[1::2] += w * rng.uniform(-0.5, 0.5, n_tot // 2)

    u_mat = np.eye(n_tot, dtype=complex)
    eye = np.eye(n_tot, dtype=complex)
    for h in h_steps:
        hs = h + np.diag(ons)
        u_mat = solve(eye + 0.5j * dz * hs, (eye - 0.5j * dz * hs) @ u_mat, check_finite=False)
    vals, vecs = eig(u_mat)
    eps_n = -np.angle(vals)
    res = np.empty(len(eps_tuple))
    for idx, e0 in enumerate(eps_tuple):
        sel = (eps_n >= e0) & (eps_n <= math.pi)
        q_orth, _ = np.linalg.qr(vecs[:, sel])
        u1_m = q_orth.conj().T @ (exp_u1[:, None] * q_orth)
        u2_m = q_orth.conj().T @ (exp_u2[:, None] * q_orth)
        cb = float(np.sum(np.angle(eigvals(u1_m @ u2_m @ u1_m.conj().T @ u2_m.conj().T))) / (2.0 * math.pi))
        res[idx] = 1.0 - abs(round(cb))
    return res


def _worker_w_scan(args: tuple) -> dict:
    mode, w, count = args
    chiral_vals, anti_vals = [], []
    for r in range(count):
        c_v, a_v = run_photonic_sample(1.65, w, mode, 10000 + 1000 * round(w * 10) + r)
        chiral_vals.append(c_v)
        anti_vals.append(a_v)
    arr_c = np.array(chiral_vals)
    arr_a = np.array(anti_vals)
    return dict(
        mode=mode, w=w,
        chiral_mean=float(arr_c.mean()),
        chiral_sem=float(arr_c.std(ddof=1) / math.sqrt(count)) if count > 1 else 0.0,
        anti_mean=float(arr_a.mean()),
    )


def circuit_q_factor_scan() -> list[dict]:
    """Map active QWZ circuit inductor Q_eff <-> RGF broadening eta_eff = 1/(2 Q_eff)."""
    q_list = [30, 60, 150, 500, 2000, 10000, 50000]
    rows = []
    for q_eff in q_list:
        eta_eff = 1.0 / (2.0 * q_eff)
        # 1) 16 x 16 square QWZ PCB (modular active board, W=4.2, sigma_0 TAI edge plateau)
        st_tai = StripTransport(16, 2.2, 0.0, periodic_y=False, sample_eta=eta_eff)
        g_tai = [st_tai.conductance(random_field(16, 16, 4.2, "sigma0", r), "sigma0") for r in range(80)]
        # 2) Class-D zero-mode bulk cylinder (30 x 90, W=8.5, sigma_z)
        st_cd = StripTransport(30, 2.2, 0.0, periodic_y=True, sample_eta=eta_eff)
        lg_cd = [st_cd.log_conductance(random_field(90, 30, 8.5, "sigmaz", r), "sigmaz") for r in range(80)]
        arr_tai = np.array(g_tai)
        arr_lg = np.array(lg_cd)
        rows.append(dict(
            q_eff=q_eff,
            eta_eff=eta_eff,
            tai_mean=float(arr_tai.mean()),
            tai_sem=float(arr_tai.std(ddof=1) / math.sqrt(80)),
            classd_gtyp=float(math.exp(arr_lg.mean())),
            classd_lsem=float(arr_lg.std(ddof=1) / math.sqrt(80)),
        ))
    return rows


def main() -> None:
    # Panel (a): Exact Hermitian Sambe-Born phase boundary
    m_vals = np.linspace(M_CRIT, 1.71, 14)
    wc_ab = [0.0]
    for m in m_vals[1:]:
        iz = sambe_iz_integral(float(m), nk=32, nmax=3)
        wc_ab.append(math.sqrt(12.0 * (float(m) - M_CRIT) / iz))
    wc_a_only = [math.sqrt(2.0) * w for w in wc_ab]
    stutzer_fig4g_bott = [
        (1.585, 0.00), (1.600, 0.48), (1.620, 0.75), (1.650, 1.15), (1.700, 1.55),
    ]

    # Panel (b) & Panel (c): parallel execution
    w_list = [0.0, 0.8, 1.4, 2.0, 2.6, 3.2]
    modes_b = ["AB", "sigma_z", "sigma_0", "bond"]
    tasks_b = [(md, w, 1 if w == 0.0 else 60) for md in modes_b for w in w_list]

    eps_grid = tuple(np.round(np.linspace(-0.15, 0.19, 18), 3))
    n_bott = 40
    bott_configs = [("AB", 1.61, 1.65), ("A_only", 1.61, 2.35), ("B_only", 1.61, 2.35)]
    tasks_c = [
        (md, m0, w0, eps_grid, 8000 + 100 * idx + r)
        for idx, (md, m0, w0) in enumerate(bott_configs)
        for r in range(n_bott)
    ]

    with ProcessPoolExecutor(max_workers=8) as pool:
        res_b = list(pool.map(_worker_w_scan, tasks_b))
        raw_c = list(pool.map(_worker_bott_one, tasks_c))

    res_c = {}
    for idx, (md, _, _) in enumerate(bott_configs):
        mat = np.array(raw_c[idx * n_bott:(idx + 1) * n_bott])
        means = mat.mean(axis=0)
        sems = mat.std(axis=0, ddof=1) / math.sqrt(n_bott)
        res_c[md] = [
            dict(eps=float(e), mean=float(mn), sem=float(se))
            for e, mn, se in zip(eps_grid, means, sems)
        ]

    # Panel (d): Active QWZ circuit Q_eff scan
    res_d = circuit_q_factor_scan()

    out = dict(
        sambe_born=dict(
            m_delta=m_vals.tolist(), wc_AB=wc_ab, wc_A_only=wc_a_only,
            stutzer_fig4g_bott=stutzer_fig4g_bott,
        ),
        photonic_w_scan=res_b,
        photonic_bott_eps_scan=res_c,
        circuit_q_scan=res_d,
    )
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    with open(DATA_DIR / "B_photonic_counterpart.json", "w", encoding="utf-8") as fp:
        json.dump(out, fp, indent=2)

    # Plot 2x2 figure
    plt.style.use(Path(__file__).with_name("t04_transport.mplstyle"))
    fig, axes = plt.subplots(2, 2, figsize=(9.2, 6.1), layout="constrained")

    # (a) Sambe-Born vs Stutzer Fig. 4g
    ax = axes[0, 0]
    ax.plot(m_vals, wc_ab, "-", color="#1f6fb2", lw=1.5,
            label=r"First-order Sambe-Born ($s_{\mathrm{eff}}=+1$)")
    ax.plot(m_vals, wc_a_only, "--", color="#1c7c54", lw=1.25,
            label=r"Sublattice $A$-only ($s=+\frac{1}{2}$)")
    bx = [p[0] for p in stutzer_fig4g_bott]
    by = [p[1] for p in stutzer_fig4g_bott]
    ax.plot(bx, by, "o", color="#b22222", ms=5.0,
            label="Stützer 2018 Fig. 4g ($C_B=0.5$)")
    ax.set_title(r"(a) Photonic PTAI boundary ($\lambda=633\,$nm)", loc="left", fontsize=9.5)
    ax.set_xlabel(r"Clean detuning $m_\delta\ (\mathrm{cm}^{-1})$")
    ax.set_ylabel(r"Critical disorder $w_c\ (\mathrm{cm}^{-1})$")
    ax.legend(loc="upper left", fontsize=6.7)

    # (b) Matrix-disorder contrast in helical waveguides
    ax = axes[0, 1]
    styles_b = [
        ("AB", "#1f6fb2", "o-", r"Uncorr. $A,B$ (Stützer exp., $s_{\mathrm{eff}}=+1$)"),
        ("sigma_0", "#2a9d8f", "^--", r"Dimer scalar $\sigma_0$ ($s=+1$)"),
        ("sigma_z", "#c95b16", "s-.", r"Staggered mass $\sigma_z$ ($s=+1$)"),
        ("bond", "#6c4f9e", "d:", r"Coupling jitter $\sigma_{x,y}$ ($s=-1$, no PTAI)"),
    ]
    for md, col, fmt, lbl in styles_b:
        sub = [r for r in res_b if r["mode"] == md]
        ws = [r["w"] for r in sub]
        ys = [1e3 * r["chiral_mean"] for r in sub]
        es = [1e3 * r["chiral_sem"] for r in sub]
        ax.errorbar(ws, ys, yerr=es, fmt=fmt, color=col, ms=4.0, lw=1.2, capsize=2, label=lbl)
    ax.set_title(r"(b) Helical waveguide matrix test ($m_\delta=1.65\,\mathrm{cm}^{-1}$)", loc="left", fontsize=9.5)
    ax.set_xlabel(r"Disorder width $w\ (\mathrm{cm}^{-1})$")
    ax.set_ylabel(r"Chiral edge weight $10^3\,g_{\mathrm{chiral}}(k_z=0)$")
    ax.legend(loc="upper left", fontsize=6.5)

    # (c) Floquet topological winding shift vs quasienergy
    ax = axes[1, 0]
    styles_c = [
        ("AB", "#333333", "o-", r"Bilateral $A,B$ ($\varepsilon_{\mathrm{eff}}=0$)"),
        ("A_only", "#1f6fb2", "s--", r"$A$-only write speed ($\varepsilon=+\frac{1}{2}$)"),
        ("B_only", "#c95b16", "^-.", r"$B$-only write speed ($\varepsilon=-\frac{1}{2}$)"),
    ]
    for md, col, fmt, lbl in styles_c:
        sub = res_c[md]
        es_x = [r["eps"] for r in sub]
        ys = [r["mean"] for r in sub]
        err = [r["sem"] for r in sub]
        ax.errorbar(es_x, ys, yerr=err, fmt=fmt, color=col, ms=3.5, lw=1.2, capsize=2, label=lbl)
    ax.axvline(0.0, color="0.55", ls=":", lw=0.85)
    ax.set_title(r"(c) Floquet topological window $1-|C_B(k_z)|$", loc="left", fontsize=9.5)
    ax.set_xlabel(r"Probed quasienergy $\varepsilon\ (\mathrm{cm}^{-1})$")
    ax.set_ylabel(r"PTAI fraction $\langle 1-|C_B(\varepsilon)|\rangle$")
    ax.set_ylim(-0.04, 1.16)
    ax.legend(loc="upper left", fontsize=6.5)

    # (d) Active QWZ PCB inductor Q-factor design curve
    ax = axes[1, 1]
    qs = [r["q_eff"] for r in res_d]
    tai_y = [r["tai_mean"] for r in res_d]
    tai_e = [r["tai_sem"] for r in res_d]
    cd_y = [r["classd_gtyp"] for r in res_d]
    cd_lo = [r["classd_gtyp"] * (1.0 - math.exp(-r["classd_lsem"])) for r in res_d]
    cd_hi = [r["classd_gtyp"] * (math.exp(r["classd_lsem"]) - 1.0) for r in res_d]
    ax.errorbar(qs, tai_y, yerr=tai_e, fmt="o-", color="#1f6fb2", ms=4.0, lw=1.25, capsize=2,
                label=r"TAI edge ($16\times 16$ PCB, $W=4.2$)")
    ax.errorbar(qs, cd_y, yerr=[cd_lo, cd_hi], fmt="s--", color="#c95b16", ms=4.0, lw=1.25, capsize=2,
                label=r"Class-D bulk $g_{\mathrm{typ}}$ ($30\times 90$ cyl., $W=8.5$)")
    ax.axvspan(35, 85, color="0.85", alpha=0.55, label=r"Passive SMD $L$ ($Q_L\sim 50$)")
    ax.set_xscale("log")
    ax.set_title(r"(d) Active QWZ circuit $Q_{\mathrm{eff}}=(2\eta_{\mathrm{eff}})^{-1}$ criterion", loc="left", fontsize=9.5)
    ax.set_xlabel(r"Effective inductor quality factor $Q_{\mathrm{eff}}$ ($f_0=806\,$kHz)")
    ax.set_ylabel(r"Dimensionless transmission $g$")
    ax.set_ylim(-0.03, 1.06)
    ax.legend(loc="center right", fontsize=6.5)

    fig.savefig(FIG_DIR / "B-photonic-counterpart.pdf")
    fig.savefig(FIG_DIR / "B-photonic-counterpart.png", dpi=250)
    plt.close(fig)
    print("Saved B-photonic-counterpart.pdf and B_photonic_counterpart.json successfully.")


if __name__ == "__main__":
    main()
