"""Prove chiral topology beyond g~1: length scaling, reverse injection, and S-matrix winding Q."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import json
from math import exp, pi, sqrt
from pathlib import Path

import kwant
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import sparse
from scipy.linalg import solve
from scipy.sparse.linalg import splu

from .clean_strip import IDENTITY_2, SIGMA_X, SIGMA_Z, TX, TY, slice_hamiltonian
from .plot_results import FIG_DIR
from .review_current import bond_currents
from .run_sweeps import DATA_DIR
from .strip_transport import DISORDER, SAMPLE_ETA, StripTransport, random_field


def twisted_layer(width: int, mass: float, phi: float) -> np.ndarray:
    """Single-column 2M x 2M Hamiltonian with twisted boundary T_y * exp(i*phi) across seam."""
    h = np.kron(np.eye(width, dtype=complex), mass * SIGMA_Z)
    if width > 1:
        upper = np.diag(np.ones(width - 1), 1)
        h += np.kron(upper, TY.conj().T) + np.kron(upper.T, TY)
    corner = np.zeros((width, width), dtype=complex)
    corner[0, width - 1] = np.exp(1j * phi)
    h += np.kron(corner, TY) + np.kron(corner.conj().T, TY.conj().T)
    return h


def reflection_det_rgf(
    field: np.ndarray, matrix: np.ndarray, mass: float, phi: float, eta: float = 0.0,
) -> complex:
    """Exact determinant of r_L(phi) = -I + 2i G^R_{0,0}(phi) via pivoted sparse LU."""
    length, width = field.shape
    dim = 2 * width
    eye_s = sparse.eye(dim, format="csc", dtype=complex)
    layer = sparse.csc_matrix(twisted_layer(width, mass, phi))
    forward_hop = sparse.kron(sparse.eye(width, format="csc"), TX, format="csc")
    shift = sparse.diags(np.ones(length - 1), -1, format="csc")
    forward_term = sparse.kron(shift, forward_hop, format="csc")
    ends = np.zeros(length)
    ends[0] = 1.0
    ends[-1] = 1.0
    lead_term = sparse.kron(sparse.diags(ends, format="csc"), -1j * eye_s, format="csc")
    dis_term = sparse.kron(sparse.diags(field.ravel(), format="csc"), matrix, format="csc")
    inv_mat = (
        sparse.kron(sparse.eye(length, format="csc"), 1j * eta * eye_s - layer, format="csc")
        - dis_term - forward_term - forward_term.conj().T - lead_term
    )
    rhs = np.zeros((length * dim, dim), dtype=complex, order="F")
    rhs[:dim] = np.eye(dim, dtype=complex)
    g00 = splu(inv_mat.tocsc()).solve(rhs)[:dim]
    r_mat = -np.eye(dim, dtype=complex) + 2j * g00
    return complex(np.linalg.det(r_mat))


def reflection_det_kwant(
    field: np.ndarray, matrix: np.ndarray, mass: float, phi: float,
) -> complex:
    """Independent Kwant scattering-matrix determinant check with wide-band sigma_z wire leads."""
    length, width = field.shape
    lat = kwant.lattice.square(norbs=2)
    syst = kwant.Builder()
    for x in range(length):
        for y in range(width):
            site = lat(x, y)
            syst[site] = mass * SIGMA_Z + field[x, y] * matrix
            if x > 0:
                syst[site, lat(x - 1, y)] = TX
            if y > 0:
                syst[site, lat(x, y - 1)] = TY
        syst[lat(x, 0), lat(x, width - 1)] = TY * np.exp(1j * phi)

    lead = kwant.Builder(kwant.TranslationalSymmetry((-1, 0)))
    for y in range(width):
        lead[lat(0, y)] = np.zeros((2, 2), dtype=complex)
        lead[lat(0, y), lat(-1, y)] = SIGMA_Z
    syst.attach_lead(lead)
    syst.attach_lead(lead.reversed())
    r_sub = kwant.smatrix(syst.finalized(), 0.0).submatrix(0, 0)
    return complex(np.linalg.det(r_sub))


def winding_number(
    field: np.ndarray, matrix: np.ndarray, mass: float, n_phi: int = 24, sign_cal: int = 1,
) -> int:
    phis = np.linspace(0.0, 2.0 * pi, n_phi, endpoint=False)
    dets = np.array([reflection_det_rgf(field, matrix, mass, float(ph)) for ph in phis])
    ratios = np.roll(dets, -1) / dets
    total_phase = float(np.sum(np.angle(ratios)))
    return int(round(sign_cal * total_phase / (2.0 * pi)))


def bidirectional_bond_currents(field: np.ndarray, mass: float) -> dict:
    """Compute both Left-injected and Right-injected bond currents on the same open strip."""
    length, width = field.shape
    contacts = StripTransport(width, mass, 0.0, periodic_y=False, sample_eta=0.0)
    reorder = np.argsort(contacts.order)
    order = np.ix_(reorder, reorder)
    u = np.array([[1], [1j]]) / np.sqrt(2)
    v = u.conj()
    layer = slice_hamiltonian(width, mass, periodic_y=False)
    forward_hop = sparse.kron(sparse.eye(width), TX)
    shift = sparse.diags(np.ones(length - 1), -1)
    forward_term = sparse.kron(shift, forward_hop)
    left_ep = sparse.diags([1.0] + [0.0] * (length - 1))
    right_ep = sparse.diags([0.0] * (length - 1) + [1.0])
    inverse = (
        sparse.kron(sparse.eye(length), -layer)
        - sparse.kron(sparse.diags(field.ravel()), SIGMA_Z)
        - forward_term - forward_term.conj().T
        - sparse.kron(left_ep, np.kron(contacts.left[order], u @ u.conj().T))
        - sparse.kron(right_ep, np.kron(contacts.right[order], v @ v.conj().T))
    )
    lu = splu(inverse.tocsc())

    # Left injection
    src_l = np.zeros((length * width * 2, width), dtype=complex, order="F")
    src_l[:2 * width] = np.kron(contacts.gamma_left[order], u)
    amp_l = lu.solve(src_l).reshape(length, width, 2, width)
    jx_l, _ = bond_currents(amp_l, periodic=False)

    # Right injection
    src_r = np.zeros((length * width * 2, width), dtype=complex, order="F")
    src_r[-2 * width:] = np.kron(contacts.gamma_right[order], v)
    amp_r = lu.solve(src_r).reshape(length, width, 2, width)
    jx_r, _ = bond_currents(amp_r, periodic=False)

    sl = slice(length // 4, 3 * length // 4)
    prof_l = jx_l[sl].mean(axis=0)
    prof_r = jx_r[sl].mean(axis=0)
    return dict(
        flux_left=float(jx_l.sum(axis=1).mean()),
        flux_right=float(jx_r.sum(axis=1).mean()),
        flux_conservation_left=float(np.max(np.abs(jx_l.sum(axis=1) - jx_l.sum(axis=1)[0]))),
        flux_conservation_right=float(np.max(np.abs(jx_r.sum(axis=1) - jx_r.sum(axis=1)[0]))),
        bot4_left=float(prof_l[:4].sum()),
        top4_right=float(prof_r[-4:].sum()),
        profile_left=prof_l.tolist(),
        profile_right=prof_r.tolist(),
    )


def _worker_length(args: tuple) -> dict:
    kind, strength, width, length, count = args
    solver = StripTransport(width, 2.2, 0.0, periodic_y=False, sample_eta=SAMPLE_ETA)
    logs = np.empty(count)
    for r in range(count):
        field = random_field(length, width, strength, kind, r)
        logs[r] = solver.log_conductance(field, kind)
    vals = np.exp(logs)
    return dict(
        kind=kind, strength=strength, width=width, length=length,
        mean=float(vals.mean()), sem=float(vals.std(ddof=1) / sqrt(count)),
        typical=float(np.exp(logs.mean())),
        log_mean=float(logs.mean()), log_sem=float(logs.std(ddof=1) / sqrt(count)),
    )


def _worker_winding(args: tuple) -> dict:
    kind, size, strength, count, sign_cal = args
    matrix = DISORDER[kind]
    qs = np.empty(count, dtype=int)
    for r in range(count):
        field = random_field(size, size, strength, kind, 500 + r)
        qs[r] = winding_number(field, matrix, 2.2, n_phi=24, sign_cal=sign_cal)
    return dict(
        kind=kind, size=size, strength=strength,
        mean_q=float(qs.mean()),
        sem_q=float(qs.std(ddof=1) / sqrt(count)),
        prob_minus1=float(np.mean(qs == -1)),
    )


def estimate_half_crossing(ws: list[float], qs: list[float]) -> float:
    for i in range(len(ws) - 1):
        if (qs[i] + 0.5) * (qs[i + 1] + 0.5) <= 0 and qs[i] != qs[i + 1]:
            return ws[i] + (-0.5 - qs[i]) * (ws[i + 1] - ws[i]) / (qs[i + 1] - qs[i])
    return float("nan")


def main() -> None:
    # 1. Calibrate and verify reflection winding against Kwant
    zero_f = np.zeros((16, 16))
    phis_chk = [0.0, 0.7, 2.1]
    det_rgf = [reflection_det_rgf(zero_f, IDENTITY_2, 1.5, ph) for ph in phis_chk]
    det_kw = [reflection_det_kwant(zero_f, IDENTITY_2, 1.5, ph) for ph in phis_chk]
    mag_err = max(abs(abs(a) - abs(b)) for a, b in zip(det_rgf, det_kw))
    # Relative phase between consecutive phis must match Kwant identically!
    rel_rgf = np.angle(det_rgf[1] / det_rgf[0])
    rel_kw = np.angle(det_kw[1] / det_kw[0])
    phase_err = abs(rel_rgf - rel_kw)
    raw_q_15 = winding_number(zero_f, IDENTITY_2, 1.5, n_phi=24, sign_cal=1)
    sign_cal = -1 if raw_q_15 == 1 else 1  # enforce Q(m=1.5) = C = -1
    q_clean = {
        "m=2.2": winding_number(zero_f, IDENTITY_2, 2.2, sign_cal=sign_cal),
        "m=1.5": winding_number(zero_f, IDENTITY_2, 1.5, sign_cal=sign_cal),
        "m=-1.0": winding_number(zero_f, IDENTITY_2, -1.0, sign_cal=sign_cal),
    }
    dis_f = random_field(14, 14, 4.0, "sigmaz", 3)
    det_d_rgf = [reflection_det_rgf(dis_f, SIGMA_Z, 2.2, ph) for ph in (0.0, 1.3)]
    det_d_kw = [reflection_det_kwant(dis_f, SIGMA_Z, 2.2, ph) for ph in (0.0, 1.3)]
    dis_phase_err = abs(np.angle(det_d_rgf[1] / det_d_rgf[0]) - np.angle(det_d_kw[1] / det_d_kw[0]))
    print(f"Kwant det|r| mag diff={mag_err:.2e}, clean dphi diff={phase_err:.2e}, dis dphi diff={dis_phase_err:.2e}")
    print("Calibrated clean winding numbers Q:", q_clean)
    if max(mag_err, phase_err, dis_phase_err) > 1e-10 or q_clean != {"m=2.2": 0, "m=1.5": -1, "m=-1.0": 1}:
        raise RuntimeError("S-matrix winding verification failed!")

    # 2. Bidirectional bond current check on W=4, M=40, L=120
    field_40 = random_field(120, 40, 4.0, "sigmaz", 0)
    bi_curr = bidirectional_bond_currents(field_40, 2.2)
    print(
        f"Bidirectional flux: Left={bi_curr['flux_left']:.7f} (bot4={bi_curr['bot4_left']:.4f}), "
        f"Right={bi_curr['flux_right']:.7f} (top4={bi_curr['top4_right']:.4f})"
    )

    # 3. Parallel sweeps: fixed-M length scaling + S-matrix winding Q(W)
    lengths = [40, 120, 360, 960, 1920]
    tasks_len = [
        (kind, w, 40, L, 64)
        for kind in ("sigma0", "sigmaz")
        for w in (4.0, 2.75)
        for L in lengths
    ]
    w_grid = [2.20, 2.35, 2.45, 2.50, 2.55, 2.60, 2.68, 2.78, 2.95, 3.30, 4.00]
    sizes = [16, 24, 32]
    tasks_q = [
        (kind, sz, w, 60, sign_cal)
        for kind in ("sigma0", "sigmaz")
        for sz in sizes
        for w in w_grid
    ]
    with ProcessPoolExecutor(max_workers=8) as pool:
        res_len = list(pool.map(_worker_length, tasks_len))
        res_q = list(pool.map(_worker_winding, tasks_q))

    crossings = {}
    for kind in ("sigma0", "sigmaz"):
        crossings[kind] = {}
        for sz in sizes:
            sub = [r for r in res_q if r["kind"] == kind and r["size"] == sz]
            wc = estimate_half_crossing([r["strength"] for r in sub], [r["mean_q"] for r in sub])
            crossings[kind][str(sz)] = wc
            print(f"Half-integer crossing <Q>=-0.5 for {kind}, M=L={sz}: W_c = {wc:.4f} (W_c - W_* = {wc - 2.4971:+.4f})")

    out = dict(
        kwant_verification=dict(mag_err=mag_err, clean_phase_err=phase_err, dis_phase_err=dis_phase_err, q_clean=q_clean),
        bidirectional_current=bi_curr,
        length_scaling=res_len,
        winding_scan=res_q,
        half_crossings=crossings,
    )
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    with open(DATA_DIR / "B_topology_proof.json", "w", encoding="utf-8") as fp:
        json.dump(out, fp, indent=2)

    # 4. Plot 2x2 figure
    plt.style.use(Path(__file__).with_name("t04_transport.mplstyle"))
    fig, axes = plt.subplots(2, 2, figsize=(8.8, 6.0), layout="constrained")

    # (a) Length scaling at fixed M=40
    ax = axes[0, 0]
    cfg_len = [
        ("sigma0", 4.0, "#1f6fb2", "o-", r"$\sigma_0,\ W=4.0$ (plateau)"),
        ("sigmaz", 4.0, "#c95b16", "s-", r"$\sigma_z,\ W=4.0$ (plateau)"),
        ("sigma0", 2.75, "#1f6fb2", "o--", r"$\sigma_0,\ W=2.75$ (onset)"),
        ("sigmaz", 2.75, "#c95b16", "s--", r"$\sigma_z,\ W=2.75$ (onset)"),
    ]
    for kind, w, col, fmt, lbl in cfg_len:
        sub = [r for r in res_len if r["kind"] == kind and abs(r["strength"] - w) < 1e-9]
        ls = [r["length"] for r in sub]
        gt = [r["typical"] for r in sub]
        lo = [r["typical"] - exp(r["log_mean"] - r["log_sem"]) for r in sub]
        hi = [exp(r["log_mean"] + r["log_sem"]) - r["typical"] for r in sub]
        ax.errorbar(ls, gt, yerr=[lo, hi], fmt=fmt, color=col, ms=4.0, lw=1.2, capsize=2, label=lbl)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_title(r"(a) Fixed-width length scaling ($M=40$)", loc="left", fontsize=9.5)
    ax.set_xlabel(r"Sample length $L$ ($L/M = 1\ldots 48$)")
    ax.set_ylabel(r"Typical conductance $g_{\mathrm{typ}}$")
    ax.legend(loc="lower left", fontsize=6.8)

    # (b) Bidirectional chiral edge profile
    ax = axes[0, 1]
    ys = np.arange(40)
    ax.plot(ys, bi_curr["profile_left"], "o-", color="#b22222", ms=3.2, lw=1.2,
            label=r"Left-injected $\bar{J}_x^{(L)}(y)>0$ ($y\approx 0$)")
    ax.plot(ys, bi_curr["profile_right"], "s-", color="#1f6fb2", ms=3.2, lw=1.2,
            label=r"Right-injected $\bar{J}_x^{(R)}(y)<0$ ($y\approx M-1$)")
    ax.axhline(0.0, color="0.5", ls=":", lw=0.8)
    ax.set_title(r"(b) Bidirectional chiral currents ($C=-1,\ W=4$)", loc="left", fontsize=9.5)
    ax.set_xlabel(r"Transverse row $y$")
    ax.set_ylabel(r"Central-half bond current $\bar{J}_x(y)$")
    ax.legend(loc="upper right", fontsize=6.6)

    # (c) & (d) Scattering-matrix winding number <Q>(W)
    palette = {16: ("#7b8fa1", "^--"), 24: ("#2e86ab", "s-."), 32: ("#143e66", "o-")}
    palette_z = {16: ("#d99b66", "^--"), 24: ("#c95b16", "s-."), 32: ("#7a2e08", "o-")}
    for idx, (kind, title_lbl, pal) in enumerate((
        ("sigma0", r"(c) S-matrix Chern number $\langle Q\rangle$: $\sigma_0$ (class A)", palette),
        ("sigmaz", r"(d) S-matrix Chern number $\langle Q\rangle$: $\sigma_z$ (class D)", palette_z),
    )):
        ax = axes[1, idx]
        for sz in sizes:
            sub = [r for r in res_q if r["kind"] == kind and r["size"] == sz]
            ws = [r["strength"] for r in sub]
            qs = [r["mean_q"] for r in sub]
            es = [r["sem_q"] for r in sub]
            col, fmt = pal[sz]
            wc = crossings[kind][str(sz)]
            ax.errorbar(ws, qs, yerr=es, fmt=fmt, color=col, ms=3.8, lw=1.2, capsize=2,
                        label=rf"$M=L={sz}$ ($W_c={wc:.2f}$)")
        ax.axvline(2.4971, color="0.3", ls="--", lw=0.95, label=r"SCBA $W_*=2.497$")
        ax.axhline(-0.5, color="0.6", ls=":", lw=0.8)
        ax.axhline(-1.0, color="0.75", ls=":", lw=0.7)
        ax.set_title(title_lbl, loc="left", fontsize=9.5)
        ax.set_xlabel(r"Disorder width $W$")
        ax.set_ylabel(r"Mean winding $\langle Q\rangle$")
        ax.set_ylim(-1.08, 0.08)
        ax.legend(loc="lower left", fontsize=6.8)

    fig.savefig(FIG_DIR / "B-topology-proof.pdf")
    fig.savefig(FIG_DIR / "B-topology-proof.png", dpi=250)
    plt.close(fig)
    print("Saved B-topology-proof.pdf and B_topology_proof.json successfully.")


if __name__ == "__main__":
    main()
