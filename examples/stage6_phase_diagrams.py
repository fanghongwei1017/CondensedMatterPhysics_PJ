"""
补充实验 A (stage6)：二维输运相图与自洽玻恩近似 (SCBA) 理论相界的全域定量比对
核心物理目标（“统一母方程 -> 近似理论预言 vs 精确输运观测量检验”）：
1. (W, m) 二维相图 (D = sigma_0, E_F = 0)：
   跨越拓扑侧 (m < 2) 与平庸侧 (m > 2)，直接叠加无调参 SCBA 相界 m_bar(W) = 2：
   - 证明无序诱导的 TAI 与洁净陈绝缘体 (m < 2, W = 0) 在相图中绝热连通，同属 |C| = 1 相；
   - 验证弱无序左相界与 SCBA 能带反转线高度吻合，而强无序右相界由量子霍尔局域化控制。
2. (W, m) 反向预言检验相图 (D = sigma_x, E_F = 0) 与 m = 1.8 切片定量对比：
   - 验证反对易无序 (s_D = -1) 不仅在 m > 2 侧永不产生 TAI，而且在拓扑侧 (m < 2) 会使有效质量 m_bar 增大越过 2，
     从而沿 SCBA 预言曲线提前摧毁原有的陈绝缘体平台！
3. (W, E_F) 二维相图 (m = 2.2, D = sigma_0)：
   叠加 SCBA 拓扑反转线 m_bar = 2 与重整化能带边 |E_bar| = |m_bar - 2|，
   直观剖分“有干净谱隙的 TAI-I 核心区”与“无谱隙但受局域化迁移率隙保护的 TAI-II 翼区”。
"""

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

from stage2_scba_and_symmetry import solve_scba_2x2
from stage3_rgf_instrument import (
    sigma_0,
    sigma_x,
    sigma_z,
    build_slice_clean,
    build_inter_slice_hopping,
    compute_lead_self_energies,
)
from stage4_tai_and_cylinder import fast_rgf_conductance

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


def compute_scba_wm_boundary(m_vals: np.ndarray, D_mat: np.ndarray, W_max: float = 6.5) -> np.ndarray:
    """在 E = 0 下对每个 m 二分求解 m_bar(W) = 2.0 的临界无序强度 W_c(m)。"""
    Wc = np.full_like(m_vals, np.nan, dtype=float)
    is_comm = np.allclose(D_mat @ sigma_z, sigma_z @ D_mat)
    for i, mv in enumerate(m_vals):
        if abs(mv - 2.0) < 1e-6:
            Wc[i] = 0.0
            continue
        # 对易无序使 m_bar 减小 (仅 m > 2 有解)；反对易无序使 m_bar 增大 (仅 m < 2 有解)
        if is_comm and mv < 2.0:
            continue
        if (not is_comm) and mv > 2.0:
            continue

        lo, hi = 0.0, W_max
        for _ in range(20):
            mid = 0.5 * (lo + hi)
            Sig = solve_scba_2x2(mid, D_mat, m=float(mv), E=0.0, nk=110, eta=3e-4)
            mb = mv + float(np.real(0.5 * np.trace(Sig @ sigma_z)))
            if is_comm:
                if mb > 2.0:
                    lo = mid
                else:
                    hi = mid
            else:
                if mb < 2.0:
                    lo = mid
                else:
                    hi = mid
        Wc[i] = 0.5 * (lo + hi)
    return Wc


def compute_scba_wef_boundaries(W_dense: np.ndarray, m0: float = 2.2):
    """
    在固定 m = 2.2 下扫描 (W, E_F)，提取 SCBA 的两条特征边界（仿照 Groth et al. PRL 2009 Fig. 1）：
    - 边界 A: m_bar(W, E_F) = 2.0（有效拓扑质量反转线）
    - 边界 B: |E_F - Re Sigma_0| = 2.0 - m_bar 且 Im Sigma_0 -> 0（重整化体能带边，围成有谱隙的 TAI-I 区）
    由于 QWZ 洁净模型具有平均粒子-空穴对称，SCBA 解关于 E_F -> -E_F 严格对称。
    """
    E_grid = np.linspace(0.0, 0.65, 55)
    mbar_map = np.zeros((len(E_grid), len(W_dense)))
    gap_cond_map = np.zeros((len(E_grid), len(W_dense)))
    im_map = np.zeros((len(E_grid), len(W_dense)))

    for ie, ef in enumerate(E_grid):
        for iw, wv in enumerate(W_dense):
            Sig = solve_scba_2x2(float(wv), sigma_0, m=m0, E=float(ef), nk=100, eta=5e-4)
            s0 = 0.5 * np.trace(Sig)
            sz = 0.5 * np.trace(Sig @ sigma_z)
            mb = m0 + float(np.real(sz))
            ebar = ef - float(np.real(s0))
            mbar_map[ie, iw] = mb
            # 若 mb < 2 且 |ebar| < (2 - mb)，则有效化学势位于反转能隙内
            gap_cond_map[ie, iw] = (2.0 - mb) - abs(ebar)
            im_map[ie, iw] = -float(np.imag(s0))

    return E_grid, mbar_map, gap_cond_map, im_map


def main():
    out_dir = Path(__file__).resolve().parent
    M_map, L_map = 20, 60
    n_samp_map = 14

    Vx = build_inter_slice_hopping(M_map)
    Vx_dag = Vx.conj().T

    # --- 1. (W, m) 相图：sigma_0 vs sigma_x (E_F = 0) ---
    m_vals = np.linspace(1.45, 2.60, 16)
    W_vals_s0 = np.linspace(0.0, 7.2, 19)
    W_vals_sx = np.linspace(0.0, 4.8, 17)

    SigL0, SigR0, _ = compute_lead_self_energies(0.0, M_map, m_lead=2.0, u_lead=-1.0)
    Gamma_L0 = 1.0j * (SigL0 - SigL0.conj().T)
    Gamma_R0 = 1.0j * (SigR0 - SigR0.conj().T)

    print("=== 计算 1：(W, m) 二维电导相图 (sigma_0 与 sigma_x) ===")
    G_wm_s0 = np.zeros((len(m_vals), len(W_vals_s0)))
    for im, mv in enumerate(m_vals):
        H_col0 = build_slice_clean(M_map, m=float(mv), u0=0.0)
        for iw, wv in enumerate(W_vals_s0):
            if wv == 0.0:
                G_wm_s0[im, iw] = fast_rgf_conductance(
                    0.0, H_col0, Vx, Vx_dag, np.zeros((L_map, M_map)), sigma_0, SigL0, SigR0, Gamma_L0, Gamma_R0
                )
            else:
                rng = np.random.default_rng(310000 + im * 100 + iw)
                acc = 0.0
                for _ in range(n_samp_map):
                    Vd = rng.uniform(-0.5 * wv, 0.5 * wv, size=(L_map, M_map))
                    acc += fast_rgf_conductance(0.0, H_col0, Vx, Vx_dag, Vd, sigma_0, SigL0, SigR0, Gamma_L0, Gamma_R0)
                G_wm_s0[im, iw] = acc / n_samp_map

    G_wm_sx = np.zeros((len(m_vals), len(W_vals_sx)))
    for im, mv in enumerate(m_vals):
        H_col0 = build_slice_clean(M_map, m=float(mv), u0=0.0)
        for iw, wv in enumerate(W_vals_sx):
            if wv == 0.0:
                G_wm_sx[im, iw] = fast_rgf_conductance(
                    0.0, H_col0, Vx, Vx_dag, np.zeros((L_map, M_map)), sigma_x, SigL0, SigR0, Gamma_L0, Gamma_R0
                )
            else:
                rng = np.random.default_rng(410000 + im * 100 + iw)
                acc = 0.0
                for _ in range(n_samp_map):
                    Vd = rng.uniform(-0.5 * wv, 0.5 * wv, size=(L_map, M_map))
                    acc += fast_rgf_conductance(0.0, H_col0, Vx, Vx_dag, Vd, sigma_x, SigL0, SigR0, Gamma_L0, Gamma_R0)
                G_wm_sx[im, iw] = acc / n_samp_map

    m_dense_s0 = np.linspace(2.0, 2.60, 25)
    Wc_s0_line = compute_scba_wm_boundary(m_dense_s0, sigma_0, W_max=6.5)
    m_dense_sx = np.linspace(1.45, 2.0, 25)
    Wc_sx_line = compute_scba_wm_boundary(m_dense_sx, sigma_x, W_max=5.5)

    # --- 2. (W, E_F) 相图 (固定 m = 2.2, D = sigma_0) ---
    print("=== 计算 2：(W, E_F) 二维电导相图与 TAI-I / TAI-II 剖分 (m = 2.2) ===")
    EF_vals = np.linspace(-0.60, 0.60, 17)
    W_vals_ef = np.linspace(0.0, 7.2, 19)
    G_wef_s0 = np.zeros((len(EF_vals), len(W_vals_ef)))
    H_col_22 = build_slice_clean(M_map, m=2.2, u0=0.0)

    for ie, ef in enumerate(EF_vals):
        SigLe, SigRe, _ = compute_lead_self_energies(float(ef), M_map, m_lead=2.0, u_lead=-1.0)
        GL_e = 1.0j * (SigLe - SigLe.conj().T)
        GR_e = 1.0j * (SigRe - SigRe.conj().T)
        for iw, wv in enumerate(W_vals_ef):
            if wv == 0.0:
                G_wef_s0[ie, iw] = fast_rgf_conductance(
                    float(ef), H_col_22, Vx, Vx_dag, np.zeros((L_map, M_map)), sigma_0, SigLe, SigRe, GL_e, GR_e
                )
            else:
                rng = np.random.default_rng(510000 + ie * 100 + iw)
                acc = 0.0
                for _ in range(n_samp_map):
                    Vd = rng.uniform(-0.5 * wv, 0.5 * wv, size=(L_map, M_map))
                    acc += fast_rgf_conductance(
                        float(ef), H_col_22, Vx, Vx_dag, Vd, sigma_0, SigLe, SigRe, GL_e, GR_e
                    )
                G_wef_s0[ie, iw] = acc / n_samp_map

    W_scba_ef = np.linspace(0.0, 6.0, 41)
    E_pos, _, gap_pos, im_pos = compute_scba_wef_boundaries(W_scba_ef, m0=2.2)
    # 构造上下对称的完整等值线网格
    E_full = np.concatenate([-E_pos[:0:-1], E_pos])
    gap_full = np.vstack([gap_pos[:0:-1, :], gap_pos])
    im_full = np.vstack([im_pos[:0:-1, :], im_pos])

    # --- 3. 拓扑侧 m = 1.8 反向破缺高精度一维切片 (M = 28, L = 84, N = 36) ---
    print("=== 计算 3：拓扑侧 m = 1.8 反向破缺定量检验 (M = 28, L = 84) ===")
    M_cut, L_cut = 28, 84
    Vx_c = build_inter_slice_hopping(M_cut)
    Vx_c_dag = Vx_c.conj().T
    H_col_18 = build_slice_clean(M_cut, m=1.8, u0=0.0)
    SL_c, SR_c, _ = compute_lead_self_energies(0.0, M_cut, m_lead=2.0, u_lead=-1.0)
    GL_c = 1.0j * (SL_c - SL_c.conj().T)
    GR_c = 1.0j * (SR_c - SR_c.conj().T)

    W_cut = np.array([0.0, 0.8, 1.4, 1.8, 2.1, 2.4, 2.8, 3.4, 4.2, 5.0])
    cut_res = {}
    for idx_d, (nm, Dm) in enumerate([("sigma_0", sigma_0), ("sigma_z", sigma_z), ("sigma_x", sigma_x)]):
        means = np.zeros(len(W_cut))
        errs = np.zeros(len(W_cut))
        for iw, wv in enumerate(W_cut):
            if wv == 0.0:
                means[iw] = fast_rgf_conductance(
                    0.0, H_col_18, Vx_c, Vx_c_dag, np.zeros((L_cut, M_cut)), Dm, SL_c, SR_c, GL_c, GR_c
                )
            else:
                rng = np.random.default_rng(610000 + idx_d * 1000 + iw)
                vals = np.array(
                    [
                        fast_rgf_conductance(
                            0.0,
                            H_col_18,
                            Vx_c,
                            Vx_c_dag,
                            rng.uniform(-0.5 * wv, 0.5 * wv, size=(L_cut, M_cut)),
                            Dm,
                            SL_c,
                            SR_c,
                            GL_c,
                            GR_c,
                        )
                        for _ in range(32)
                    ]
                )
                means[iw] = np.mean(vals)
                errs[iw] = np.std(vals, ddof=1) / np.sqrt(len(vals))
        cut_res[nm] = (means, errs)

    Wc_18_sx = float(compute_scba_wm_boundary(np.array([1.8]), sigma_x)[0])
    print(f"  m = 1.8 时 SCBA 预测 sigma_x 破坏拓扑相的临界点 W_c = {Wc_18_sx:.3f}")
    print(f"  实测 sigma_x 电导: W=1.4 -> {cut_res['sigma_x'][0][2]:.3f}, W=2.1 -> {cut_res['sigma_x'][0][4]:.3f}, W=2.8 -> {cut_res['sigma_x'][0][6]:.4f}")
    print(f"  实测 sigma_0 电导: W=1.4 -> {cut_res['sigma_0'][0][2]:.3f}, W=4.2 -> {cut_res['sigma_0'][0][8]:.4f}")

    # --- 绘图 ---
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 9.0), dpi=160)

    # (a) (W, m) 相图: sigma_0
    ax = axes[0, 0]
    im0 = ax.pcolormesh(W_vals_s0, m_vals, G_wm_s0, shading="auto", cmap="viridis", vmin=0.0, vmax=1.0)
    ax.plot(Wc_s0_line, m_dense_s0, "--", color="white", lw=2.2, label="无调参 SCBA 相界 $\\bar{m}=2$")
    ax.axhline(2.0, color="#ffdd55", ls=":", lw=1.3, label="洁净拓扑相界 $m=2$")
    ax.text(1.5, 1.62, "洁净陈绝缘体\n($|C|=1$)", color="black", fontsize=9, fontweight="bold")
    ax.text(3.7, 2.28, "TAI\n(与 $m<2$ 绝热连通)", color="black", fontsize=8.8, fontweight="bold", ha="center")
    ax.text(6.3, 2.42, "安德森\n绝缘体", color="white", fontsize=8.8, ha="center")
    fig.colorbar(im0, ax=ax, label="$\\langle G \\rangle\\ (e^2/h)$")
    ax.set_xlabel("无序全宽 $W$")
    ax.set_ylabel("洁净质量参数 $m$")
    ax.set_title("(a) $\\sigma_0$ 无序 $(W, m)$ 相图：TAI 与陈绝缘体连通性")
    ax.legend(fontsize=7.8, loc="upper left", facecolor="#222222", labelcolor="white", framealpha=0.75)

    # (b) (W, m) 相图: sigma_x (反向破缺检验)
    ax = axes[0, 1]
    im1 = ax.pcolormesh(W_vals_sx, m_vals, G_wm_sx, shading="auto", cmap="viridis", vmin=0.0, vmax=1.0)
    ax.plot(Wc_sx_line, m_dense_sx, "--", color="#ff6666", lw=2.2, label="SCBA 反向破缺线 $\\bar{m}_{\\sigma_x}=2$")
    ax.axhline(2.0, color="#ffdd55", ls=":", lw=1.3, label="洁净相界 $m=2$")
    ax.text(0.85, 2.35, "平庸绝缘体区\n($\\bar{m}$ 增大，无 TAI)", color="white", fontsize=8.8)
    ax.text(3.1, 1.68, "$\\sigma_x$ 提前摧毁\n拓扑相", color="white", fontsize=9.0, ha="center")
    fig.colorbar(im1, ax=ax, label="$\\langle G \\rangle\\ (e^2/h)$")
    ax.set_xlabel("无序全宽 $W$")
    ax.set_ylabel("洁净质量参数 $m$")
    ax.set_title("(b) $\\sigma_x$ 无序 $(W, m)$ 相图：反对易正质量修正")
    ax.legend(fontsize=7.8, loc="upper right", facecolor="#222222", labelcolor="white", framealpha=0.75)

    # (c) (W, E_F) 相图 (m = 2.2, sigma_0) 叠加 SCBA 能带边
    ax = axes[1, 0]
    im2 = ax.pcolormesh(W_vals_ef, EF_vals, G_wef_s0, shading="auto", cmap="viridis", vmin=0.0, vmax=1.0)
    # 画出 SCBA 有效能隙区 (gap_full > 0 且 im_full < 0.02) 的边界等值线
    tai1_mask = np.where(im_full < 0.025, gap_full, -1.0)
    cs = ax.contour(W_scba_ef, E_full, tai1_mask, levels=[0.0], colors=["white"], linewidths=2.0, linestyles=["--"])
    ax.plot([], [], "--", color="white", lw=2.0, label="SCBA 谱隙边界 (包围 TAI-I)")
    ax.text(3.75, 0.0, "TAI-I\n(谱隙)", color="black", fontsize=8.8, fontweight="bold", ha="center", va="center")
    ax.text(5.15, 0.16, "TAI-II\n(迁移率隙)", color="black", fontsize=8.2, fontweight="bold", ha="center")
    fig.colorbar(im2, ax=ax, label="$\\langle G \\rangle\\ (e^2/h)$")
    ax.set_xlabel("无序全宽 $W$")
    ax.set_ylabel("费米能级 $E_F$")
    ax.set_title("(c) $(W, E_F)$ 相图 ($m=2.2,\\ \\sigma_0$)：TAI-I 与 TAI-II 剖分")
    ax.legend(fontsize=7.8, loc="upper left", facecolor="#222222", labelcolor="white", framealpha=0.75)

    # (d) 拓扑侧 m = 1.8 的双向预测检验：sigma_x 提前摧毁 vs sigma_0/z 稳固增强
    ax = axes[1, 1]
    ax.errorbar(
        W_cut, cut_res["sigma_0"][0], yerr=cut_res["sigma_0"][1], fmt="o-", color="#1f77b4", lw=2.0, markersize=4.5, capsize=2.5, label="$\\sigma_0$: $\\bar{m}$ 减小，稳固拓扑平台"
    )
    ax.errorbar(
        W_cut, cut_res["sigma_z"][0], yerr=cut_res["sigma_z"][1], fmt="s--", color="#ff7f0e", lw=2.0, markersize=4.5, capsize=2.5, label="$\\sigma_z$: $\\bar{m}$ 减小，稳固拓扑平台"
    )
    ax.errorbar(
        W_cut, cut_res["sigma_x"][0], yerr=cut_res["sigma_x"][1], fmt="^-", color="#2ca02c", lw=2.1, markersize=5.0, capsize=2.5, label="$\\sigma_x$: $\\bar{m}$ 增大，提前摧毁平台"
    )
    ax.axvline(Wc_18_sx, color="#d62728", ls=":", lw=1.6, label=f"SCBA 预测 $\\sigma_x$ 破缺线 $W_c={Wc_18_sx:.2f}$")
    ax.set_xlabel("无序全宽 $W$")
    ax.set_ylabel("平均电导 $\\langle G \\rangle\\ (e^2/h)$")
    ax.set_title("(d) 拓扑侧 ($m=1.8 < 2$) 对易判据的反向检验")
    ax.set_ylim(-0.05, 1.12)
    ax.legend(fontsize=8.0, loc="center right")
    ax.grid(True, alpha=0.25)

    fig.tight_layout()
    png_path = out_dir / "stage6_phase_diagrams.png"
    pdf_path = out_dir / "fig6_phase_diagrams.pdf"
    fig.savefig(png_path)
    fig.savefig(pdf_path)
    print(f"\n图像已保存至: {png_path} 与 {pdf_path}")


if __name__ == "__main__":
    main()
