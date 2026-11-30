"""
第四阶段本地验证实验：四种无序诱导拓扑安德森绝缘体 (TAI) 与“条带 vs 圆柱”边缘态判决实验
验证目标：
1. 在平庸绝缘体起点 (m = 2.2, E_F = 0) 加入四种 Pauli 无序 D ∈ {sigma_0, sigma_z, sigma_x, sigma_y}：
   - 验证对易组 (sigma_0, sigma_z) 在 W ≈ 2.5 之后长出 G = 1 (e^2/h) 的量子化电导平台；
   - 验证反对易组 (sigma_x, sigma_y) 全程保持 G ≈ 0，且两条曲线在统计误差内一致。
2. 测量样本间电导涨落 std(G)：验证平台区内涨落趋近于零，转变边界处出现临界涨落峰。
3. 检验不同条带宽度 (M = 16, 24, 36, L = 3M) 下平台的陡峭化与量子化收敛。
4. “条带 (Open BC) vs 圆柱 (Periodic BC)” 控制变量判决实验：
   保持完全相同的无序样本，仅缝合上下边界消除边缘，验证 G = 1 平台彻底消失（仅剩相变点体能隙闭合处的小峰），
   直接证明 TAI 平台 100% 来源于拓扑手性边缘态，且平台区体内处于绝缘的谱隙/迁移率隙。
"""

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

from stage3_rgf_instrument import (
    sigma_0,
    sigma_x,
    sigma_y,
    sigma_z,
    build_slice_clean,
    build_inter_slice_hopping,
    compute_lead_self_energies,
)

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


def fast_rgf_conductance(
    E: float,
    H_clean_col: np.ndarray,
    Vx: np.ndarray,
    Vx_dag: np.ndarray,
    V_disorder: np.ndarray,
    D_mat: np.ndarray,
    Sigma_L: np.ndarray,
    Sigma_R: np.ndarray,
    Gamma_L: np.ndarray,
    Gamma_R: np.ndarray,
    eta_sample: float = 1e-8,
) -> float:
    """向量化对角块更新的高速 RGF 求解器。"""
    L, M = V_disorder.shape
    dim = 2 * M
    zI = (E + 1.0j * eta_sample) * np.eye(dim, dtype=complex)
    diag_idx = np.arange(M)

    G_xx = None
    G_x0 = None

    for x in range(L):
        H_col = H_clean_col.copy()
        # 向量化写入第 x 列 M 个格点的 2x2 无序矩阵元
        H_blocks = H_col.reshape(M, 2, M, 2)
        H_blocks[diag_idx, :, diag_idx, :] += V_disorder[x, :, None, None] * D_mat[None, :, :]

        if x == 0:
            H_eff = H_col + Sigma_L + (Sigma_R if L == 1 else 0.0)
            G_xx = np.linalg.inv(zI - H_eff)
            G_x0 = G_xx
        else:
            H_eff = H_col + (Sigma_R if x == L - 1 else 0.0)
            G_xx = np.linalg.inv(zI - H_eff - Vx @ G_xx @ Vx_dag)
            G_x0 = G_xx @ (Vx @ G_x0)

    # Tr[ Gamma_R G_{L-1,0} Gamma_L G_{L-1,0}^† ]
    A = G_x0 @ Gamma_L @ G_x0.conj().T
    return float(np.real(np.sum(Gamma_R * A.T)))


def run_disorder_sweep(
    W_grid: np.ndarray,
    D_mat: np.ndarray,
    M: int,
    L: int,
    n_samples: int,
    m: float = 2.2,
    E: float = 0.0,
    periodic_y: bool = False,
    seed: int = 100,
    eta_sample: float = 1e-8,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """对给定无序类型扫描 W_grid，返回 (均值, 标准误, 样本标准差)。"""
    H_clean_col = build_slice_clean(M, m=m, u0=0.0, periodic_y=periodic_y)
    Vx = build_inter_slice_hopping(M)
    Vx_dag = Vx.conj().T
    SigL, SigR, _ = compute_lead_self_energies(
        E=E, M=M, m_lead=2.0, u_lead=-1.0, periodic_y=periodic_y, eta_lead=(1e-6 if periodic_y else 1e-11)
    )
    Gamma_L = 1.0j * (SigL - SigL.conj().T)
    Gamma_R = 1.0j * (SigR - SigR.conj().T)

    means = np.zeros(len(W_grid))
    stderrs = np.zeros(len(W_grid))
    stds = np.zeros(len(W_grid))

    for iw, W in enumerate(W_grid):
        if W == 0.0:
            V0 = np.zeros((L, M))
            g0 = fast_rgf_conductance(
                E, H_clean_col, Vx, Vx_dag, V0, D_mat, SigL, SigR, Gamma_L, Gamma_R, eta_sample=eta_sample
            )
            means[iw] = g0
            continue

        rng = np.random.default_rng(seed + iw * 1009)
        vals = np.zeros(n_samples)
        for s in range(n_samples):
            V_dis = rng.uniform(-0.5 * W, 0.5 * W, size=(L, M))
            vals[s] = fast_rgf_conductance(
                E, H_clean_col, Vx, Vx_dag, V_dis, D_mat, SigL, SigR, Gamma_L, Gamma_R, eta_sample=eta_sample
            )
        means[iw] = np.mean(vals)
        stds[iw] = np.std(vals, ddof=1)
        stderrs[iw] = stds[iw] / np.sqrt(n_samples)

    return means, stderrs, stds


def main():
    out_dir = Path(__file__).resolve().parent

    W_grid = np.array([0.0, 1.0, 1.8, 2.2, 2.5, 2.8, 3.1, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.8, 7.6])
    M_main, L_main = 28, 84
    n_samp = 48

    print(f"=== 实验 1：四种无序 G(W) 主扫描 (m=2.2, E_F=0, M={M_main}, L={L_main}, N={n_samp}) ===")
    results = {}
    for idx_d, (name, D_mat) in enumerate(
        [("sigma_0", sigma_0), ("sigma_z", sigma_z), ("sigma_x", sigma_x), ("sigma_y", sigma_y)]
    ):
        # sigma_x 与 sigma_y 采用独立种子以检验统计等价性
        mean_g, err_g, std_g = run_disorder_sweep(
            W_grid, D_mat, M_main, L_main, n_samp, m=2.2, E=0.0, periodic_y=False, seed=1000 + idx_d * 50000
        )
        results[name] = (mean_g, err_g, std_g)
        print(
            f"  {name:7s}: G(W=2.5)={mean_g[4]:.3f}, G(W=4.0)={mean_g[8]:.4f}±{err_g[8]:.4f}, "
            f"G(W=6.8)={mean_g[13]:.3f}"
        )

    print("\n=== 实验 2：TAI 平台的横向尺寸收敛 (sigma_0, L = 3M) ===")
    W_size_grid = np.array([1.8, 2.3, 2.6, 2.9, 3.3, 4.0, 4.8, 5.6, 6.4, 7.2])
    size_curves = {}
    for Mw in [16, 24, 36]:
        ns = 48 if Mw <= 24 else 32
        mg, eg, _ = run_disorder_sweep(
            W_size_grid, sigma_0, Mw, 3 * Mw, ns, m=2.2, E=0.0, periodic_y=False, seed=30000 + Mw * 100
        )
        size_curves[Mw] = (mg, eg)
        print(f"  M={Mw:2d}, L={3*Mw:3d}: G(W=4.0) = {mg[5]:.5f} ± {eg[5]:.5f}")

    print("\n=== 实验 3：条带 (Open BC) vs 圆柱 (Periodic BC) 边缘态判决对照 ===")
    cyl_s0_mean, cyl_s0_err, _ = run_disorder_sweep(
        W_grid, sigma_0, M_main, L_main, n_samp, m=2.2, E=0.0, periodic_y=True, seed=1000
    )
    cyl_sz_mean, cyl_sz_err, _ = run_disorder_sweep(
        W_grid, sigma_z, M_main, L_main, n_samp, m=2.2, E=0.0, periodic_y=True, seed=51000
    )
    print(f"  圆柱周期边界 W=4.0: G_cyl(sigma_0) = {cyl_s0_mean[8]:.5f}, G_cyl(sigma_z) = {cyl_sz_mean[8]:.5f}")
    print(f"  圆柱相变点   W=2.8: G_cyl(sigma_0) = {cyl_s0_mean[5]:.5f} (体能隙反转闭合峰)")

    # 保存原始统计结果供后续查表
    np.savez(
        out_dir / "stage4_data.npz",
        W_grid=W_grid,
        sigma_0=results["sigma_0"][0],
        sigma_z=results["sigma_z"][0],
        sigma_x=results["sigma_x"][0],
        sigma_y=results["sigma_y"][0],
        cyl_sigma_0=cyl_s0_mean,
        cyl_sigma_z=cyl_sz_mean,
    )

    # --- 绘图 ---
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.9), dpi=160)

    # (a) 四种无序的平均电导 <G>(W)
    ax = axes[0, 0]
    ax.errorbar(
        W_grid, results["sigma_0"][0], yerr=results["sigma_0"][1], fmt="o-", color="#1f77b4", lw=2.0, markersize=4.5, capsize=2.5, label="$\\sigma_0$ (对易: $[D,\\sigma_z]=0$)"
    )
    ax.errorbar(
        W_grid, results["sigma_z"][0], yerr=results["sigma_z"][1], fmt="s--", color="#ff7f0e", lw=2.0, markersize=4.5, capsize=2.5, label="$\\sigma_z$ (对易: $[D,\\sigma_z]=0$)"
    )
    ax.errorbar(
        W_grid, results["sigma_x"][0], yerr=results["sigma_x"][1], fmt="^-", color="#2ca02c", lw=1.8, markersize=4.5, capsize=2.5, label="$\\sigma_x$ (反对易: $\\{D,\\sigma_z\\}=0$)"
    )
    ax.errorbar(
        W_grid, results["sigma_y"][0], yerr=results["sigma_y"][1], fmt="v:", color="#9467bd", lw=1.8, markersize=4.5, capsize=2.5, label="$\\sigma_y$ (反对易: $\\{D,\\sigma_z\\}=0$)"
    )
    ax.axvline(2.50, color="#d62728", ls=":", lw=1.4, label="SCBA 预测起点 $W_c \\approx 2.50$")
    ax.axhline(1.0, color="#666666", ls=":", lw=1.0)
    ax.set_xlabel("无序全宽 $W$")
    ax.set_ylabel("平均电导 $\\langle G \\rangle\\ (e^2/h)$")
    ax.set_title(f"(a) 四种无序的电导曲线 ($m=2.2,\\ E_F=0,\\ {M_main}\\times{L_main}$)")
    ax.set_ylim(-0.05, 1.15)
    ax.legend(fontsize=8.0, loc="center right")
    ax.grid(True, alpha=0.25)

    # (b) 样本间电导涨落 std(G)：平台区涨落消失与相变峰
    ax = axes[0, 1]
    ax.plot(W_grid, results["sigma_0"][2], "o-", color="#1f77b4", lw=1.9, markersize=4.5, label="$\\sigma_0$: 样本标准差 $\\mathrm{std}(G)$")
    ax.plot(W_grid, results["sigma_z"][2], "s--", color="#ff7f0e", lw=1.9, markersize=4.5, label="$\\sigma_z$: 样本标准差 $\\mathrm{std}(G)$")
    ax.plot(W_grid, results["sigma_x"][2], "^-", color="#2ca02c", lw=1.6, markersize=4.0, label="$\\sigma_x$: 全程无涨落 ($G=0$)")
    ax.axvspan(3.4, 5.0, color="#e6f5ea", alpha=0.75, label="量子化 TAI 平台区 ($\\mathrm{std}\\to 0$)")
    ax.set_xlabel("无序全宽 $W$")
    ax.set_ylabel("电导标准差 $\\mathrm{std}(G)\\ (e^2/h)$")
    ax.set_title("(b) 电导涨落诊断：双相变峰夹着零涨落量子化平台")
    ax.legend(fontsize=8.0, loc="upper left")
    ax.grid(True, alpha=0.25)

    # (c) 不同尺寸 M = 16, 24, 36 的平台收敛
    ax = axes[1, 0]
    colors_m = {16: "#8c564b", 24: "#1f77b4", 36: "#d62728"}
    markers_m = {16: "^--", 24: "o-", 36: "s-"}
    for Mw in [16, 24, 36]:
        mg, eg = size_curves[Mw]
        ax.errorbar(
            W_size_grid, mg, yerr=eg, fmt=markers_m[Mw], color=colors_m[Mw], lw=1.9, markersize=4.5, capsize=2.5, label=f"$M={Mw},\\ L={3*Mw}$"
        )
    ax.axvline(2.50, color="#333333", ls=":", lw=1.3, label="SCBA $W_c \\approx 2.50$")
    ax.axhline(1.0, color="#666666", ls=":", lw=1.0)
    ax.set_xlabel("无序全宽 $W$")
    ax.set_ylabel("平均电导 $\\langle G \\rangle\\ (e^2/h)$")
    ax.set_title("(c) $\\sigma_0$ 无序下 TAI 平台的尺寸收敛 ($L=3M$)")
    ax.set_ylim(-0.05, 1.12)
    ax.legend(fontsize=8.5, loc="upper right")
    ax.grid(True, alpha=0.25)

    # (d) 条带 (有边界) vs 圆柱 (横向周期无边界) 判决对照
    ax = axes[1, 1]
    ax.plot(W_grid, results["sigma_0"][0], "o-", color="#1f77b4", lw=2.1, markersize=4.5, label="$\\sigma_0$ 开边界条带 (有边缘态)")
    ax.plot(W_grid, cyl_s0_mean, "o:", color="#1f77b4", lw=1.8, markersize=4.5, mfc="white", label="$\\sigma_0$ 周期圆柱 (缝合边缘 -> 平台消失)")
    ax.plot(W_grid, results["sigma_z"][0], "s--", color="#ff7f0e", lw=1.9, markersize=4.2, label="$\\sigma_z$ 开边界条带 (有边缘态)")
    ax.plot(W_grid, cyl_sz_mean, "s:", color="#ff7f0e", lw=1.8, markersize=4.2, mfc="white", label="$\\sigma_z$ 周期圆柱 (平台消失，强无序端残留体传导)")
    ax.set_xlabel("无序全宽 $W$")
    ax.set_ylabel("平均电导 $\\langle G \\rangle\\ (e^2/h)$")
    ax.set_title("(d) 条带对圆柱对照：铁证平台来自手性边缘态")
    ax.set_ylim(-0.05, 1.15)
    ax.legend(fontsize=7.8, loc="center right")
    ax.grid(True, alpha=0.25)

    fig.tight_layout()
    png_path = out_dir / "stage4_tai_cylinder.png"
    pdf_path = out_dir / "fig4_tai_cylinder.pdf"
    fig.savefig(png_path)
    fig.savefig(pdf_path)
    print(f"\n图像已保存至: {png_path} 与 {pdf_path}")


if __name__ == "__main__":
    main()
