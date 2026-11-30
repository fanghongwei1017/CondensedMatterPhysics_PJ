"""
第五阶段本地验证实验：文献基准对标与强无序端 sigma_0 (A类) vs sigma_z (D类) 的分道扬镳
验证目标：
1. 文献基准复现 (m = -1, sigma_0 无序)：不同正方形尺寸 (M x M, M = 16, 24, 36) 的电导曲线在 W_c ≈ 6.0 附近交叉，
   验证整数量子霍尔/陈绝缘体到安德森绝缘体的临界标度不变点。
2. 强无序端电导统计分布检验：展示强无序下 ln G 近似服从正态分布（而 G 跨多个数量级长尾偏斜），
   从数据上说明为何必须采用典型电导 G_typ = exp(<ln G>)。
3. 强无序尺寸标度 (m = 2.2, E_F = 0, L = 3M)：
   - sigma_0 (W = 8.5)：G_typ 随 M 指数衰减（A 类安德森局域化）；
   - sigma_z (W = 8.5)：G_typ 在 E_F = 0 随 M 增大/保持退局域（D 类对称点反常行为）；
   - sigma_z (W = 14.5)：更强无序下最终也随 M 指数局域化（证实并非永久金属）。
4. 费米能敏感性实验 (E_F = 0, 1e-4, 1e-3, 1e-2, 5e-2)：
   验证 sigma_z 仅在 E_F = 0 对称点退局域，稍微偏离零能即雪崩式暴跌几个数量级；而 sigma_0 对 E_F 不敏感。
"""

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

from stage3_rgf_instrument import (
    sigma_0,
    sigma_z,
    build_slice_clean,
    build_inter_slice_hopping,
    compute_lead_self_energies,
)
from stage4_tai_and_cylinder import fast_rgf_conductance

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


def sample_conductances(
    W: float,
    D_mat: np.ndarray,
    M: int,
    L: int,
    n_samples: int,
    m: float = 2.2,
    E: float = 0.0,
    m_lead: float = 2.0,
    u_lead: float = -1.0,
    periodic_y: bool = False,
    seed: int = 12345,
    eta_sample: float = 1e-8,
) -> np.ndarray:
    """采集 n_samples 个独立无序样本的电导数组。"""
    H_clean_col = build_slice_clean(M, m=m, u0=0.0, periodic_y=periodic_y)
    Vx = build_inter_slice_hopping(M)
    Vx_dag = Vx.conj().T
    SigL, SigR, _ = compute_lead_self_energies(
        E=E, M=M, m_lead=m_lead, u_lead=u_lead, periodic_y=periodic_y, eta_lead=1e-11
    )
    Gamma_L = 1.0j * (SigL - SigL.conj().T)
    Gamma_R = 1.0j * (SigR - SigR.conj().T)

    rng = np.random.default_rng(seed)
    vals = np.zeros(n_samples)
    for s in range(n_samples):
        V_dis = rng.uniform(-0.5 * W, 0.5 * W, size=(L, M))
        g = fast_rgf_conductance(
            E, H_clean_col, Vx, Vx_dag, V_dis, D_mat, SigL, SigR, Gamma_L, Gamma_R, eta_sample=eta_sample
        )
        vals[s] = max(g, 1e-45)
    return vals


def typical_and_err(vals: np.ndarray) -> tuple[float, float, float]:
    """返回 (典型值 exp(<ln G>), 对数空间标准误对应的乘性上下界因子, 中位数)。"""
    ln_g = np.log(vals)
    mean_ln = float(np.mean(ln_g))
    se_ln = float(np.std(ln_g, ddof=1) / np.sqrt(len(vals)))
    g_typ = float(np.exp(mean_ln))
    g_med = float(np.median(vals))
    return g_typ, se_ln, g_med


def main():
    out_dir = Path(__file__).resolve().parent

    # --- 实验 1：文献基准 m = -1, sigma_0 无序临界交叉点 W_c ≈ 6.0 ---
    print("=== 实验 1：文献基准复现 (m = -1, sigma_0, 正方形条带 M x M 临界交叉) ===")
    W_bench = np.array([4.5, 5.2, 5.6, 6.0, 6.4, 6.8, 7.5])
    bench_sizes = [16, 24, 36]
    bench_curves = {}
    for Mw in bench_sizes:
        ns = 64 if Mw <= 24 else 40
        means = np.zeros(len(W_bench))
        errs = np.zeros(len(W_bench))
        for iw, W in enumerate(W_bench):
            vals = sample_conductances(
                W, sigma_0, Mw, Mw, ns, m=-1.0, E=0.0, m_lead=-2.0, u_lead=-1.0, seed=70000 + Mw * 100 + iw
            )
            means[iw] = np.mean(vals)
            errs[iw] = np.std(vals, ddof=1) / np.sqrt(ns)
        bench_curves[Mw] = (means, errs)
        print(f"  M={Mw:2d}: <G>(W=5.6)={means[2]:.3f}, <G>(W=6.0)={means[3]:.3f}, <G>(W=6.4)={means[4]:.3f}")

    # --- 实验 2：强无序端 ln G 统计分布对比 (W = 8.0, M = 24, L = 72) ---
    print("\n=== 实验 2：强无序电导分布采样 (W = 8.0, M = 24, L = 72, N = 120) ===")
    dist_s0 = sample_conductances(8.0, sigma_0, 24, 72, 120, m=2.2, E=0.0, seed=81001)
    dist_sz = sample_conductances(8.0, sigma_z, 24, 72, 120, m=2.2, E=0.0, seed=82002)
    typ_s0, _, med_s0 = typical_and_err(dist_s0)
    typ_sz, _, med_sz = typical_and_err(dist_sz)
    print(f"  sigma_0 (W=8.0): 算术均值={np.mean(dist_s0):.4e}, 中位数={med_s0:.4e}, 典型值={typ_s0:.4e}")
    print(f"  sigma_z (W=8.0): 算术均值={np.mean(dist_sz):.4e}, 中位数={med_sz:.4e}, 典型值={typ_sz:.4e}")

    # --- 实验 3：强无序端典型电导随尺寸 M 的标度趋势 (L = 3M, E_F = 0) ---
    print("\n=== 实验 3：强无序典型电导尺寸依赖 G_typ(M) (E_F = 0, L = 3M) ===")
    M_scale = np.array([12, 18, 24, 32, 40])
    cases = [
        ("sigma_0_W8.5", 8.5, sigma_0, 91000),
        ("sigma_z_W8.5", 8.5, sigma_z, 92000),
        ("sigma_z_W14.5", 14.5, sigma_z, 93000),
    ]
    scale_res = {}
    for label, Wv, Dm, base_seed in cases:
        g_typs = np.zeros(len(M_scale))
        se_lns = np.zeros(len(M_scale))
        for im, Mw in enumerate(M_scale):
            ns = 80 if Mw <= 24 else 48
            vals = sample_conductances(Wv, Dm, int(Mw), int(3 * Mw), ns, m=2.2, E=0.0, seed=base_seed + int(Mw))
            gt, seln, _ = typical_and_err(vals)
            g_typs[im] = gt
            se_lns[im] = seln
        scale_res[label] = (g_typs, se_lns)
        print(f"  {label:14s}: M=12 -> {g_typs[0]:.3e} | M=24 -> {g_typs[2]:.3e} | M=40 -> {g_typs[4]:.3e}")

    # --- 实验 4：费米能微调敏感性实验 (M = 28, L = 84) ---
    print("\n=== 实验 4：费米能敏感性对比 G_typ(E_F) (M = 28, L = 84) ===")
    EF_list = np.array([0.0, 1e-4, 1e-3, 1e-2, 5e-2])
    ef_cases = [
        ("sigma_0_W7.0", 7.0, sigma_0, 95000),
        ("sigma_z_W7.0", 7.0, sigma_z, 96000),
        ("sigma_z_W8.5", 8.5, sigma_z, 97000),
    ]
    ef_res = {}
    for label, Wv, Dm, base_seed in ef_cases:
        g_typs = np.zeros(len(EF_list))
        se_lns = np.zeros(len(EF_list))
        for ie, ef in enumerate(EF_list):
            vals = sample_conductances(Wv, Dm, 28, 84, 56, m=2.2, E=float(ef), seed=base_seed + ie * 17)
            gt, seln, _ = typical_and_err(vals)
            g_typs[ie] = gt
            se_lns[ie] = seln
        ef_res[label] = (g_typs, se_lns)
        print(
            f"  {label:13s}: E_F=0 -> {g_typs[0]:.3e} | E_F=1e-3 -> {g_typs[2]:.3e} | E_F=5e-2 -> {g_typs[4]:.3e}"
        )

    np.savez(
        out_dir / "stage5_data.npz",
        W_bench=W_bench,
        M_scale=M_scale,
        EF_list=EF_list,
        s0_W85=scale_res["sigma_0_W8.5"][0],
        sz_W85=scale_res["sigma_z_W8.5"][0],
        sz_W145=scale_res["sigma_z_W14.5"][0],
        ef_s0_W70=ef_res["sigma_0_W7.0"][0],
        ef_sz_W70=ef_res["sigma_z_W7.0"][0],
        ef_sz_W85=ef_res["sigma_z_W8.5"][0],
    )

    # --- 绘图 ---
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.9), dpi=160)

    # (a) 文献基准 m = -1 量子霍尔型临界点交叉
    ax = axes[0, 0]
    cols_b = {16: "#2ca02c", 24: "#1f77b4", 36: "#d62728"}
    mk_b = {16: "^--", 24: "o-", 36: "s-"}
    for Mw in bench_sizes:
        mg, eg = bench_curves[Mw]
        ax.errorbar(W_bench, mg, yerr=eg, fmt=mk_b[Mw], color=cols_b[Mw], lw=1.9, markersize=4.5, capsize=2.5, label=f"$M\\times M = {Mw}\\times{Mw}$")
    ax.axvline(6.01, color="#444444", ls=":", lw=1.4, label="文献基准 $W_c = 6.01$")
    ax.set_xlabel("无序全宽 $W$")
    ax.set_ylabel("平均电导 $\\langle G \\rangle\\ (e^2/h)$")
    ax.set_title("(a) 文献基准验证：$m=-1,\\ \\sigma_0$ 无序临界交叉")
    ax.legend(fontsize=8.3, loc="upper right")
    ax.grid(True, alpha=0.25)

    # (b) 强无序端 ln G 直方图对比：为何要用典型电导 exp(<ln G>)
    ax = axes[0, 1]
    ax.hist(np.log10(dist_s0), bins=16, alpha=0.65, color="#1f77b4", edgecolor="white", label=f"$\\sigma_0$ ($W=8.0$): $G_{{\\mathrm{{typ}}}}={typ_s0:.1e}$")
    ax.hist(np.log10(dist_sz), bins=16, alpha=0.65, color="#ff7f0e", edgecolor="white", label=f"$\\sigma_z$ ($W=8.0$): $G_{{\\mathrm{{typ}}}}={typ_sz:.2f}$")
    ax.axvline(np.log10(typ_s0), color="#0d4a7a", ls="--", lw=1.8)
    ax.axvline(np.log10(typ_sz), color="#b85400", ls="--", lw=1.8)
    ax.set_xlabel("$\\log_{10} G$ (单位 $e^2/h$)")
    ax.set_ylabel("样本频数 ($N=120$)")
    ax.set_title("(b) 强无序对数电导分布 ($m=2.2,\\ E_F=0,\\ 24\\times 72$)")
    ax.legend(fontsize=8.2, loc="upper left")
    ax.grid(True, alpha=0.25)

    # (c) 强无序尺寸标度：A类局域化 vs D类零能退局域 vs 超强无序再局域
    ax = axes[1, 0]
    # 单独画双轴或聚焦 W=8.5 并在图注标明 W=14.5，或者对数坐标画三条线
    gt_s0, se_s0 = scale_res["sigma_0_W8.5"]
    gt_sz, se_sz = scale_res["sigma_z_W8.5"]
    gt_sz_hi, _ = scale_res["sigma_z_W14.5"]

    ax.semilogy(M_scale, gt_sz, "s-", color="#ff7f0e", lw=2.2, markersize=5.5, label="$\\sigma_z,\\ W=8.5$ (D类 $E_F=0$: 随尺寸增大)")
    ax.semilogy(M_scale, gt_s0, "o-", color="#1f77b4", lw=2.2, markersize=5.5, label="$\\sigma_0,\\ W=8.5$ (A类: 随尺寸指数衰减)")
    # 将 W=14.5 也画在同一对数轴或内嵌文字说明：由于 1e-25 跨度大，用次坐标轴清晰展示两者的指数斜率！
    ax2 = ax.twinx()
    ax2.semilogy(M_scale, gt_sz_hi, "d:", color="#d62728", lw=1.9, markersize=5.0, label="$\\sigma_z,\\ W=14.5$ (超强无序最终局域, 右轴)")
    ax2.set_ylabel("$W=14.5$ 典型电导 (右对数轴)", color="#d62728", fontsize=9)
    ax2.tick_params(axis="y", labelcolor="#d62728")

    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, fontsize=7.6, loc="upper right", bbox_to_anchor=(0.99, 0.82), framealpha=0.9)
    ax.set_xlabel("条带宽度 $M$ (固定长宽比 $L = 3M$)")
    ax.set_ylabel("$W=8.5$ 典型电导 $G_{\\mathrm{typ}} = \\exp\\langle\\ln G\\rangle$", color="#222222")
    ax.set_title("(c) 强无序端尺寸依赖 ($m=2.2,\\ E_F=0$)")
    ax.grid(True, alpha=0.25)

    # (d) 费米能微调敏感性：锁定粒子-空穴对称点 E_F = 0 的保护本质
    ax = axes[1, 1]
    x_pos = np.arange(len(EF_list))
    x_labels = ["$0$", "$10^{-4}$", "$10^{-3}$", "$10^{-2}$", "$5\\!\\times\\!10^{-2}$"]
    ax.semilogy(x_pos, ef_res["sigma_0_W7.0"][0], "o-", color="#1f77b4", lw=2.1, markersize=5.5, label="$\\sigma_0,\\ W=7.0$ (A类: 对 $E_F$ 不敏感)")
    ax.semilogy(x_pos, ef_res["sigma_z_W7.0"][0], "s--", color="#ff7f0e", lw=2.1, markersize=5.5, label="$\\sigma_z,\\ W=7.0$ (偏离 $0$ 即骤降)")
    ax.semilogy(x_pos, ef_res["sigma_z_W8.5"][0], "d-", color="#d62728", lw=2.1, markersize=5.5, label="$\\sigma_z,\\ W=8.5$ (偏离 $0$ 暴跌近 4 个数量级)")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(x_labels)
    ax.set_xlabel("费米能级 $E_F$")
    ax.set_ylabel("典型电导 $G_{\\mathrm{typ}}\\ (e^2/h)$")
    ax.set_title("(d) 费米能敏感性对照 ($28\\times 84$：对称点退局域铁证)")
    ax.legend(fontsize=7.9, loc="lower left")
    ax.grid(True, alpha=0.25)

    fig.tight_layout()
    png_path = out_dir / "stage5_strong_disorder.png"
    pdf_path = out_dir / "fig5_strong_disorder.pdf"
    fig.savefig(png_path)
    fig.savefig(pdf_path)
    print(f"\n图像已保存至: {png_path} 与 {pdf_path}")


if __name__ == "__main__":
    main()
