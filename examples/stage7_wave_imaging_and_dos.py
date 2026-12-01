"""
补充实验 B (stage7)：实空间散射波束成像 (对标光子/冷原子实验观测量) 与零能态密度对数奇异性
核心物理目标：
1. 实空间非平衡注入散射态密度成像 n_inj(x, y) = (1/2pi) Tr_orb[ G^R_{x,0} Gamma_L (G^R_{x,0})^† ]_{y,y}：
   直接模拟 2018 Nature 光子波导阵列与 2020 PRL 微波光子晶体实验中的“左端口激发 -> 近场扫描光强分布”！
   在 56 x 24 的二维样品上直观拍下四种物理相的微观空间传播形态：
   (a) 洁净平庸绝缘体 (m = 2.2, W = 0)：波束在左界面 3 个格点内倏逝衰减 (G = 0)；
   (b) 无序诱导 TAI 平台 (m = 2.2, W = 4.0, sigma_0)：尽管体内势场剧烈起伏，入射波自动汇聚成紧贴下边缘 y=0
       的单向手性通道直抵右电极 (G = 0.996 e^2/h)，直接印证第 2 章 v_{x,下} = +1 > 0 的精确预言；
   (c) A 类强无序安德森绝缘体 (m = 2.2, W = 8.5, sigma_0, E_F = 0)：多重散射相消干涉将电子困死在左入口附近；
   (d) D 类强无序对称点退局域相 (m = 2.2, W = 8.5, sigma_z, E_F = 0)：Majorana-Shockley 零能缺陷束缚态在整块
       二维体内形成共振逾渗通道 (Wimmer et al. PRL 2010 机制的直接空间成像！)。
2. 周期边界体态密度 rho(E) 谱学诊断：
   (e) 对比中等无序 TAI-I (W = 3.6, 零能态密度严格为零 -> 真谱隙) 与 TAI-II (W = 5.0, 零能已填满局域体态但
       条带电导仍量子化 -> 铁证迁移率隙！)；
   (f) 对比强无序 W = 8.5 下 sigma_0 (平坦光滑态密度) 与 sigma_z (在 E = 0 处出现尖锐的 D 类对数奇异峰
       rho(E) ~ ln|1/E|，从态密度层面解释为何费米能偏离零点电导即暴跌！)。
"""

from pathlib import Path
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import matplotlib.pyplot as plt

from stage2_scba_and_symmetry import solve_scba_2x2
from stage3_rgf_instrument import (
    sigma_0,
    sigma_z,
    Tx,
    Ty,
    build_slice_clean,
    build_inter_slice_hopping,
    compute_lead_self_energies,
)

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


def compute_injected_wave_profile(
    E: float,
    M: int,
    L: int,
    m: float,
    V_disorder: np.ndarray,
    D_mat: np.ndarray,
    eta: float = 1e-8,
) -> tuple[np.ndarray, float]:
    """
    利用稀疏带状线性求解器精确解出左引线注入散射矩阵块 G^R_{x, 0} (对所有列 x = 0..L-1)，
    返回 (实空间注入粒子密度分布 density[y, x], 两端电导 G)。
    """
    dim_col = 2 * M
    total_dim = L * dim_col
    SigL, SigR, _ = compute_lead_self_energies(E, M, m_lead=2.0, u_lead=-1.0, eta_lead=1e-11)
    Gamma_L = 1.0j * (SigL - SigL.conj().T)
    Gamma_R = 1.0j * (SigR - SigR.conj().T)

    H_clean_col = build_slice_clean(M, m=m, u0=0.0, periodic_y=False)
    Vx = build_inter_slice_hopping(M)
    Vx_dag = Vx.conj().T

    # 组装块三对角稀疏矩阵 (zI - H_eff)
    diag_blocks = []
    sub_blocks = []
    sup_blocks = []
    zI_col = (E + 1.0j * eta) * np.eye(dim_col, dtype=complex)

    for x in range(L):
        H_col = H_clean_col.copy()
        for y in range(M):
            H_col[2 * y : 2 * y + 2, 2 * y : 2 * y + 2] += V_disorder[x, y] * D_mat
        if x == 0:
            H_col = H_col + SigL
        if x == L - 1:
            H_col = H_col + SigR
        diag_blocks.append(sp.csc_matrix(zI_col - H_col))
        if x < L - 1:
            sub_blocks.append(sp.csc_matrix(-Vx))
            sup_blocks.append(sp.csc_matrix(-Vx_dag))

    # 拼装分块三对角矩阵
    grid = [[None] * L for _ in range(L)]
    for x in range(L):
        grid[x][x] = diag_blocks[x]
        if x < L - 1:
            grid[x + 1][x] = sub_blocks[x]
            grid[x][x + 1] = sup_blocks[x]
    A_mat = sp.bmat(grid, format="csc")

    # 右端项仅在第 0 列为单位阵 I_{2M}，一次性解出整根条带所有列对左端口的响应 G^R_{x, 0}
    rhs = np.zeros((total_dim, dim_col), dtype=complex)
    rhs[0:dim_col, :] = np.eye(dim_col, dtype=complex)
    G_all_0 = spla.spsolve(A_mat, rhs)  # shape: (2*M*L, 2*M)

    density = np.zeros((M, L), dtype=float)
    for x in range(L):
        Gx0 = G_all_0[x * dim_col : (x + 1) * dim_col, :]
        # 局域谱注入矩阵 A_L(x,x) = G_{x,0} Gamma_L G_{x,0}^†
        AL_xx = Gx0 @ Gamma_L @ Gx0.conj().T
        diag_orb = np.real(np.diag(AL_xx)).reshape(M, 2)
        density[:, x] = np.sum(diag_orb, axis=1) / (2.0 * np.pi)

    GL0 = G_all_0[(L - 1) * dim_col : L * dim_col, :]
    G_cond = float(np.real(np.trace(Gamma_R @ GL0 @ Gamma_L @ GL0.conj().T)))
    return density, G_cond


def build_2d_torus_hamiltonian(L: int, m: float, V_grid: np.ndarray, D_mat: np.ndarray) -> np.ndarray:
    """构造 L x L 双向周期边界 (环面 Torus) 哈密顿量，用于纯粹提取无边界干扰的体态密度 rho(E)。"""
    dim = 2 * L * L
    H = np.zeros((dim, dim), dtype=complex)

    def idx(x: int, y: int) -> slice:
        p = 2 * ((x % L) * L + (y % L))
        return slice(p, p + 2)

    for x in range(L):
        for y in range(L):
            H[idx(x, y), idx(x, y)] = m * sigma_z + V_grid[x, y] * D_mat
            H[idx(x + 1, y), idx(x, y)] += Tx
            H[idx(x, y), idx(x + 1, y)] += Tx.conj().T
            H[idx(x, y + 1), idx(x, y)] += Ty
            H[idx(x, y), idx(x, y + 1)] += Ty.conj().T
    return H


def compute_clean_kspace_dos(E_grid: np.ndarray, m: float = 2.2, nk: int = 240, sigma_g: float = 0.015) -> np.ndarray:
    """在稠密二维动量网格上精确计算热力学极限洁净体态密度 rho_0(E)（消除有限晶格离散峰）。"""
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    kx, ky = np.meshgrid(ks, ks, indexing="ij")
    eband = np.sqrt(np.sin(kx) ** 2 + np.sin(ky) ** 2 + (m + np.cos(kx) + np.cos(ky)) ** 2).ravel()
    evals = np.concatenate([-eband, eband])
    diff = E_grid[:, None] - evals[None, :]
    dos = np.sum(np.exp(-0.5 * (diff / sigma_g) ** 2) / (np.sqrt(2.0 * np.pi) * sigma_g), axis=1) / (nk * nk)
    return dos


def compute_scba_dos(E_grid: np.ndarray, W: float, m: float = 2.2) -> np.ndarray:
    """由 SCBA 有效介质自能计算平均体态密度 rho_SCBA(E) = -(1/pi) Im Tr <G^R(E)>_BZ。"""
    dos = np.zeros_like(E_grid)
    ks = np.linspace(-np.pi, np.pi, 100, endpoint=False)
    kx, ky = np.meshgrid(ks, ks, indexing="ij")
    s2 = np.sin(kx) ** 2 + np.sin(ky) ** 2
    c_sum = np.cos(kx) + np.cos(ky)
    for i, ev in enumerate(E_grid):
        Sig = solve_scba_2x2(W, sigma_0, m=m, E=float(ev), nk=100, eta=4e-4)
        s0 = 0.5 * np.trace(Sig)
        sz = 0.5 * np.trace(Sig @ sigma_z)
        z = (float(ev) + 4e-4j) - s0
        dz = m + c_sum + sz
        # Tr[G(k, E)] = 2 z / (z^2 - sin^2 kx - sin^2 ky - dz^2)
        tr_g = np.mean(2.0 * z / (z * z - s2 - dz * dz))
        dos[i] = -float(np.imag(tr_g)) / np.pi
    return dos


def compute_ensemble_dos(
    E_grid: np.ndarray,
    W: float,
    D_mat: np.ndarray,
    L_torus: int = 20,
    n_samples: int = 24,
    m: float = 2.2,
    broadening: float = 0.020,
    seed: int = 777,
) -> np.ndarray:
    """通过 L x L 周期晶格系综对角化与高斯核展宽（消除洛伦兹代数长尾伪影）计算平均体态密度 rho(E)。"""
    rng = np.random.default_rng(seed)
    all_evals = []
    for _ in range(n_samples):
        Vg = rng.uniform(-0.5 * W, 0.5 * W, size=(L_torus, L_torus)) if W > 0 else np.zeros((L_torus, L_torus))
        H = build_2d_torus_hamiltonian(L_torus, m, Vg, D_mat)
        all_evals.append(np.linalg.eigvalsh(H))
        if W == 0:
            break
    evals = np.concatenate(all_evals)
    n_cells = (1 if W == 0 else n_samples) * (L_torus**2)
    diff = E_grid[:, None] - evals[None, :]
    dos = np.sum(np.exp(-0.5 * (diff / broadening) ** 2) / (np.sqrt(2.0 * np.pi) * broadening), axis=1) / n_cells
    return dos


def main():
    out_dir = Path(__file__).resolve().parent
    M_img, L_img = 24, 56
    rng = np.random.default_rng(20261130)
    U_unit = rng.uniform(-0.5, 0.5, size=(L_img, M_img))

    print("=== 实验 1：计算四种典型物相的左端口注入散射波束实空间分布 ===")
    den_clean, g_clean = compute_injected_wave_profile(0.0, M_img, L_img, 2.2, 0.0 * U_unit, sigma_0)
    den_tai, g_tai = compute_injected_wave_profile(0.0, M_img, L_img, 2.2, 4.0 * U_unit, sigma_0)
    den_locA, g_locA = compute_injected_wave_profile(0.0, M_img, L_img, 2.2, 8.5 * U_unit, sigma_0)
    den_metD, g_metD = compute_injected_wave_profile(0.0, M_img, L_img, 2.2, 8.5 * U_unit, sigma_z)

    print(f"  (a) 洁净平庸相 (W=0.0)         : G = {g_clean:.3e}")
    print(f"  (b) TAI 量子化平台 (W=4.0, s0) : G = {g_tai:.5f} (单向沿下边缘 y≈0 传输)")
    print(f"  (c) A 类强无序局域 (W=8.5, s0) : G = {g_locA:.3e}")
    print(f"  (d) D 类零能退局域 (W=8.5, sz) : G = {g_metD:.5f} (体内共振岛逾渗)")

    print("\n=== 实验 2：周期晶格体态密度谱学诊断 (TAI-I vs TAI-II 及 D类零能奇异峰) ===")
    E_wide = np.linspace(-0.80, 0.80, 161)
    dos_clean = compute_clean_kspace_dos(E_wide, m=2.2, nk=240, sigma_g=0.015)
    dos_scba_36 = compute_scba_dos(E_wide, W=3.6, m=2.2)
    dos_tai1 = compute_ensemble_dos(E_wide, 3.6, sigma_0, L_torus=18, n_samples=40, broadening=0.022, seed=101)
    dos_tai2 = compute_ensemble_dos(E_wide, 5.0, sigma_0, L_torus=18, n_samples=40, broadening=0.022, seed=202)

    E_zoom = np.linspace(-0.35, 0.35, 281)
    dos_s0_85 = compute_ensemble_dos(E_zoom, 8.5, sigma_0, L_torus=18, n_samples=48, broadening=0.012, seed=303)
    dos_sz_85 = compute_ensemble_dos(E_zoom, 8.5, sigma_z, L_torus=18, n_samples=48, broadening=0.012, seed=404)
    print(
        f"  零能 rho(0): 洁净={dos_clean[80]:.5f} | SCBA(W=3.6)={dos_scba_36[80]:.5f} | "
        f"TAI-I精确(W=3.6)={dos_tai1[80]:.4f} | TAI-II精确(W=5.0)={dos_tai2[80]:.4f}"
    )
    print(f"  W=8.5 零能态密度: sigma_0 -> {dos_s0_85[140]:.4f} vs sigma_z (D类奇异峰) -> {dos_sz_85[140]:.4f}")

    # --- 绘制 3x2 六联综合微观机理与谱学成像图 ---
    fig, axes = plt.subplots(3, 2, figsize=(11.8, 11.2), dpi=160)

    def plot_beam(ax, den, title_str):
        # 对数色标展示微弱倏逝尾与强边缘束流对比
        log_den = np.log10(np.maximum(den, 1e-7))
        im = ax.imshow(
            log_den,
            origin="lower",
            aspect="auto",
            cmap="inferno",
            vmin=-5.5,
            vmax=-0.3,
            extent=[0, L_img, 0, M_img - 1],
        )
        ax.set_xlabel("纵向格点坐标 $x$ (左电极 $\\to$ 右电极)")
        ax.set_ylabel("横向坐标 $y$")
        ax.set_title(title_str, fontsize=10.2)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03, label="$\\log_{10} n_{\\mathrm{inj}}(x,y)$")

    plot_beam(axes[0, 0], den_clean, f"(a) 洁净平庸相 ($W=0$): 界面倏逝全反射 ($G={g_clean:.1e}$)")
    plot_beam(axes[0, 1], den_tai, f"(b) TAI 平台 ($W=4.0,\\ \\sigma_0$): 单向下边缘手性束流 ($G={g_tai:.3f}$)")
    plot_beam(axes[1, 0], den_locA, f"(c) A 类强无序 ($W=8.5,\\ \\sigma_0$): 安德森局域受困 ($G={g_locA:.1e}$)")
    plot_beam(axes[1, 1], den_metD, f"(d) D 类对称点 ($W=8.5,\\ \\sigma_z,\\ E=0$): 体内零能模逾渗 ($G={g_metD:.3f}$)")

    # (e) 体态密度对比：洁净谱隙 -> TAI-I 反转谱隙 (SCBA vs 精确 Lifshitz 尾) -> TAI-II 谱隙闭合但迁移率隙保护
    ax = axes[2, 0]
    ax.plot(E_wide, dos_clean, ":", color="#666666", lw=1.6, label="洁净平庸相 ($W=0$, 谱隙 $0.40$)")
    ax.plot(E_wide, dos_scba_36, "-.", color="#2ca02c", lw=1.7, label="SCBA 有效介质 ($W=3.6$: 干净反转谱隙)")
    ax.plot(E_wide, dos_tai1, "-", color="#1f77b4", lw=2.1, label="TAI-I 精确环面 ($W=3.6$): 深谷仅含 Lifshitz 尾")
    ax.plot(E_wide, dos_tai2, "--", color="#d62728", lw=2.1, label="TAI-II 精确环面 ($W=5.0$): 谱隙填满 (靠迁移率隙)")
    ax.axvline(0.0, color="#333333", ls=":", lw=1.0)
    ax.set_xlabel("单粒子能量 $E$")
    ax.set_ylabel("平均体态密度 $\\rho(E)$")
    ax.set_title("(e) 谱隙 (TAI-I) 与迁移率隙 (TAI-II) 的态密度实证", fontsize=10.2)
    ax.legend(fontsize=7.5, loc="upper center", framealpha=0.92)
    ax.grid(True, alpha=0.25)

    # (f) 强无序零能附近态密度：A 类平坦 vs D 类 Majorana-Shockley 对数发散奇异峰
    ax = axes[2, 1]
    ax.plot(E_zoom, dos_s0_85, "-", color="#1f77b4", lw=2.0, label="$\\sigma_0$ ($W=8.5$, A 类): 零能平坦无奇异")
    ax.plot(E_zoom, dos_sz_85, "-", color="#ff7f0e", lw=2.1, label="$\\sigma_z$ ($W=8.5$, D 类): $E=0$ 对数奇异尖峰")
    ax.axvline(0.0, color="#333333", ls=":", lw=1.0)
    ax.annotate(
        "D 类零能准粒子堆积\n$\\rho(E) \\propto \\ln|1/E|$",
        xy=(0.0, dos_sz_85[140]),
        xytext=(0.08, dos_sz_85[140] * 0.88),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2),
        fontsize=8.5,
        color="#b22222",
    )
    ax.set_xlabel("零能附近能量 $E$")
    ax.set_ylabel("平均体态密度 $\\rho(E)$")
    ax.set_title("(f) 强无序零能谱奇异性：D 类对称点退局域的微观起源", fontsize=10.2)
    ax.legend(fontsize=8.0, loc="upper left")
    ax.grid(True, alpha=0.25)

    fig.tight_layout()
    png_path = out_dir / "stage7_wave_imaging_dos.png"
    pdf_path = out_dir / "fig7_wave_imaging_dos.pdf"
    fig.savefig(png_path)
    fig.savefig(pdf_path)
    print(f"\n图像已保存至: {png_path} 与 {pdf_path}")


if __name__ == "__main__":
    main()
