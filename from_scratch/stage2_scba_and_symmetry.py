"""
第二阶段本地验证实验：四种 Pauli 无序的自洽玻恩近似 (SCBA) 与粒子-空穴对称性检验
验证目标：
1. 直接从 2x2 矩阵定义出发，独立求解四种无序 D ∈ {sigma_0, sigma_z, sigma_x, sigma_y} 的 SCBA 自能方程，
   不预先假设对易合并，让数值直接验证：
   - sigma_0 与 sigma_z 的自能逐位相同，有效质量 m_bar 随 W 减小并在 W_c ≈ 2.50 处越过 m_bar = 2；
   - sigma_x 与 sigma_y 的自能逐位相同，有效质量 m_bar 随 W 增大，永不反转；
   - 一阶玻恩积分 I(2.2) ≈ 0.4080，一阶临界点 W_c^(1) ≈ 2.425。
2. 构造有限尺寸 L x L 实空间含无序晶格哈密顿量，直接验证非微扰粒子-空穴对称性：
   C H* C^{-1} = sigma_x H* sigma_x = -H
   证明只有 D = sigma_z 严格保持正负能谱成对对称 (D 类)，其余三种均破缺为 A 类。
"""

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

sigma_0 = np.array([[1.0, 0.0], [0.0, 1.0]], dtype=complex)
sigma_x = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
sigma_y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
sigma_z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)

DISORDER_MATRICES = {
    "sigma_0": sigma_0,
    "sigma_z": sigma_z,
    "sigma_x": sigma_x,
    "sigma_y": sigma_y,
}

Tx = 0.5 * (sigma_z + 1.0j * sigma_x)
Ty = 0.5 * (sigma_z + 1.0j * sigma_y)


def compute_born_integral(m: float, nk: int = 200) -> float:
    """计算一阶玻恩积分 I(m) = < d_z(k) / |d(k)|^2 >_BZ"""
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    dx = np.sin(KX)
    dy = np.sin(KY)
    dz = m + np.cos(KX) + np.cos(KY)
    d2 = dx**2 + dy**2 + dz**2
    return float(np.mean(dz / d2))


def solve_scba_2x2(
    W: float,
    D_mat: np.ndarray,
    m: float = 2.2,
    E: float = 0.0,
    nk: int = 160,
    eta: float = 1e-4,
    mix: float = 0.4,
    tol: float = 1e-10,
    max_iter: int = 800,
) -> np.ndarray:
    """
    不作任何分量消除假设，直接对 2x2 自能矩阵 Sigma 进行混合不动点迭代：
    Sigma = (W^2 / 12) * (1 / N_k^2) * sum_k D [ (E + i*eta)*I - H_0(k) - Sigma ]^{-1} D
    利用 2x2 矩阵解析求逆加速网格求和。
    """
    if W == 0.0:
        return np.zeros((2, 2), dtype=complex)

    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    dx = np.sin(KX)
    dy = np.sin(KY)
    dz0 = m + np.cos(KX) + np.cos(KY)

    # 初始猜测给微小负虚部，帮助能隙闭合后正确选出推迟格林函数分支
    Sigma = -1e-3j * sigma_0
    prefactor = (W**2) / 12.0

    for _ in range(max_iter):
        # 将当前 Sigma 分解到 Pauli 基底: Sigma = s0*I + sx*sigma_x + sy*sigma_y + sz*sigma_z
        s0 = 0.5 * np.trace(Sigma)
        sx = 0.5 * np.trace(Sigma @ sigma_x)
        sy = 0.5 * np.trace(Sigma @ sigma_y)
        sz = 0.5 * np.trace(Sigma @ sigma_z)

        # (E + i*eta)I - H_0(k) - Sigma = z*I - Dx*sigma_x - Dy*sigma_y - Dz*sigma_z
        z = (E + 1.0j * eta) - s0
        Dx = dx + sx
        Dy = dy + sy
        Dz = dz0 + sz

        denom = z**2 - (Dx**2 + Dy**2 + Dz**2)
        g0 = np.mean(z / denom)
        gx = np.mean(Dx / denom)
        gy = np.mean(Dy / denom)
        gz = np.mean(Dz / denom)

        G_avg = g0 * sigma_0 + gx * sigma_x + gy * sigma_y + gz * sigma_z
        Sigma_new = prefactor * (D_mat @ G_avg @ D_mat)

        if np.max(np.abs(Sigma_new - Sigma)) < tol:
            Sigma = Sigma_new
            break
        Sigma = (1.0 - mix) * Sigma + mix * Sigma_new

    return Sigma


def build_2d_open_hamiltonian(L: int, m: float, V_grid: np.ndarray, D_mat: np.ndarray) -> np.ndarray:
    """构造 L x L 开边界实空间哈密顿量，用于检验单个无序样本的粒子-空穴对称性。"""
    dim = 2 * L * L
    H = np.zeros((dim, dim), dtype=complex)

    def idx(x: int, y: int) -> slice:
        p = 2 * (x * L + y)
        return slice(p, p + 2)

    for x in range(L):
        for y in range(L):
            H[idx(x, y), idx(x, y)] = m * sigma_z + V_grid[x, y] * D_mat
            if x + 1 < L:
                H[idx(x + 1, y), idx(x, y)] = Tx
                H[idx(x, y), idx(x + 1, y)] = Tx.conj().T
            if y + 1 < L:
                H[idx(x, y + 1), idx(x, y)] = Ty
                H[idx(x, y), idx(x, y + 1)] = Ty.conj().T
    return H


def main():
    out_dir = Path(__file__).resolve().parent
    m0 = 2.2
    I_m = compute_born_integral(m0, nk=240)
    Wc_1st = np.sqrt(12.0 * (m0 - 2.0) / I_m)
    print(f"=== 验证 1：一阶玻恩积分与解析相界 (m = {m0}) ===")
    print(f"  I({m0}) = {I_m:.6f}")
    print(f"  一阶玻恩预测临界无序强度 W_c^(1) = {Wc_1st:.4f}")

    W_vals = np.linspace(0.0, 5.5, 45)
    m_bar = {k: np.zeros_like(W_vals) for k in DISORDER_MATRICES}
    im_sigma0 = {k: np.zeros_like(W_vals) for k in DISORDER_MATRICES}

    for i, W in enumerate(W_vals):
        for name, D_mat in DISORDER_MATRICES.items():
            Sig = solve_scba_2x2(W, D_mat, m=m0, E=0.0, nk=160, eta=2e-4)
            sz = 0.5 * np.trace(Sig @ sigma_z)
            s0 = 0.5 * np.trace(Sig)
            m_bar[name][i] = m0 + np.real(sz)
            im_sigma0[name][i] = -np.imag(s0)

    diff_0z = np.max(np.abs(m_bar["sigma_0"] - m_bar["sigma_z"]))
    diff_xy = np.max(np.abs(m_bar["sigma_x"] - m_bar["sigma_y"]))
    # 线性插值求 SCBA 的 m_bar = 2.0 交点
    s0_arr = m_bar["sigma_0"]
    cross_idx = np.where(np.diff(np.sign(s0_arr - 2.0)) != 0)[0][0]
    w1, w2 = W_vals[cross_idx], W_vals[cross_idx + 1]
    m1, m2 = s0_arr[cross_idx], s0_arr[cross_idx + 1]
    Wc_scba = w1 + (2.0 - m1) * (w2 - w1) / (m2 - m1)

    print("\n=== 验证 2：SCBA 四种无序对称等价性与自洽临界点 ===")
    print(f"  max |m_bar(sigma_0) - m_bar(sigma_z)| = {diff_0z:.2e}")
    print(f"  max |m_bar(sigma_x) - m_bar(sigma_y)| = {diff_xy:.2e}")
    print(f"  SCBA 自洽临界点 W_c^SCBA (m_bar = 2) = {Wc_scba:.4f}")

    # --- 验证 3：扫描 (W, m) 相界曲线 (D = sigma_0, E_F = 0) ---
    m_grid = np.linspace(2.0, 2.8, 17)
    Wc_1st_curve = np.zeros_like(m_grid)
    Wc_scba_curve = np.zeros_like(m_grid)
    for idx_m, mv in enumerate(m_grid):
        if mv == 2.0:
            Wc_1st_curve[idx_m] = 0.0
            Wc_scba_curve[idx_m] = 0.0
            continue
        Im_v = compute_born_integral(mv, nk=160)
        Wc_1st_curve[idx_m] = np.sqrt(12.0 * (mv - 2.0) / Im_v)
        # 二分查找 m_bar(W) = 2.0
        lo, hi = 0.0, 7.5
        for _ in range(22):
            mid = 0.5 * (lo + hi)
            Sig_mid = solve_scba_2x2(mid, sigma_0, m=mv, E=0.0, nk=120, eta=2e-4)
            mb_mid = mv + np.real(0.5 * np.trace(Sig_mid @ sigma_z))
            if mb_mid > 2.0:
                lo = mid
            else:
                hi = mid
        Wc_scba_curve[idx_m] = 0.5 * (lo + hi)

    # --- 验证 4：单样本非微扰粒子-空穴对称性检验 ---
    rng = np.random.default_rng(20261129)
    L_box = 10
    W_box = 4.0
    V_sample = rng.uniform(-0.5 * W_box, 0.5 * W_box, size=(L_box, L_box))
    U_phs = np.kron(np.eye(L_box * L_box), sigma_x)

    print(f"\n=== 验证 3：单样本实空间粒子-空穴对称破缺度 ||sigma_x H* sigma_x + H||_max (L={L_box}, W={W_box}) ===")
    evals_dict = {}
    for name, D_mat in DISORDER_MATRICES.items():
        H_real = build_2d_open_hamiltonian(L_box, m0, V_sample, D_mat)
        phs_err = np.max(np.abs(U_phs @ H_real.conj() @ U_phs + H_real))
        evals_dict[name] = np.linalg.eigvalsh(H_real)
        # 检查 E_n + E_{dim-1-n} 的最大不对称度
        ev = evals_dict[name]
        spec_asym = np.max(np.abs(ev + ev[::-1]))
        print(f"  {name:8s}: 算符反对称误差 = {phs_err:.2e} | 本征谱正负配对误差 = {spec_asym:.2e}")

    # --- 绘图 ---
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.8), dpi=160)

    # (a) 四种无序的重整化质量 m_bar(W) 与一阶玻恩对照
    ax = axes[0, 0]
    m_1st_comm = m0 - (W_vals**2 / 12.0) * I_m
    m_1st_anti = m0 + (W_vals**2 / 12.0) * I_m
    ax.plot(W_vals, m_bar["sigma_0"], "-", color="#1f77b4", lw=2.4, label="SCBA: $\\sigma_0$ (蓝色实线)")
    ax.plot(W_vals, m_bar["sigma_z"], "--", color="#ff7f0e", lw=2.2, label="SCBA: $\\sigma_z$ (与 $\\sigma_0$ 完全重合)")
    ax.plot(W_vals, m_bar["sigma_x"], "-", color="#2ca02c", lw=2.4, label="SCBA: $\\sigma_x$ (绿色实线)")
    ax.plot(W_vals, m_bar["sigma_y"], ":", color="#9467bd", lw=2.4, label="SCBA: $\\sigma_y$ (与 $\\sigma_x$ 完全重合)")
    ax.plot(W_vals, m_1st_comm, "-.", color="#555555", lw=1.2, label="一阶玻恩: $m \\mp (W^2/12)I(m)$")
    ax.plot(W_vals, m_1st_anti, "-.", color="#555555", lw=1.2)
    ax.axhline(2.0, color="#d62728", ls=":", lw=1.5, label="拓扑反转边界 $\\bar{m} = 2$")
    ax.axvline(Wc_scba, color="#1f77b4", ls=":", lw=1.2)
    ax.set_xlim(0.0, 5.5)
    ax.set_ylim(1.35, 3.25)
    ax.set_xlabel("无序全宽 $W$")
    ax.set_ylabel("有效拓扑质量 $\\bar{m} = m + \\mathrm{Re}\\,\\Sigma_z$")
    ax.set_title(f"(a) 四种无序的重整化质量对比 ($m = {m0},\\ E_F = 0$)")
    ax.legend(fontsize=8.0, loc="upper left")
    ax.grid(True, alpha=0.25)

    # (b) 自能虚部 -Im Sigma_0(W)：标记零能谱隙何时关闭
    ax = axes[0, 1]
    ax.plot(W_vals, im_sigma0["sigma_0"], "o-", markersize=3.5, color="#1f77b4", lw=1.8, label="$\\sigma_0,\\ \\sigma_z$: $-\\mathrm{Im}\\,\\Sigma_0(0)$")
    ax.plot(W_vals, im_sigma0["sigma_x"], "s-", markersize=3.5, color="#2ca02c", lw=1.8, label="$\\sigma_x,\\ \\sigma_y$: $-\\mathrm{Im}\\,\\Sigma_0(0)$")
    ax.axvline(Wc_scba, color="#d62728", ls="--", lw=1.3, label=f"能带反转点 $W_c \\approx {Wc_scba:.2f}$")
    ax.set_xlabel("无序全宽 $W$")
    ax.set_ylabel("散射展宽 $-\\mathrm{Im}\\,\\Sigma_0(E=0)$")
    ax.set_title("(b) 零能态散射虚部：区分谱隙区 (TAI-I) 与无谱隙区")
    ax.legend(fontsize=8.5, loc="upper left")
    ax.grid(True, alpha=0.25)

    # (c) (W, m) 平面上的 SCBA 拓扑相界
    ax = axes[1, 0]
    ax.plot(Wc_scba_curve, m_grid, "o-", color="#1f77b4", lw=2.0, markersize=4, label="SCBA 相界 ($\\bar{m}=2$)")
    ax.plot(Wc_1st_curve, m_grid, "--", color="#ff7f0e", lw=1.8, label="一阶玻恩 $W_c = \\sqrt{12(m-2)/I(m)}$")
    ax.fill_betweenx(m_grid, Wc_scba_curve, 6.0, color="#e6f2ff", alpha=0.7, label="预测 TAI 区域 ($\\sigma_0, \\sigma_z$)")
    ax.axhline(2.2, color="#d62728", ls=":", lw=1.3, label="默认参数 $m = 2.2$")
    ax.set_xlim(0.0, 6.0)
    ax.set_ylim(2.0, 2.8)
    ax.set_xlabel("无序全宽 $W$")
    ax.set_ylabel("洁净质量参数 $m$")
    ax.set_title("(c) $(W, m)$ 平面上的无序诱导拓扑相界")
    ax.legend(fontsize=8.3, loc="upper left")
    ax.grid(True, alpha=0.25)

    # (d) 单样本零能附近离散本征谱对比：sigma_0 (A类破缺) vs sigma_z (D类严格配对)
    ax = axes[1, 1]
    ev_s0 = evals_dict["sigma_0"]
    ev_sz = evals_dict["sigma_z"]
    mid_idx = len(ev_s0) // 2
    span = 14
    indices = np.arange(-span, span)
    ax.plot(indices, ev_s0[mid_idx - span : mid_idx + span], "o-", color="#1f77b4", lw=1.5, markersize=5, label="$\\sigma_0$ 无序 (A 类: 正负不对称)")
    ax.plot(indices, ev_sz[mid_idx - span : mid_idx + span], "s--", color="#ff7f0e", lw=1.5, markersize=5, label="$\\sigma_z$ 无序 (D 类: 严格 $\\pm E$ 成对)")
    ax.axhline(0.0, color="#333333", ls=":", lw=1.1)
    ax.set_xlabel("零能附近本征值序号偏移 $n - N_{\\mathrm{half}}$")
    ax.set_ylabel("实空间本征能量 $E_n$")
    ax.set_title(f"(d) 单样本实空间能谱对称性检验 ($L={L_box},\\ W={W_box}$)")
    ax.legend(fontsize=8.3, loc="upper left")
    ax.grid(True, alpha=0.25)

    fig.tight_layout()
    png_path = out_dir / "stage2_scba_symmetry.png"
    pdf_path = out_dir / "fig2_scba_symmetry.pdf"
    fig.savefig(png_path)
    fig.savefig(pdf_path)
    print(f"\n图像已保存至: {png_path} 与 {pdf_path}")


if __name__ == "__main__":
    main()
