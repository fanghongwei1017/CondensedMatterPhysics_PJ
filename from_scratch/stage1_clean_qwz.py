"""
第一阶段本地验证实验：从零构建干净 Qi-Wu-Zhang (QWZ) 模型
验证目标：
1. 动量空间 d(k) 绕球映射与陈数相图 C(m)：确认 |m|>2 为平庸绝缘体 (C=0)，0<m<2 为陈绝缘体 (C=+1)，-2<m<0 为 C=-1。
2. 实空间紧束缚跃迁矩阵 Tx, Ty 构造有限宽条带哈密顿量 H_strip(kx)。
3. 对比 m = 2.2（平庸起点，无边缘态）与 m = 1.5（能带反转拓扑相，kx = pi 处出现手性边缘态）。
4. 提取边缘态波函数 |psi(y)|^2 与赝自旋期望 <sigma_x>，验证手推的边界局域解与传播方向（群速度斜率）。
"""

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

# 设置字体与负号显示
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

# ==========================================
# 1. 基础算符：2x2 Pauli 矩阵与实空间跃迁矩阵
# ==========================================
sigma_0 = np.array([[1.0, 0.0], [0.0, 1.0]], dtype=complex)
sigma_x = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
sigma_y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
sigma_z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)

# 由动量空间逆傅里叶变换推得的最近邻跃迁矩阵：
# H = sum_r [ c_r^† (m sigma_z) c_r + (c_{r+x}^† Tx c_r + c_{r+y}^† Ty c_r + h.c.) ]
Tx = 0.5 * (sigma_z + 1.0j * sigma_x)
Ty = 0.5 * (sigma_z + 1.0j * sigma_y)


# ==========================================
# 2. 动量空间体哈密顿量与陈数积分
# ==========================================
def compute_chern_number(m: float, nk: int = 120) -> float:
    """
    利用两带 Berry 曲率公式计算价带 (E_- < 0) 的陈数：
    Omega_-(k) = +1/2 * d_hat · (∂_kx d_hat × ∂_ky d_hat)
    C = (1 / 2pi) ∫_BZ Omega_-(k) d^2k
    """
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    dk = 2.0 * np.pi / nk
    KX, KY = np.meshgrid(ks, ks, indexing="ij")

    dx = np.sin(KX)
    dy = np.sin(KY)
    dz = m + np.cos(KX) + np.cos(KY)
    norm = np.sqrt(dx**2 + dy**2 + dz**2)

    # 偏导数 ∂d/∂kx 与 ∂d/∂ky
    ddx_dkx, ddy_dkx, ddz_dkx = np.cos(KX), np.zeros_like(KX), -np.sin(KX)
    ddx_dky, ddy_dky, ddz_dky = np.zeros_like(KY), np.cos(KY), -np.sin(KY)

    # 叉乘 (∂_kx d × ∂_ky d) 与 d 的点积，除以 |d|^3
    cross_x = ddy_dkx * ddz_dky - ddz_dkx * ddy_dky
    cross_y = ddz_dkx * ddx_dky - ddx_dkx * ddz_dky
    cross_z = ddx_dkx * ddy_dky - ddy_dkx * ddx_dky

    omega_minus = 0.5 * (dx * cross_x + dy * cross_y + dz * cross_z) / (norm**3)
    chern = np.sum(omega_minus) * (dk**2) / (2.0 * np.pi)
    return float(chern)


# ==========================================
# 3. 有限宽条带哈密顿量 H_strip(kx)（沿 x 周期，沿 y 开边界，宽度 M）
# ==========================================
def build_strip_hamiltonian(kx: float, m: float, M: int) -> np.ndarray:
    """
    构造 2M x 2M 的一维条带哈密顿量矩阵：
    对角块（同一行 y 内沿 x 的运动）：h_row(kx) = m*sigma_z + e^{-ikx} Tx + e^{+ikx} Tx^†
    次对角块（相邻行 y -> y+1 的跃迁）：Ty 与 Ty^†
    """
    H = np.zeros((2 * M, 2 * M), dtype=complex)
    h_row = m * sigma_z + np.exp(-1.0j * kx) * Tx + np.exp(+1.0j * kx) * Tx.conj().T

    for y in range(M):
        H[2 * y : 2 * y + 2, 2 * y : 2 * y + 2] = h_row
        if y < M - 1:
            # c_{y+1}^† Ty c_y  -> 行指标 (y+1)，列指标 y
            H[2 * (y + 1) : 2 * (y + 1) + 2, 2 * y : 2 * y + 2] = Ty
            H[2 * y : 2 * y + 2, 2 * (y + 1) : 2 * (y + 1) + 2] = Ty.conj().T
    return H


def solve_strip_bands(m: float, M: int = 30, n_kx: int = 201):
    """求解 kx ∈ [0, 2pi] 上的全部 2M 条子带 E_n(kx) 以及每个本征态的平均横向位置 <y>。"""
    kxs = np.linspace(0.0, 2.0 * np.pi, n_kx)
    energies = np.zeros((n_kx, 2 * M))
    mean_y = np.zeros((n_kx, 2 * M))
    y_coords = np.repeat(np.arange(M, dtype=float), 2)

    for idx, kx in enumerate(kxs):
        evals, evecs = np.linalg.eigh(build_strip_hamiltonian(kx, m, M))
        energies[idx] = evals
        probs = np.abs(evecs) ** 2  # shape: (2M, 2M)
        mean_y[idx] = y_coords @ probs  # 每个本征态在 y 方向的概率重心
    return kxs, energies, mean_y


def main():
    out_dir = Path(__file__).resolve().parent

    # --- 验证 1：计算体陈数相图与能隙 ---
    m_vals = np.linspace(-3.0, 3.0, 121)
    # 避开精确的相变奇异点 -2, 0, +2
    m_vals = m_vals[np.abs(np.abs(m_vals) - 2.0) > 1e-3]
    m_vals = m_vals[np.abs(m_vals) > 1e-3]
    cherns = np.array([compute_chern_number(mv, nk=100) for mv in m_vals])

    print("=== 验证 1：典型参数下的体陈数 C(m) ===")
    for test_m in [-2.5, -1.0, 1.5, 2.2]:
        c_val = compute_chern_number(test_m, nk=140)
        print(f"  m = {test_m:+.1f}  -->  Chern number C = {c_val:+.6f}")

    # --- 验证 2：验证动量空间公式与实空间傅里叶还原逐元素一致 ---
    kx_test, ky_test, m_test = 0.73, -1.24, 2.2
    H_k_direct = (
        np.sin(kx_test) * sigma_x
        + np.sin(ky_test) * sigma_y
        + (m_test + np.cos(kx_test) + np.cos(ky_test)) * sigma_z
    )
    H_k_from_hopping = (
        m_test * sigma_z
        + np.exp(-1j * kx_test) * Tx
        + np.exp(+1j * kx_test) * Tx.conj().T
        + np.exp(-1j * ky_test) * Ty
        + np.exp(+1j * ky_test) * Ty.conj().T
    )
    max_diff = np.max(np.abs(H_k_direct - H_k_from_hopping))
    print(f"\n=== 验证 2：动量哈密顿量与实空间 Tx, Ty 傅里叶还原最大误差: {max_diff:.2e} ===")

    # --- 验证 3：条带子带能谱对比 (m = 2.2 平庸 vs m = 1.5 拓扑) ---
    M_width = 30
    kxs_triv, E_triv, _ = solve_strip_bands(m=2.2, M=M_width)
    kxs_topo, E_topo, mean_y_topo = solve_strip_bands(m=1.5, M=M_width)

    # 提取 m = 1.5 在 kx = pi + 0.12 处的两条隙内边缘态，检查波函数与赝自旋 <sigma_x>
    kx_probe = np.pi + 0.12
    evals_p, evecs_p = np.linalg.eigh(build_strip_hamiltonian(kx_probe, m=1.5, M=M_width))
    # 能量最接近 0 的两个本征态（索引 M-1 和 M）
    idx_neg, idx_pos = M_width - 1, M_width
    psi_neg = evecs_p[:, idx_neg].reshape(M_width, 2)  # E < 0 (在 kx > pi 处，对应斜率为负的上边缘态)
    psi_pos = evecs_p[:, idx_pos].reshape(M_width, 2)  # E > 0 (在 kx > pi 处，对应斜率为正的下边缘态)

    prob_neg = np.sum(np.abs(psi_neg) ** 2, axis=1)
    prob_pos = np.sum(np.abs(psi_pos) ** 2, axis=1)

    sx_neg = np.real(np.sum(np.einsum("ya,ab,yb->y", psi_neg.conj(), sigma_x, psi_neg)))
    sx_pos = np.real(np.sum(np.einsum("ya,ab,yb->y", psi_pos.conj(), sigma_x, psi_pos)))

    print(f"\n=== 验证 3：m = 1.5, M = {M_width}, kx = pi + 0.12 处的两条边缘态诊断 ===")
    print(
        f"  态 1: E = {evals_p[idx_pos]:+.5f} (斜率 vx > 0, 向右传播) | "
        f"下边缘 y<5 权重 = {prob_pos[:5].sum():.4f} | <sigma_x> = {sx_pos:+.4f}"
    )
    print(
        f"  态 2: E = {evals_p[idx_neg]:+.5f} (斜率 vx < 0, 向左传播) | "
        f"上边缘 y>=25 权重 = {prob_neg[-5:].sum():.4f} | <sigma_x> = {sx_neg:+.4f}"
    )

    # --- 绘图：四联物理图像验证图 ---
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.8), dpi=160)

    # (a) 体陈数 C(m) 与最小直接带隙
    ax = axes[0, 0]
    m_dense = np.linspace(-3.0, 3.0, 601)
    min_gap = 2.0 * np.minimum(np.abs(m_dense), np.minimum(np.abs(m_dense - 2.0), np.abs(m_dense + 2.0)))
    ax.plot(m_vals, cherns, "o-", markersize=2.5, color="#1f77b4", lw=1.8, label="陈数 $C(m)$")
    ax.plot(m_dense, min_gap / 2.0, "--", color="#7f7f7f", lw=1.3, label="半带隙 $\\Delta_{\\min}/2$")
    ax.axvline(2.2, color="#d62728", ls=":", lw=1.5, label="课题平庸起点 $m=2.2$")
    ax.axvline(1.5, color="#2ca02c", ls=":", lw=1.5, label="拓扑对照点 $m=1.5$")
    ax.set_xlabel("质量参数 $m$")
    ax.set_ylabel("陈数 $C$  /  半带隙")
    ax.set_title("(a) QWZ 体相图：$|m|>2$ 平庸，$|m|<2$ 拓扑")
    ax.set_ylim(-1.35, 1.45)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.5, loc="lower right")

    # (b) m = 2.2 平庸绝缘体条带能谱
    ax = axes[0, 1]
    for n in range(2 * M_width):
        ax.plot(kxs_triv / np.pi, E_triv[:, n], color="#444444", lw=0.7, alpha=0.75)
    ax.axhline(0.0, color="#d62728", ls="--", lw=1.0, label="$E_F = 0$")
    ax.annotate(
        "体能隙 $2|m-2| = 0.4$\n无边缘态穿过 -> $G = 0$",
        xy=(1.0, 0.0),
        xytext=(0.32, 0.0),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2),
        fontsize=9,
        color="#b22222",
        bbox=dict(boxstyle="round,pad=0.3", fc="#fff5f5", ec="#d62728", alpha=0.9),
    )
    ax.set_xlim(0.0, 2.0)
    ax.set_ylim(-2.2, 2.2)
    ax.set_xlabel("$k_x / \\pi$")
    ax.set_ylabel("能量 $E_n(k_x)$")
    ax.set_title(f"(b) 平庸条带能谱 ($m = 2.2,\\ M = {M_width}$)")
    ax.grid(True, alpha=0.25)

    # (c) m = 1.5 拓扑陈绝缘体条带能谱（区分体态、下边缘向右态、上边缘向左态）
    ax = axes[1, 0]
    for n in range(2 * M_width):
        if n not in (M_width - 1, M_width):
            ax.plot(kxs_topo / np.pi, E_topo[:, n], color="#888888", lw=0.65, alpha=0.6)

    # 对最靠近 0 的两条子带，按每个 kx 处的空间重心 <y> 着色区分上下边缘与体带混入段
    for n in (M_width - 1, M_width):
        for i in range(len(kxs_topo) - 1):
            yc = 0.5 * (mean_y_topo[i, n] + mean_y_topo[i + 1, n])
            if yc < 0.25 * (M_width - 1):
                col, lw = "#d62728", 2.2  # 下边缘 y ≈ 0
            elif yc > 0.75 * (M_width - 1):
                col, lw = "#1f77b4", 2.2  # 上边缘 y ≈ M-1
            else:
                col, lw = "#666666", 0.9
            ax.plot(kxs_topo[i : i + 2] / np.pi, E_topo[i : i + 2, n], color=col, lw=lw)

    ax.plot([], [], color="#d62728", lw=2.2, label="下边缘 ($y\\approx 0$): 斜率 $>0$ 向右传")
    ax.plot([], [], color="#1f77b4", lw=2.2, label="上边缘 ($y\\approx M-1$): 斜率 $<0$ 向左传")
    ax.axvline(kx_probe / np.pi, color="#2ca02c", ls=":", lw=1.2)
    ax.set_xlim(0.0, 2.0)
    ax.set_ylim(-2.2, 2.2)
    ax.set_xlabel("$k_x / \\pi$")
    ax.set_ylabel("能量 $E_n(k_x)$")
    ax.set_title(f"(c) 拓扑条带能谱 ($m = 1.5,\\ M = {M_width}$)")
    ax.legend(fontsize=8.5, loc="upper right")
    ax.grid(True, alpha=0.25)

    # (d) 边缘态波函数空间分布 |psi(y)|^2 与理论指数衰减对比
    ax = axes[1, 1]
    ys = np.arange(M_width)
    ax.plot(
        ys,
        prob_pos,
        "o-",
        color="#d62728",
        lw=1.8,
        markersize=4.5,
        label=f"下边缘向右态 ($E={evals_p[idx_pos]:+.3f},\\ \\langle\\sigma_x\\rangle={sx_pos:+.2f}$)",
    )
    ax.plot(
        ys,
        prob_neg,
        "s-",
        color="#1f77b4",
        lw=1.8,
        markersize=4.5,
        label=f"上边缘向左态 ($E={evals_p[idx_neg]:+.3f},\\ \\langle\\sigma_x\\rangle={sx_neg:+.2f}$)",
    )
    ax.set_xlabel("横向格点坐标 $y$ ($0 \\dots M-1$)")
    ax.set_ylabel("局域概率权重 $|\\psi(y)|^2$")
    ax.set_title("(d) $k_x = \\pi + 0.12$ 处两条穿隙态的实空间分布")
    ax.legend(fontsize=8.5, loc="upper center")
    ax.grid(True, alpha=0.25)

    fig.tight_layout()
    fig_path = out_dir / "stage1_qwz_verification.png"
    pdf_path = out_dir / "fig1_clean_qwz.pdf"
    fig.savefig(fig_path)
    fig.savefig(pdf_path)
    print(f"\n图像已保存至: {fig_path} 与 {pdf_path}")


if __name__ == "__main__":
    main()
