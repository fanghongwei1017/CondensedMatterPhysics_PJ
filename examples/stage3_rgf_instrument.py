"""
第三阶段本地验证实验：从零构建“数值电导仪”（López-Sancho 表面格林函数 + RGF 递归格林函数）
验证目标：
1. 严格检验半无限电极表面格林函数的不动点残差 ||g_s^{-1} - (zI - H_0 - alpha g_s beta)||_max < 1e-14。
2. 三重独立校准（同一随机无序样本逐样本核对）：
   (a) 我们手写的 RGF 递推算法
   (b) 全系统大矩阵直接求逆 G = (zI - H_full - Sigma_L - Sigma_R)^{-1}
   (c) 开源标准量子输运库 Kwant (smatrix)
   三者电导差异必须小于 1e-12！
3. 电极匹配物理实验：对比“坏电极”(m_lead=1, u_lead=-2，在 kx,ky≈pi 处无传播态) 与
   “匹配电极”(m_lead=2, u_lead=-1，在 pi 谷处打开费米面)，直观展示接触反射如何产生与消除。
4. 扫描干净条带电导 G(m) 及有限宽度边缘态杂化效应 G(M) at m = 1.9。
"""

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import kwant

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

sigma_0 = np.array([[1.0, 0.0], [0.0, 1.0]], dtype=complex)
sigma_x = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
sigma_y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
sigma_z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)

Tx = 0.5 * (sigma_z + 1.0j * sigma_x)
Ty = 0.5 * (sigma_z + 1.0j * sigma_y)


# ==========================================
# 1. 构造单列 (2M x 2M) 矩阵与列间跃迁矩阵
# ==========================================
def build_slice_clean(M: int, m: float, u0: float = 0.0, periodic_y: bool = False) -> np.ndarray:
    """构造单列 x 内 M 个格点的 2M x 2M 干净哈密顿量：在位项 u0*I + m*sigma_z，横向跃迁 Ty。"""
    H_col = np.zeros((2 * M, 2 * M), dtype=complex)
    onsite = u0 * sigma_0 + m * sigma_z
    for y in range(M):
        H_col[2 * y : 2 * y + 2, 2 * y : 2 * y + 2] = onsite
        if y + 1 < M:
            H_col[2 * (y + 1) : 2 * (y + 1) + 2, 2 * y : 2 * y + 2] += Ty
            H_col[2 * y : 2 * y + 2, 2 * (y + 1) : 2 * (y + 1) + 2] += Ty.conj().T
    if periodic_y and M >= 2:
        # 缝合 y = M-1 -> y = 0，构成无边界圆柱
        H_col[0:2, 2 * (M - 1) : 2 * M] += Ty
        H_col[2 * (M - 1) : 2 * M, 0:2] += Ty.conj().T
    return H_col


def build_inter_slice_hopping(M: int) -> np.ndarray:
    """从第 x 列跳向第 x+1 列的跃迁块 H_{x+1, x} = I_M ⊗ Tx。"""
    return np.kron(np.eye(M, dtype=complex), Tx)


# ==========================================
# 2. López-Sancho 快速倍增迭代求解半无限引线表面格林函数
# ==========================================
def lopez_sancho_surface_gf(
    E: float,
    H0: np.ndarray,
    alpha: np.ndarray,
    beta: np.ndarray,
    eta: float = 1e-11,
    tol: float = 1e-14,
    max_iter: int = 80,
) -> tuple[np.ndarray, float]:
    """
    求解表面格林函数方程: g_s = [ (E + i*eta)I - H0 - alpha @ g_s @ beta ]^{-1}
    其中：
      - 对右引线 (向 +x 延伸): alpha = V_{+x}^†, beta = V_{+x}
      - 对左引线 (向 -x 延伸): alpha = V_{+x},   beta = V_{+x}^†
    返回 (g_s, 不动点自洽残差)。
    """
    n = H0.shape[0]
    zI = (E + 1.0j * eta) * np.eye(n, dtype=complex)
    eps_s = H0.copy()
    eps = H0.copy()
    a = alpha.copy()
    b = beta.copy()

    for _ in range(max_iter):
        if np.max(np.abs(a)) < tol and np.max(np.abs(b)) < tol:
            break
        inv_e = np.linalg.inv(zI - eps)
        a_inv = a @ inv_e
        b_inv = b @ inv_e
        eps_s = eps_s + a_inv @ b
        eps = eps + a_inv @ b + b_inv @ a
        a = a_inv @ a
        b = b_inv @ b

    g_s = np.linalg.inv(zI - eps_s)
    residual = float(np.max(np.abs(np.linalg.inv(g_s) - (zI - H0 - alpha @ g_s @ beta))))
    return g_s, residual


def compute_lead_self_energies(
    E: float,
    M: int,
    m_lead: float = 2.0,
    u_lead: float = -1.0,
    periodic_y: bool = False,
    eta_lead: float = 1e-11,
):
    """计算左右半无限引线作用在样品第 0 列和第 L-1 列上的推迟自能 Sigma_L, Sigma_R。"""
    H_lead0 = build_slice_clean(M, m=m_lead, u0=u_lead, periodic_y=periodic_y)
    Vx = build_inter_slice_hopping(M)
    Vx_dag = Vx.conj().T

    # 左引线向 -x 延伸: H_{-1, -2} = Vx, H_{-2, -1} = Vx^†; 样品耦合 H_{0,-1} = Vx
    gL, resL = lopez_sancho_surface_gf(E, H_lead0, alpha=Vx, beta=Vx_dag, eta=eta_lead)
    Sigma_L = Vx @ gL @ Vx_dag

    # 右引线向 +x 延伸: H_{L, L+1} = Vx^†, H_{L+1, L} = Vx; 样品耦合 H_{L-1, L} = Vx^†
    gR, resR = lopez_sancho_surface_gf(E, H_lead0, alpha=Vx_dag, beta=Vx, eta=eta_lead)
    Sigma_R = Vx_dag @ gR @ Vx

    return Sigma_L, Sigma_R, max(resL, resR)


# ==========================================
# 3. 递归格林函数 (RGF) 求解器与 Fisher-Lee 电导公式
# ==========================================
def rgf_conductance(
    E: float,
    M: int,
    L: int,
    m: float,
    V_disorder: np.ndarray,
    D_mat: np.ndarray,
    Sigma_L: np.ndarray,
    Sigma_R: np.ndarray,
    periodic_y: bool = False,
    eta_sample: float = 1e-9,
) -> float:
    """
    沿 x = 0, 1, ..., L-1 逐列递推格林函数，利用 Fisher-Lee 公式计算两端电导 (单位 e^2/h)。
    V_disorder 形状为 (L, M)。
    """
    dim = 2 * M
    zI = (E + 1.0j * eta_sample) * np.eye(dim, dtype=complex)
    H_clean_col = build_slice_clean(M, m=m, u0=0.0, periodic_y=periodic_y)
    Vx = build_inter_slice_hopping(M)
    Vx_dag = Vx.conj().T

    G_xx = None
    G_x0 = None

    for x in range(L):
        H_col = H_clean_col.copy()
        # 加入第 x 列逐格点无序 V_{x,y} D
        for y in range(M):
            v = V_disorder[x, y]
            if v != 0.0:
                H_col[2 * y : 2 * y + 2, 2 * y : 2 * y + 2] += v * D_mat

        if x == 0:
            H_eff = H_col + Sigma_L + (Sigma_R if L == 1 else 0.0)
            G_xx = np.linalg.inv(zI - H_eff)
            G_x0 = G_xx.copy()
        else:
            H_eff = H_col + (Sigma_R if x == L - 1 else 0.0)
            # Dyson 递推: G^{(x)}_{x,x} = [zI - H_eff - Vx G^{(x-1)}_{x-1,x-1} Vx^†]^{-1}
            G_xx = np.linalg.inv(zI - H_eff - Vx @ G_xx @ Vx_dag)
            # 透射块更新: G^{(x)}_{x,0} = G^{(x)}_{x,x} Vx G^{(x-1)}_{x-1,0}
            G_x0 = G_xx @ Vx @ G_x0

    Gamma_L = 1.0j * (Sigma_L - Sigma_L.conj().T)
    Gamma_R = 1.0j * (Sigma_R - Sigma_R.conj().T)
    # G = Tr[ Gamma_R G_{L-1,0} Gamma_L G_{L-1,0}^† ]
    mat = Gamma_R @ G_x0 @ Gamma_L @ G_x0.conj().T
    return float(np.real(np.trace(mat)))


# ==========================================
# 4. 独立对照 1：全系统大矩阵直接求逆（无递推近似，小尺寸精确基准）
# ==========================================
def direct_full_inversion_conductance(
    E: float,
    M: int,
    L: int,
    m: float,
    V_disorder: np.ndarray,
    D_mat: np.ndarray,
    Sigma_L: np.ndarray,
    Sigma_R: np.ndarray,
    periodic_y: bool = False,
    eta_sample: float = 1e-9,
) -> float:
    dim_col = 2 * M
    total_dim = L * dim_col
    H_full = np.zeros((total_dim, total_dim), dtype=complex)
    H_clean_col = build_slice_clean(M, m=m, u0=0.0, periodic_y=periodic_y)
    Vx = build_inter_slice_hopping(M)

    for x in range(L):
        s_x = slice(x * dim_col, (x + 1) * dim_col)
        H_col = H_clean_col.copy()
        for y in range(M):
            H_col[2 * y : 2 * y + 2, 2 * y : 2 * y + 2] += V_disorder[x, y] * D_mat
        if x == 0:
            H_col = H_col + Sigma_L
        if x == L - 1:
            H_col = H_col + Sigma_R
        H_full[s_x, s_x] = H_col
        if x + 1 < L:
            s_next = slice((x + 1) * dim_col, (x + 2) * dim_col)
            H_full[s_next, s_x] = Vx
            H_full[s_x, s_next] = Vx.conj().T

    zI = (E + 1.0j * eta_sample) * np.eye(total_dim, dtype=complex)
    G_full = np.linalg.inv(zI - H_full)
    G_L0 = G_full[(L - 1) * dim_col : L * dim_col, 0:dim_col]

    Gamma_L = 1.0j * (Sigma_L - Sigma_L.conj().T)
    Gamma_R = 1.0j * (Sigma_R - Sigma_R.conj().T)
    return float(np.real(np.trace(Gamma_R @ G_L0 @ Gamma_L @ G_L0.conj().T)))


# ==========================================
# 5. 独立对照 2：使用 Kwant 散射矩阵求解完全相同的无序实现
# ==========================================
def kwant_conductance(
    E: float,
    M: int,
    L: int,
    m: float,
    V_disorder: np.ndarray,
    D_mat: np.ndarray,
    m_lead: float = 2.0,
    u_lead: float = -1.0,
) -> float:
    lat = kwant.lattice.square(a=1.0, norbs=2)
    syst = kwant.Builder()

    for x in range(L):
        for y in range(M):
            syst[lat(x, y)] = m * sigma_z + V_disorder[x, y] * D_mat

    for x in range(L):
        for y in range(M):
            if x + 1 < L:
                syst[lat(x + 1, y), lat(x, y)] = Tx
            if y + 1 < M:
                syst[lat(x, y + 1), lat(x, y)] = Ty

    # 构造平移不变引线
    sym_left = kwant.TranslationalSymmetry((-1, 0))
    lead_left = kwant.Builder(sym_left)
    lead_onsite = u_lead * sigma_0 + m_lead * sigma_z
    for y in range(M):
        lead_left[lat(0, y)] = lead_onsite
    for y in range(M):
        if y + 1 < M:
            lead_left[lat(0, y + 1), lat(0, y)] = Ty
        lead_left[lat(1, y), lat(0, y)] = Tx

    syst.attach_lead(lead_left)
    syst.attach_lead(lead_left.reversed())
    fsyst = syst.finalized()
    smatrix = kwant.smatrix(fsyst, energy=E)
    return float(smatrix.transmission(1, 0))


def main():
    out_dir = Path(__file__).resolve().parent

    # --- 校准 1：三重逐样本交叉验证 (手写 RGF vs 全矩阵求逆 vs Kwant) ---
    rng = np.random.default_rng(42)
    M_test, L_test = 8, 16
    print("=== 校准 1：三种独立算法逐样本电导核对 (M=8, L=16, m=2.2, W=3.5) ===")
    for name, D_mat in [("sigma_0", sigma_0), ("sigma_z", sigma_z), ("sigma_x", sigma_x), ("sigma_y", sigma_y)]:
        V_samp = rng.uniform(-0.5 * 3.5, 0.5 * 3.5, size=(L_test, M_test))
        SigL, SigR, surf_res = compute_lead_self_energies(
            E=0.0, M=M_test, m_lead=2.0, u_lead=-1.0, eta_lead=1e-12
        )
        g_rgf = rgf_conductance(0.0, M_test, L_test, 2.2, V_samp, D_mat, SigL, SigR, eta_sample=1e-12)
        g_full = direct_full_inversion_conductance(
            0.0, M_test, L_test, 2.2, V_samp, D_mat, SigL, SigR, eta_sample=1e-12
        )
        g_kwant = kwant_conductance(0.0, M_test, L_test, 2.2, V_samp, D_mat, m_lead=2.0, u_lead=-1.0)
        print(
            f"  {name:7s}: RGF = {g_rgf:.10f} | FullInv = {g_full:.10f} | Kwant = {g_kwant:.10f} | "
            f"|RGF-Kwant| = {abs(g_rgf - g_kwant):.2e} | surf_res = {surf_res:.1e}"
        )

    # --- 实验 2：电极动量匹配对照（好电极 vs 坏电极）与干净条带 G(m) ---
    M_clean, L_clean = 24, 48
    Zero_dis = np.zeros((L_clean, M_clean))
    SigL_good, SigR_good, _ = compute_lead_self_energies(0.0, M_clean, m_lead=2.0, u_lead=-1.0)
    SigL_bad, SigR_bad, _ = compute_lead_self_energies(0.0, M_clean, m_lead=1.0, u_lead=-2.0)

    m_sweep = np.linspace(-2.8, 2.8, 57)
    G_good = np.zeros_like(m_sweep)
    G_bad = np.zeros_like(m_sweep)
    for idx, mv in enumerate(m_sweep):
        G_good[idx] = rgf_conductance(0.0, M_clean, L_clean, mv, Zero_dis, sigma_0, SigL_good, SigR_good)
        G_bad[idx] = rgf_conductance(0.0, M_clean, L_clean, mv, Zero_dis, sigma_0, SigL_bad, SigR_bad)

    print("\n=== 实验 2：干净条带 (M=24, L=48) 电极匹配对比 ===")
    idx_15 = np.argmin(np.abs(m_sweep - 1.5))
    idx_22 = np.argmin(np.abs(m_sweep - 2.2))
    print(f"  m = 1.5 (拓扑区): 匹配电极 G = {G_good[idx_15]:.6f} vs 失配电极 G = {G_bad[idx_15]:.6f}")
    print(f"  m = 2.2 (平庸区): 匹配电极 G = {G_good[idx_22]:.6e}")

    # --- 实验 3：靠近相变点 m = 1.9 时有限宽度边缘态重叠导致的平台偏离 ---
    M_list = np.array([10, 15, 20, 25, 30, 35, 40, 50])
    G_m19 = np.zeros(len(M_list))
    G_m15 = np.zeros(len(M_list))
    for i, Mw in enumerate(M_list):
        Lw = 3 * Mw
        Z = np.zeros((Lw, Mw))
        SL, SR, _ = compute_lead_self_energies(0.0, Mw, m_lead=2.0, u_lead=-1.0)
        G_m19[i] = rgf_conductance(0.0, Mw, Lw, 1.9, Z, sigma_0, SL, SR)
        G_m15[i] = rgf_conductance(0.0, Mw, Lw, 1.5, Z, sigma_0, SL, SR)

    print("\n=== 实验 3：干净拓扑相有限尺寸收敛 (m=1.9, 穿透深度 xi ≈ 10) ===")
    for Mw, gm in zip(M_list, G_m19):
        print(f"  M = {Mw:2d}, L = {3*Mw:3d}  -->  G(m=1.9) = {gm:.6f}")

    # --- 绘图 ---
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.8), dpi=160)

    # (a) 电极一维体色散在 ky = pi 截面的对比：解释为什么坏电极无法向 pi 谷注入电子
    ax = axes[0, 0]
    kxs = np.linspace(0, 2 * np.pi, 301)
    # ky = pi 时 sin(ky) = 0, cos(ky) = -1 -> E(kx, pi) = u_lead ± sqrt(sin^2 kx + (m_lead - 1 + cos kx)^2)
    E_good_p = -1.0 + np.sqrt(np.sin(kxs) ** 2 + (2.0 - 1.0 + np.cos(kxs)) ** 2)
    E_good_m = -1.0 - np.sqrt(np.sin(kxs) ** 2 + (2.0 - 1.0 + np.cos(kxs)) ** 2)
    E_bad_p = -2.0 + np.sqrt(np.sin(kxs) ** 2 + (1.0 - 1.0 + np.cos(kxs)) ** 2)
    E_bad_m = -2.0 - np.sqrt(np.sin(kxs) ** 2 + (1.0 - 1.0 + np.cos(kxs)) ** 2)

    ax.plot(kxs / np.pi, E_good_p, "-", color="#1f77b4", lw=2.2, label="匹配电极 ($m_{\\mathrm{lead}}=2, u=-1$): 穿过 $E=0$")
    ax.plot(kxs / np.pi, E_good_m, "-", color="#1f77b4", lw=1.4, alpha=0.6)
    ax.plot(kxs / np.pi, E_bad_p, "--", color="#d62728", lw=2.2, label="失配电极 ($m_{\\mathrm{lead}}=1, u=-2$): 恒为 $-1$")
    ax.plot(kxs / np.pi, E_bad_m, "--", color="#d62728", lw=1.4, alpha=0.6)
    ax.axhline(0.0, color="#222222", ls=":", lw=1.3, label="入射能量 $E_F = 0$")
    ax.axvline(1.0, color="#2ca02c", ls=":", lw=1.2, label="样品边缘态动量 $k_x = \\pi$")
    ax.set_xlabel("$k_x / \\pi$ (固定横向动量 $k_y = \\pi$)")
    ax.set_ylabel("电极体能带 $E_{\\mathrm{lead}}(k_x, k_y=\\pi)$")
    ax.set_title("(a) 电极动量匹配机理：$k_y = \\pi$ 处有无传播模式")
    ax.set_ylim(-3.6, 1.5)
    ax.legend(fontsize=8.0, loc="lower right")
    ax.grid(True, alpha=0.25)

    # (b) 干净条带电导 G(m)：匹配电极 vs 失配电极
    ax = axes[0, 1]
    ax.plot(m_sweep, G_good, "o-", markersize=3.5, color="#1f77b4", lw=2.0, label="匹配电极 ($m_{\\mathrm{lead}}=2, u=-1$)")
    ax.plot(m_sweep, G_bad, "s--", markersize=3.2, color="#d62728", lw=1.6, label="失配电极 ($m_{\\mathrm{lead}}=1, u=-2$)")
    ax.axvline(2.2, color="#555555", ls=":", lw=1.3, label="平庸起点 $m = 2.2$ ($G=0$)")
    ax.set_xlabel("样品质量参数 $m$")
    ax.set_ylabel("两端电导 $G\\ (e^2/h)$")
    ax.set_title(f"(b) 干净条带电导 $G(m)$ 校准 ($M={M_clean},\\ L={L_clean}$)")
    ax.set_ylim(-0.05, 1.15)
    ax.legend(fontsize=8.3, loc="center right")
    ax.grid(True, alpha=0.25)

    # (c) 三种独立求解器在 12 个随机无序样本上的逐样本一致性检验
    ax = axes[1, 0]
    n_check = 12
    g_rgf_arr = np.zeros(n_check)
    g_kw_arr = np.zeros(n_check)
    g_inv_arr = np.zeros(n_check)
    for k in range(n_check):
        Vs = rng.uniform(-0.5 * 3.8, 0.5 * 3.8, size=(16, 8))
        Dm = sigma_0 if k % 2 == 0 else sigma_z
        SL, SR, _ = compute_lead_self_energies(0.05, 8, m_lead=2.0, u_lead=-1.0, eta_lead=1e-12)
        g_rgf_arr[k] = rgf_conductance(0.05, 8, 16, 2.2, Vs, Dm, SL, SR, eta_sample=1e-12)
        g_inv_arr[k] = direct_full_inversion_conductance(0.05, 8, 16, 2.2, Vs, Dm, SL, SR, eta_sample=1e-12)
        g_kw_arr[k] = kwant_conductance(0.05, 8, 16, 2.2, Vs, Dm, m_lead=2.0, u_lead=-1.0)

    sample_ids = np.arange(1, n_check + 1)
    ax.plot(sample_ids, g_kw_arr, "o-", color="#1f77b4", markersize=6.5, lw=1.6, label="Kwant 散射矩阵基准")
    ax.plot(sample_ids, g_rgf_arr, "x--", color="#ff7f0e", markersize=7.5, lw=1.6, label="自编 RGF 求解器")
    ax.plot(sample_ids, g_inv_arr, "+:", color="#2ca02c", markersize=7.5, lw=1.4, label="全矩阵直接求逆")
    max_err = np.max(np.abs(g_rgf_arr - g_kw_arr))
    ax.set_xlabel("随机无序样本编号")
    ax.set_ylabel("单样本电导 $G\\ (e^2/h)$")
    ax.set_title(f"(c) 逐样本交叉核对 (最大偏差 ${max_err:.1e}$)")
    ax.legend(fontsize=8.5, loc="lower right")
    ax.grid(True, alpha=0.25)

    # (d) 靠近临界点 m=1.9 与深拓扑区 m=1.5 的宽度收敛效应
    ax = axes[1, 1]
    ax.plot(M_list, G_m15, "o-", color="#2ca02c", lw=2.0, label="$m = 1.5$ ($\\xi \\approx 2$, 迅速量子化)")
    ax.plot(M_list, G_m19, "s-", color="#ff7f0e", lw=2.0, label="$m = 1.9$ ($\\xi \\approx 10$, 宽条带渐近收敛)")
    ax.axhline(1.0, color="#333333", ls=":", lw=1.2)
    ax.set_xlabel("条带横向宽度 $M$ (固定长宽比 $L = 3M$)")
    ax.set_ylabel("干净电导 $G\\ (e^2/h)$")
    ax.set_title("(d) 上下边缘态有限尺寸交叠效应 ($t_{\\mathrm{hyb}} \\propto e^{-M/\\xi}$)")
    ax.set_ylim(0.0, 1.08)
    ax.legend(fontsize=8.5, loc="lower right")
    ax.grid(True, alpha=0.25)

    fig.tight_layout()
    png_path = out_dir / "stage3_rgf_calibration.png"
    pdf_path = out_dir / "fig3_rgf_calibration.pdf"
    fig.savefig(png_path)
    fig.savefig(pdf_path)
    print(f"\n图像已保存至: {png_path} 与 {pdf_path}")


if __name__ == "__main__":
    main()
