from pathlib import Path

import numpy as np

# ==========================================
# 任务 A-2: SCBA 全参数扫描脚本 (复数自能 + 160x160 向量化网格版)
# ==========================================

# 1. 构建 160x160 布里渊区离散动量网格 (严格符合 pipeline 精度要求)
N_k = 160
k_1d = np.linspace(-np.pi, np.pi, N_k, endpoint=False)
kx, ky = np.meshgrid(k_1d, k_1d, indexing='ij')
sin_k_sq = np.sin(kx) ** 2 + np.sin(ky) ** 2
cos_k_sum = np.cos(kx) + np.cos(ky)


def scba_step_vectorized(Sigma_0, Sigma_z, W, m, EF, eta=1e-3):
    """
    向量化计算全布里渊区求和，完整保留复数自能 (Re Sigma_0 与 Im Sigma_0)
    """
    # 引入微小因果展宽 +1j*eta 保证推迟格林函数解析性
    tilde_E = (EF - Sigma_0) + 1j * eta
    m_bar = m + Sigma_z

    d_z = m_bar + cos_k_sum
    denom = tilde_E ** 2 - (sin_k_sq + d_z ** 2)

    factor = (W ** 2) / 12.0
    # 矩阵均值即对应 BZ 积分 \int d^2k / (2pi)^2
    new_Sigma_0 = factor * np.mean(tilde_E / denom)
    new_Sigma_z = factor * np.mean(d_z / denom)

    return new_Sigma_0, new_Sigma_z


def solve_scba_complex(W, m, EF, s_D=1, max_iter=300, tol=1e-6):
    """
    复数定点混合迭代求解器
    """
    if W == 0:
        return 0.0j, float(m), 0.0

    sig_0 = -0.01j  # 给出微小负虚部初值，引导收敛到物理推迟解 (Im Sigma_0 <= 0)
    sig_z = 0.0 + 0.0j

    for _ in range(max_iter):
        calc_0, calc_z = scba_step_vectorized(sig_0, sig_z, W, m, EF)
        calc_z *= s_D

        # 阻尼混合迭代
        next_0 = 0.5 * sig_0 + 0.5 * calc_0
        next_z = 0.5 * sig_z + 0.5 * calc_z

        if abs(next_0 - sig_0) < tol and abs(next_z - sig_z) < tol:
            sig_0, sig_z = next_0, next_z
            break
        sig_0, sig_z = next_0, next_z

    # 有效质量取重整化质量的实部，同时返回 Sigma_0 供提取 E_bar 和 Im(Sigma_0)
    m_bar = m + sig_z.real
    return sig_0, m_bar, sig_z.real


if __name__ == "__main__":
    print("=== 开始执行 T04 A线任务 A-2 全参数扫描 (160x160 向量化复数版) ===")

    # (A) 扫描 1: 固定 E_F = 0, 扫描 m ∈ [2.0, 3.0] 提取相界 W_c(m)
    m_array = np.linspace(2.0, 3.0, 21)
    W_scan_grid = np.linspace(0.0, 8.0, 81)
    W_c_commuting = []

    print("\n--- 正在计算 W_c(m) [对易无序 s_D = +1] ---")
    for m in m_array:
        # 物理特判：当 m = 2.0 时，干净系统本身就在临界点，W_c 严格为 0
        if np.isclose(m, 2.0):
            W_c = 0.0
            W_c_commuting.append(W_c)
            print(f"m = {m:.2f} | 临界无序 W_c = {W_c:.4f}")
            continue

        m_bars = []
        for W in W_scan_grid:
            _, m_bar, _ = solve_scba_complex(W, m, EF=0.0, s_D=1)
            m_bars.append(m_bar)

        m_bars = np.array(m_bars)
        # 寻找 m_bar 穿过 2.0 的位置 (只在 W > 0 的区间寻找)
        idx = np.where((W_scan_grid > 0) & (m_bars <= 2.0))[0]
        if len(idx) > 0:
            i = idx[0]
            W_c = W_scan_grid[i - 1] + (2.0 - m_bars[i - 1]) * (W_scan_grid[i] - W_scan_grid[i - 1]) / (
                        m_bars[i] - m_bars[i - 1])
        else:
            W_c = np.nan
        W_c_commuting.append(W_c)
        print(f"m = {m:.2f} | 临界无序 W_c = {W_c:.4f}")

    # (B) 扫描 2: 固定 m = 2.2, 扫描 E_F ∈ [-0.5, 0.5] 提取相界 W_c(E_F)
    EF_array = np.linspace(-0.5, 0.5, 21)
    W_c_EF = []

    print("\n--- 正在计算 W_c(E_F) [固定 m = 2.2] ---")
    for ef in EF_array:
        m_bars = []
        for W in W_scan_grid:
            _, m_bar, _ = solve_scba_complex(W, m=2.2, EF=ef, s_D=1)
            m_bars.append(m_bar)

        m_bars = np.array(m_bars)
        idx = np.where(m_bars <= 2.0)[0]
        if len(idx) > 0 and idx[0] > 0:
            i = idx[0]
            W_c = W_scan_grid[i - 1] + (2.0 - m_bars[i - 1]) * (W_scan_grid[i] - W_scan_grid[i - 1]) / (
                        m_bars[i] - m_bars[i - 1])
        else:
            W_c = np.nan
        W_c_EF.append(W_c)
        print(f"E_F = {ef:+.2f} | 临界无序 W_c = {W_c:.4f}")

    # (C) 保存完整数据 (含默认的 m=2.2, E_F=0 曲线数据及全参数相界)
    W_curve = np.linspace(0.0, 5.0, 51)
    m_bar_comm = []
    m_bar_anti = []
    im_sigma_comm = []
    e_bar_comm = []

    for W in W_curve:
        s0_c, mb_c, _ = solve_scba_complex(W, m=2.2, EF=0.0, s_D=1)
        _, mb_a, _ = solve_scba_complex(W, m=2.2, EF=0.0, s_D=-1)
        m_bar_comm.append(mb_c)
        m_bar_anti.append(mb_a)
        im_sigma_comm.append(s0_c.imag)
        e_bar_comm.append(0.0 - s0_c.real)

    data_dir = Path(__file__).resolve().parents[2] / "data" / "trackA"
    data_dir.mkdir(parents=True, exist_ok=True)
    np.savez(data_dir / "trackA_phase_boundaries.npz",
             m_array=m_array,
             W_c_commuting=np.array(W_c_commuting),
             EF_array=EF_array,
             W_c_EF=np.array(W_c_EF),
             W_curve=W_curve,
             m_bar_commuting=np.array(m_bar_comm),
             m_bar_anticommuting=np.array(m_bar_anti),
             im_sigma_commuting=np.array(im_sigma_comm),
             e_bar_commuting=np.array(e_bar_comm),
             N_k=N_k,
             version="6.0_vectorized")

    print("\n[完成] 160x160 向量化全参数扫描秒级完成！所有数据已保存至 data/trackA/trackA_phase_boundaries.npz。")