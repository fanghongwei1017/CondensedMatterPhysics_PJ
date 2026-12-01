from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# ==========================================
# 任务 A-2 绘图脚本 1 (颜色与样式最终优化版): 绘制 \bar{m}(W) 曲线
# 严格遵循 pipeline 配色规范：\sigma_0 (蓝色实线), \sigma_z (橙色散点), \sigma_x (绿色点划线)
# 严格遵循 REVTEX 4.2 单栏 3.375 英寸宽度规范
# ==========================================

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 8,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 7,
    "figure.dpi": 300,
    "axes.linewidth": 0.8,
})

# 单栏精确宽度 3.375 英寸
fig, ax = plt.subplots(figsize=(3.375, 2.5))

# 加载数据
repo_root = Path(__file__).resolve().parents[2]
fig_dir = repo_root / "figs" / "trackA"
fig_dir.mkdir(parents=True, exist_ok=True)
data = np.load(repo_root / "data" / "trackA" / "trackA_phase_boundaries.npz")
W_curve = data["W_curve"]
m_bar_comm = data["m_bar_commuting"]  # s_D = +1 (\sigma_0 和 \sigma_z 理论重合)
m_bar_anti = data["m_bar_anticommuting"]  # s_D = -1 (\sigma_x 和 \sigma_y 理论重合)

# 1. \sigma_0: 蓝色实线
ax.plot(
    W_curve,
    m_bar_comm,
    label=r"$\sigma_0$ ($s_D=+1$)",
    color="#1f77b4",
    linewidth=1.8,
    linestyle="-",
)

# 2. \sigma_z: 橙色用点标记（采用 markevery=4 稀疏采样，避免与蓝色线条完全重叠遮挡）
ax.plot(
    W_curve,
    m_bar_comm,
    label=r"$\sigma_z$ ($s_D=+1$)",
    color="#ff7f0e",
    marker="o",
    markersize=3.5,
    markevery=4,
    linestyle="None",
)

# 3. \sigma_x: 绿色点划线
ax.plot(
    W_curve,
    m_bar_anti,
    label=r"$\sigma_x$ ($s_D=-1$)",
    color="#2ca02c",
    linewidth=1.5,
    linestyle="-.",
)

# 临界线
ax.axhline(
    2.0, color="gray", linestyle=":", linewidth=1.0, label=r"Critical line $\bar{m}=2$"
)

ax.set_xlabel(r"Disorder Strength $W$")
ax.set_ylabel(r"Renormalized Mass $\bar{m}$")
ax.set_xlim(0.0, 5.0)
ax.set_ylim(1.5, 3.0)
ax.grid(True, linestyle="--", alpha=0.4, linewidth=0.5)
ax.legend(frameon=True, loc="upper right", ncol=1)

plt.tight_layout()
plt.savefig(fig_dir / "trackA_m_bar_curve.pdf", format="pdf", bbox_inches="tight")
plt.savefig(fig_dir / "trackA_m_bar_curve.png", format="png", bbox_inches="tight")

print("[提示] 图 1 已保存至 figs/trackA/trackA_m_bar_curve.pdf 和 .png")
plt.show()