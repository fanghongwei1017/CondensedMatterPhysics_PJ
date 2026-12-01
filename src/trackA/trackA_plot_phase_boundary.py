from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

# ==========================================
# 任务 A-2 绘图脚本 2: 绘制 W_c(m) 相界图
# 严格遵循 REVTEX 4.2 单栏 3.375 英寸宽度规范
# ==========================================

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 8,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 7.5,
    "figure.dpi": 300,
    "axes.linewidth": 0.8
})

# 单栏精确宽度 3.375 英寸
fig, ax = plt.subplots(figsize=(3.375, 2.5))

# 加载数据
repo_root = Path(__file__).resolve().parents[2]
fig_dir = repo_root / "figs" / "trackA"
fig_dir.mkdir(parents=True, exist_ok=True)
data = np.load(repo_root / "data" / "trackA" / "trackA_phase_boundaries.npz")
m_array = data["m_array"]
W_c_commuting = data["W_c_commuting"]

# 绘图
ax.plot(m_array, W_c_commuting, marker='o', markersize=3, color='#2ca02c', linewidth=1.5, label=r'$W_c(m)$ phase boundary')

ax.set_xlabel(r'Clean Mass Parameter $m$')
ax.set_ylabel(r'Critical Disorder $W_c$')
ax.set_xlim(2.0, 3.0)
ax.set_ylim(0.0, 6.0)
ax.grid(True, linestyle='--', alpha=0.4, linewidth=0.5)
ax.legend(frameon=True, loc='upper left')

plt.tight_layout()
plt.savefig(fig_dir / "trackA_phase_boundary_Wm.pdf", format="pdf", bbox_inches="tight")
plt.savefig(fig_dir / "trackA_phase_boundary_Wm.png", format="png", bbox_inches="tight")

print("[提示] 图 2 已保存至 figs/trackA/trackA_phase_boundary_Wm.pdf 和 .png")
plt.show()