from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# ==========================================
# 任务 A-2 绘图脚本 3: 绘制 (W, E_F) 平面相界图 W_c(E_F)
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
    "axes.linewidth": 0.8,
})

# 单栏精确宽度 3.375 英寸
fig, ax = plt.subplots(figsize=(3.375, 2.5))

# 加载数据
repo_root = Path(__file__).resolve().parents[2]
fig_dir = repo_root / "figs" / "trackA"
fig_dir.mkdir(parents=True, exist_ok=True)
data = np.load(repo_root / "data" / "trackA" / "trackA_phase_boundaries.npz")
EF_array = data["EF_array"]
W_c_EF = data["W_c_EF"]

# 绘图
ax.plot(
    EF_array,
    W_c_EF,
    marker="s",
    markersize=3,
    color="#d62728",
    linewidth=1.5,
    label=r"$W_c(E_F)$ phase boundary",
)

ax.set_xlabel(r"Fermi Energy $E_F$")
ax.set_ylabel(r"Critical Disorder $W_c$")
ax.set_xlim(-0.5, 0.5)
ax.set_ylim(2.0, 3.0)
ax.grid(True, linestyle="--", alpha=0.4, linewidth=0.5)
ax.legend(frameon=True, loc="upper right")

plt.tight_layout()
plt.savefig(fig_dir / "trackA_phase_boundary_WEF.pdf", format="pdf", bbox_inches="tight")
plt.savefig(fig_dir / "trackA_phase_boundary_WEF.png", format="png", bbox_inches="tight")

print("[提示] 图 3 已保存至 figs/trackA/trackA_phase_boundary_WEF.pdf 和 .png")
plt.show()