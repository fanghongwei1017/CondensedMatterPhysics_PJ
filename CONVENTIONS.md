# C 线与合稿的数值约定

供 A、B、C 三人审阅。模型、无序分布及分工沿用[项目约定与计划](docs/T04-课程论文-约定与计划.md)。下列规则用于识别这次新增的 C 线数据。

## 4. 随机数与独立样本

线编号 A、B、C 分别为 1、2、3。C 线使用 NumPy 的 `default_rng(SeedSequence([3, kind, round(4*W), sample, L]))`。无序类型 `s0`, `sz`, `sx`, `sy` 分别编号 0、1、2、3。$W$ 是均匀分布的全宽，以 0.25 为单位编码，$W=0$、$W=15$ 分别对应编号 0、60。样本编号从 0 开始。第五项 $L$ 为边长，使不同尺寸的样本使用独立的随机流。每个数据文件的 `seeds` 字段保存逐样本的种子。

各线可追加自己的种子分量，复算时应使用对应文件及原脚本的规则。尤其是 B 线存量输运数据，`src/trackB/run_sweeps.py` 用 `round(1000*W)` 编码 $W$。合稿已有 `data/bulk/` 的标记、能谱也分别由 `src/bulk/marker_scan.py`、`src/bulk/spectra_torus.py` 生成，有各自的种子约定。

## 8. 局域陈标记的符号

取占据投影 $P$ 为 $E<0$ 的本征态投影，$Q=1-P$。晶胞面积取一，局域陈标记为 $c(\mathbf r)=-4\pi\,\mathrm{Im}\sum_\alpha\langle\mathbf r\alpha|PxQyP|\mathbf r\alpha\rangle$。在 $W=0$、$L=24$ 的开边界样品上，中心体区均值在 $m=+1$ 时约为 $-1$，在 $m=-1$ 时约为 $+1$。这与取 Berry 联络 $A=i\langle u|\nabla_{\mathbf k}u\rangle$ 时的占据带陈数一致。若将 $m=2.2$ 平台的标记幅值与正的电导放在同图，可绘制 $-\bar c$ 或 $|\bar c|$，并在纵轴注明具体取法。

## 9. 稿件语言与 AI 使用

按 2026-12-03 C 线交接记录，小组准备中英文内容。完整双稿或一份主稿附另一种语言题目和摘要，具体形式及目录安排待小组确定。当前中文主稿使用 XeLaTeX。C 的记录确认课程允许使用 AI，论文中需要声明；使用范围、记录与待定事项见 [AI_USAGE.md](AI_USAGE.md)。
