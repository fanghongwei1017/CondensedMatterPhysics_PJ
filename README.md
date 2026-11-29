# T04 · 无序 QWZ 模型的两端输运

凝聚态物理课程论文 B 部分。这里汇总输运论文稿、计算流程、逐样本数据和复现代码，供组内讨论与并稿。

## 从这里开始

| 文件 | 内容 |
| --- | --- |
| [输运论文稿](paper/trackB/B_transport.pdf) | 英文双栏稿，包含器件、算法、数据和结论。 |
| [数值方法与检验附录](paper/trackB/B_appendix.pdf) | 引线自能、逐列递推、Kwant 对照和收敛检验。 |
| [中文讲义](from_scratch/TrackB_lecture_zh.pdf) | 从洁净模型讲到无序输运。器件示意、加密扫描和圆柱尺寸对照分别在正文第 14、18、20 页。 |
| [复现说明](trackB/README.md) · [读图指南](trackB/读图与应用.md) | 逐步推导、环境、命令和数据字段。 |

![无序样品、半无限引线、两种横向边界和电导计算流程](figs/trackB/B-device-schematic.png)

## 主要结果

在同一个 Qi–Wu–Zhang 格点模型中比较四种局域在位无序。电子电导以一个电导量子为单位，记作 $g=G/(e^2/h)$。$W$ 是均匀分布的全宽。

| 问题 | 结果与对应图 |
| --- | --- |
| 哪些无序形成平台？ | 从洁净平庸相 $m=2.2$ 出发，标量无序 $\sigma_0$ 与随机质量无序 $\sigma_z$ 都形成接近 $g=1$ 的平台。$\sigma_x$ 和 $\sigma_y$ 在所扫描区间内未出现可分辨平台。[四种无序比较](figs/trackB/B-main.pdf) |
| 平台由哪里导电？ | 保持每个样品的无序场，比较开边条带与横向周期圆柱。$W=4$ 的平台在圆柱中受到显著抑制，支持边缘主导输运。[成对边界比较](figs/trackB/B-boundary.pdf) |
| 细化网格后看到什么？ | 在固定器件上以 $\Delta W=0.1$ 补点。$W=2.8$ 时，$\sigma_0$ 与 $\sigma_z$ 的平均电导分别为 $0.483\pm0.017$ 和 $0.114\pm0.007$。这组扫描分辨了有限尺寸下的平台起升差异。[局部加密](figs/trackB/B-grid-refinement.pdf) |
| 强无序差异在圆柱上还存在吗？ | $W=8.5$、$E_F=0$ 时，圆柱宽度从 20 增至 80，$\sigma_0$ 的典型电导从 $8.42\times10^{-4}$ 降至 $3.14\times10^{-6}$，$\sigma_z$ 从 $0.0914$ 增至 $0.2298$。较大宽度之间的随机质量电导差异与采样误差相近。热力学极限下的相判定需要更大尺度的体输运数据。[圆柱尺寸对照](figs/trackB/B-bulk-scaling.pdf) |

## 复现

在仓库根目录执行。依赖版本见 [环境文件](trackB/environment.yml)。已在 Windows 做本地复跑。

```sh
conda env create -f trackB/environment.yml
conda activate t04-b-transport
python -m trackB.clean_strip
python -m trackB.verify_kwant
```

干净条带的默认验证计算 $m=1.0,1.8,2.2$ 三个样品。下面两步用仓库里保存的逐样本数据重画新增结果图与示意图，适合先检查绘图是否能独立复现。

```sh
python figs/trackB/B-refined-plots.py
python figs/trackB/B-device-schematic.py
```

如需从随机场重新模拟 57 个新增参数点，把输出指向新的目录。统计脚本按默认数据目录取数。可在副本中用复算输出替换对应的 `.npz` 再对图。

```sh
python -m trackB.run_sweeps --suite additions --workers 4 --output rerun-data
```

论文使用 TeX Live 和 REVTeX，讲义另需 XeLaTeX 及中文字体。两个编译命令均从仓库根目录执行。

```sh
latexmk -cd -pdf paper/trackB/main.tex paper/trackB/appendix_only.tex
latexmk -cd -xelatex -jobname=TrackB_lecture_build from_scratch/TrackB_lecture_zh.tex
```

## 数据与代码

- [`data/trackB/`](data/trackB/) 保存逐样本 `.npz`。`g`、`log_g`、`n` 和 `metadata` 分别记录电导、对数电导、有效样本数及复现参数。[原扫描汇总](data/trackB/B_summary.csv) · [补算汇总](data/trackB/B_scan_additions.csv)
- [`trackB/`](trackB/) 包含递归格林函数、引线自能、批量扫描和 Kwant 核对代码。图与生成脚本见 [`figs/trackB/`](figs/trackB/)。
- [`paper/trackB/`](paper/trackB/) 包含论文 TeX、参考文献与附录。`from_scratch/` 保存中文讲义及其三组教学算例。论文中的正式扫描以 `trackB/` 代码和 `data/trackB/` 数据为准。

项目为课程论文工作稿。程序、扫描、图和文字曾使用 AI 协助。文献引用见论文和讲义的参考文献。
