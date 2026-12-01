# 矩阵无序对拓扑安德森绝缘体边缘与体输运的影响

**当前论文**　[16 页修订稿 PDF](paper/T04_PRB_矩阵无序_修订稿.pdf) · [LaTeX 源稿](paper/prb_submission/main_prb.tex) · [源稿与计算数据 ZIP](paper/T04_PRB_合稿源稿与计算.zip) · [17 幅图的索引](figs/trackB/README.md)

本项目在二维两轨道 Qi–Wu–Zhang（QWZ）模型中固定无序分布，比较同一晶胞内两轨道能量的同向偏移、反向偏移和轨道杂化。主要问题是，为什么标量无序与随机质量在弱无序下能产生相同的有效质量修正，在强无序下却有不同的零能输运？

### 主要结果

- 取平庸起点 $m=2.2$。在自洽玻恩近似（SCBA）中，标量无序 $\sigma_0$ 与随机质量 $\sigma_z$ 使有效质量减小，其零展宽实支在 $W_*=2.497$ 到达反转条件。轨道杂化无序 $\sigma_x,\sigma_y$ 使质量修正反号。这里 $W$ 是均匀分布的全宽。
- 在 $W=4$，两种对角无序的开边条带电导都接近 $e^2/h$。闭合横向边界会明显抑制输运，反射绕数、边界键流与体内局域陈标记支持手性边缘通道的解释。标量无序的周期样品在 $|E|<0.02$ 内已经出现体能级，近量子化平台可与低能体态共存。
- 在 $W=8.5$、$E_F=0$ 的周期圆柱上，固定长宽比并把宽度从 20 增至 80，标量无序的典型无量纲电导从 $8.42\times10^{-4}$ 降至 $3.14\times10^{-6}$，随机质量从 $0.0914$ 变为 $0.230$。后者保持逐构型的粒子–空穴对称性。当前尺寸范围支持零能体透射增强，对热力学极限能否形成扩散热金属仍无定论。

### 论文与各线材料

| 内容 | 入口 | 用途 |
| --- | --- | --- |
| 修订合稿 | [PDF](paper/T04_PRB_矩阵无序_修订稿.pdf) · [源稿与编译说明](paper/prb_submission/README_合稿说明.md) | 正文、附录和参考文献 |
| Track A 独立稿 | [A1345.pdf](A1345.pdf) · [A1345.tex](A1345.tex) · [提交内容与核查结果](docs/TrackA核查.md) | 理论分工的原稿，配有独立 SCBA 求解与相图 |
| 合稿的有效介质与体态计算 | [计算脚本](prb_calculations/) · [数据](data/prb_local/) · [图](figs/prb_local/) | SCBA、开边局域陈标记、双周期低能谱与逆参与率 |
| Track B 输运 | [求解器与扫描说明](trackB/README.md) · [输运数据](data/trackB/) · [独立交付版](paper/TrackB_PRB_独立交付版.pdf) | 递归格林函数、散射拓扑、波场及波导和电路模拟 |
| 教学与课题材料 | [七阶段建模](from_scratch/README.md) · [课题约定与文献](docs/README.md) | 从洁净能带到无序输运的算例、模型记号和分工 |
| 早期合稿 | [20 页合稿框架](paper/T04_PRB_合稿主框架.pdf) | 保留三线合并前的论文章节与图件布局 |

Track A 的独立计算可从[自能求解器](trackA_scba_solver.py)开始。三组绘图脚本分别生成[质量曲线](trackA_plot_m_bar.py)、[无序强度与裸质量平面](trackA_plot_phase_boundary.py)以及[无序强度与费米能平面](trackA_plot_phase_boundary_WEF.py)的结果。数值归档见 [trackA_phase_boundaries.npz](trackA_phase_boundaries.npz)。修订合稿图 5 使用的计算入口是 [scba_maps.py](prb_calculations/scba_maps.py)，两套计算可据此对照。

### 复现修订稿

仓库已包含论文引用的图。安装含 REVTeX 4.2、ctex、XeLaTeX 与 BibTeX 的 TeX Live 后，从仓库根目录执行以下命令，输出为 `paper/prb_submission/main_prb.pdf`。

```shell
cd paper/prb_submission
xelatex -halt-on-error main_prb.tex
bibtex main_prb
xelatex -halt-on-error main_prb.tex
xelatex -halt-on-error main_prb.tex
```

从归档数据重绘全部 17 幅图，可在仓库根目录按以下顺序运行。脚本会更新图目录中的对应文件。逐项重新计算的入口见[修订稿复现说明](paper/修订稿复现说明.md)。原有输运归档含 92 个 NPZ、22 个 CSV 和 3 个 JSON，字段与统计粒度见[输运数据说明](data/trackB/README.md)。

```shell
conda env create -f trackB/environment.yml
conda activate t04-b-transport
python rebuild_figures.py
```
