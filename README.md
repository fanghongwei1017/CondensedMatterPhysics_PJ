# 矩阵无序对拓扑安德森绝缘体边缘与体输运的影响

**当前论文**　[21 页修订稿 PDF](paper/T04_PRB_矩阵无序_修订稿.pdf) · [LaTeX 源稿](paper/prb_submission/main_prb.tex) · [收尾交付与审校说明](docs/HANDOFF_收尾交付与审校说明.md) · [22 幅图的索引](figs/README.md)

本项目在二维两轨道 Qi–Wu–Zhang（QWZ）模型中固定无序分布，比较同一晶胞内两轨道能量的同向偏移、反向偏移和轨道杂化。主要问题是，为什么标量无序与随机质量在弱无序下能产生相同的有效质量修正，在强无序下却有不同的零能输运？

## 主要结果

- 取平庸起点 $m=2.2$。在自洽玻恩近似（SCBA）中，标量无序 $\sigma_0$ 与随机质量 $\sigma_z$ 使有效质量减小，其零展宽实支在 $W_*=2.497$ 到达反转条件；弱无序下四通道局域陈标记无需拟合参数即可坍缩至洁净模型的一阶玻恩质量曲线，尺寸斜率变号区间为 $2.25<W_{c1}<2.5$。轨道杂化无序 $\sigma_x,\sigma_y$ 使质量修正反号且能隙始终不闭合。这里 $W$ 是均匀分布的全宽。
- 在 $W=4$--$4.5$，两种对角无序的开边条带电导均接近 $e^2/h$。闭合横向边界会明显抑制输运，反射绕数、边界键流与 $40\times40$ 方片 50 样本中心局域陈标记［$\sigma_z$ 达 $-0.998(2)$，$\sigma_0$ 达 $-0.909(12)$ 并随尺寸单调流向 $-1$］共同支持手性边缘通道的解释。$L\le64$ 周期体谱表明两通道在平台区均满足体局域特征，但 $W=4$ 时标量无序最低体能级已低至 $|E|\approx2.1\times10^{-3}$，说明近量子化平台可与局域低能体态共存。
- 强无序下两通道分道扬镳：在 $W=8.5$、$E_F=0$ 的周期圆柱上固定长宽比并将宽度从 20 增至 80，标量无序（A 类）典型电导从 $8.42\times10^{-4}$ 降至 $3.14\times10^{-6}\,e^2/h$，体谱在 $W_{c2}=7.1(2)$ 后迅速局域化且零能态密度平坦；保持逐构型粒子–空穴对称性的随机质量（D 类）典型电导由 $0.0914$ 变为 $0.230\,e^2/h$，并在 $6\lesssim W\lesssim10$ 保持 $D_2>1$、不下降的 $\langle r\rangle$ 与向零能上升的体态密度，至 $W=12$--$13$ 附近才转入局域区。当前尺寸范围（$M\le80$、$L\le64$）尚不能将热力学极限扩散热金属与极宽临界区截然分开。

## 文件怎么找

`paper/` 收录论文和独立分稿，`src/` 存放计算及作图代码，`data/` 存放数值结果，`figs/` 存放生成的图。后三个目录使用相同的三个子目录名，同一行即可从代码追到数据和图。

| 研究内容 | 计算与绘图 | 数值数据 | 图件与对应论文 |
| --- | --- | --- | --- |
| Track A 原始理论分工。计算不同无序通道的自能及质量反转线 | [src/trackA](src/trackA/) | [data/trackA](data/trackA/) | [三幅独立图](figs/trackA/) · [三页分稿](paper/trackA/A1345.pdf) · [逐项复核](docs/TrackA核查.md) |
| Track B 输运。比较开边条带和周期圆柱的电导、反射绕数和边界电流 | [src/trackB](src/trackB/README.md) | [data/trackB](data/trackB/README.md) | [输运图](figs/trackB/) · [独立交付稿](paper/trackB/TrackB_PRB_独立交付版.pdf) |
| Track C 实空间拓扑与体谱。局域陈标记（50--100 样本，$L\le40$）、周期体谱（100 样本，$L\le64$）与文献基准 | [trackC](trackC/) · [figs/C](figs/C/) | [data/C](data/C/) · [数据清单](data/MANIFEST.md) | [6 幅正式图](figs/C/) · [结果摘要](trackC/RESULTS.md) |
| 合稿有效介质与总览图。SCBA 自能/展宽图及联合 B/C 线的总览图（另归档早期过渡版小样本数据） | [src/bulk](src/bulk/) | [data/bulk](data/bulk/) | [合稿图件](figs/bulk/) · [理论章节](paper/prb_submission/A_born.tex) |

### 稿件与课题资料

- 阅读当前论文，打开 [21 页修订稿](paper/T04_PRB_矩阵无序_修订稿.pdf)。编辑论文，从 [main_prb.tex](paper/prb_submission/main_prb.tex) 进入；各节与参考文献都在同一目录。
- 收尾审校与跨线检查入口见 [收尾交付与审校说明](docs/HANDOFF_收尾交付与审校说明.md)。[课题分工与文献](docs/README.md) 和 [七阶段教学算例](examples/README.md) 分别供查阅研究约定和学习数值方法。早期 [20 页框架](paper/archive/T04_PRB_合稿主框架.pdf) 与 12/4 过渡快照 `paper/T04_PRB_合稿源稿与计算.zip` 仅作历史归档。

## 从数据生成论文

从仓库根目录运行以下命令，先安装环境，再用归档数据重绘 B 线与总览/SCBA 图及 C 线 6 幅正式图。若只需编译论文，可以直接使用仓库内的成图。

```shell
conda env create -f src/trackB/environment.yml
conda activate t04-b-transport
python scripts/rebuild_figures.py
for f in marker_vs_W marker_maps marker_benchmark marker_born_mass spectral_strong dos_zero_energy; do python figs/C/$f.py; done
```

使用带 REVTeX 4.2 和 ctex 的 TeX Live，从仓库根目录执行：

```shell
cd paper/prb_submission
xelatex -halt-on-error main_prb.tex
bibtex main_prb
xelatex -halt-on-error main_prb.tex
xelatex -halt-on-error main_prb.tex
```

输出为 `paper/prb_submission/main_prb.pdf`。逐项重新计算 SCBA、体态及输运数据的方法见[修订稿复现说明](paper/修订稿复现说明.md)。
