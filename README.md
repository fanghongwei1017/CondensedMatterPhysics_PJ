# 矩阵无序对拓扑安德森绝缘体边缘与体输运的影响

**当前论文**　[16 页修订稿 PDF](paper/T04_PRB_矩阵无序_修订稿.pdf) · [LaTeX 源稿](paper/prb_submission/main_prb.tex) · [源稿与计算数据 ZIP](paper/T04_PRB_合稿源稿与计算.zip) · [17 幅图的索引](figs/README.md)

本项目在二维两轨道 Qi–Wu–Zhang（QWZ）模型中固定无序分布，比较同一晶胞内两轨道能量的同向偏移、反向偏移和轨道杂化。主要问题是，为什么标量无序与随机质量在弱无序下能产生相同的有效质量修正，在强无序下却有不同的零能输运？

## 主要结果

- 取平庸起点 $m=2.2$。在自洽玻恩近似（SCBA）中，标量无序 $\sigma_0$ 与随机质量 $\sigma_z$ 使有效质量减小，其零展宽实支在 $W_*=2.497$ 到达反转条件。轨道杂化无序 $\sigma_x,\sigma_y$ 使质量修正反号。这里 $W$ 是均匀分布的全宽。
- 在 $W=4$，两种对角无序的开边条带电导都接近 $e^2/h$。闭合横向边界会明显抑制输运，反射绕数、边界键流与体内局域陈标记支持手性边缘通道的解释。标量无序的周期样品在 $|E|<0.02$ 内已经出现体能级，近量子化平台可与低能体态共存。
- 在 $W=8.5$、$E_F=0$ 的周期圆柱上，固定长宽比并把宽度从 20 增至 80，标量无序的典型无量纲电导从 $8.42\times10^{-4}$ 降至 $3.14\times10^{-6}$，随机质量从 $0.0914$ 变为 $0.230$。后者保持逐构型的粒子–空穴对称性。当前尺寸范围支持零能体透射增强，对热力学极限能否形成扩散热金属仍无定论。

## 文件怎么找

`paper/` 收录论文和独立分稿，`src/` 存放计算及作图代码，`data/` 存放数值结果，`figs/` 存放生成的图。后三个目录使用相同的三个子目录名，同一行即可从代码追到数据和图。

| 研究内容 | 计算与绘图 | 数值数据 | 图件与对应论文 |
| --- | --- | --- | --- |
| Track A 原始理论分工。计算不同无序通道的自能及质量反转线 | [src/trackA](src/trackA/) | [data/trackA](data/trackA/) | [三幅独立图](figs/trackA/) · [三页分稿](paper/trackA/A1345.pdf) · [逐项复核](docs/TrackA核查.md) |
| Track B 输运。比较开边条带和周期圆柱的电导、反射绕数和边界电流 | [src/trackB](src/trackB/README.md) | [data/trackB](data/trackB/README.md) | [输运图](figs/trackB/) · [独立交付稿](paper/trackB/TrackB_PRB_独立交付版.pdf) |
| 合稿的体态诊断。给出有效介质质量与展宽，计算实空间局域陈标记、双周期低能谱和逆参与率 | [src/bulk](src/bulk/) | [data/bulk](data/bulk/) | [合稿图件](figs/bulk/) · [理论章节](paper/prb_submission/A_born.tex) |

### 稿件与课题资料

- 阅读当前论文，打开 [16 页修订稿](paper/T04_PRB_矩阵无序_修订稿.pdf)。编辑论文，从 [main_prb.tex](paper/prb_submission/main_prb.tex) 进入；各节与参考文献都在同一目录。
- [独立复现 ZIP](paper/T04_PRB_合稿源稿与计算.zip) 收录这版论文发表到仓库时的代码、数据与图件，解压后按包内 README 运行。日常修改与计算使用本仓库目录。
- [课题分工与文献](docs/README.md) 和 [七阶段教学算例](examples/README.md) 分别供查阅研究约定和学习数值方法。合稿前的 [20 页框架](paper/archive/T04_PRB_合稿主框架.pdf) 单独归档。

## 从数据生成论文

从仓库根目录运行以下命令，先安装环境，再用归档数据重绘整篇论文的 17 幅图。若只需编译论文，可以直接使用仓库内的成图。

```shell
conda env create -f src/trackB/environment.yml
conda activate t04-b-transport
python scripts/rebuild_figures.py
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
