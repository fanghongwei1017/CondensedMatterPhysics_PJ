# 从洁净能带到无序输运的七个算例

这些脚本从同一个两轨道 QWZ 哈密顿量出发，依次计算能带、自能、两端电导和散射波场。阅读时可对照[修订稿](../paper/T04_PRB_矩阵无序_修订稿.pdf)。论文采用 $T_\mu=(\sigma_z+\mathrm{i}\sigma_\mu)/2$ 作为正向跃迁，坐标取向为 $(k_x,k_y)$。在这一约定下，占据下带在 $0<m<2$ 时的陈数为 $-1$，在 $-2<m<0$ 时为 $+1$。

| 入口 | 计算内容 | 对应修订稿 |
| --- | --- | --- |
| [stage1_clean_qwz.py](stage1_clean_qwz.py) | 在布里渊区积分求陈数，打开横向边界得到条带能谱和边缘态剖面 | II.A |
| [stage2_scba_and_symmetry.py](stage2_scba_and_symmetry.py) | 迭代求四种 Pauli 无序的 SCBA 自能，单独检验各构型的粒子–空穴对称性 | II.A、III.A |
| [stage3_rgf_instrument.py](stage3_rgf_instrument.py) | 从半无限引线表面格林函数得到自能，将按列递推的电导与直接求逆和 Kwant 散射解对照 | II.B、附录 B |
| [stage4_tai_and_cylinder.py](stage4_tai_and_cylinder.py) | 比较不同轨道无序在平庸侧和拓扑侧的输运，以及闭合条带边界对电导的影响 | III.B、IV.B |
| [stage5_strong_disorder.py](stage5_strong_disorder.py) | 比较强无序下平均电导与典型电导，考察有限尺寸标度及偏离零能的响应 | V.A |
| [stage6_phase_diagrams.py](stage6_phase_diagrams.py) | 扫描 $(W,m)$ 和 $(W,E_F)$，将有限条带电导与有效质量及谷带边条件对照 | III |
| [stage7_wave_imaging_and_dos.py](stage7_wave_imaging_and_dos.py) | 由左引线注入的格林函数计算实空间波场，并演示采用高斯展宽的体态密度 | IV.B、V.C |

正文的左引线注入态密度图调用第七阶段的波场函数。正文的体谱图对双周期样品的低能本征值直接分窗计数，同时测量距零最近态的逆参与率，计算入口为 [spectra_torus.py](../src/bulk/spectra_torus.py)。修订稿全部图件可用[统一绘图脚本](../scripts/rebuild_figures.py)重绘。

### 运行算例

在仓库根目录按[环境文件](../src/trackB/environment.yml)配置并激活 Python 环境后，可单独运行某个阶段。前两个算例使用 NumPy 与 Matplotlib，第三阶段及依赖它的脚本还需要 Kwant，第七阶段使用 SciPy 的稀疏线性求解器。各阶段将 PDF、PNG 及相应的数值输出写在脚本所在目录。

```shell
conda env create -f src/trackB/environment.yml
conda activate t04-b-transport
python examples/stage1_clean_qwz.py
python examples/stage7_wave_imaging_and_dos.py
```
