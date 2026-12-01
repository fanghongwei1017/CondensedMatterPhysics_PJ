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

修订稿图 12 调用第七阶段的注入波场函数。图 15 对双周期样品的低能本征值直接分窗计数，并测量距零最近态的逆参与率，计算入口为 [spectra_torus.py](../prb_calculations/spectra_torus.py)。各图的实际数据来源见[修订稿图件索引](../figs/trackB/README.md)。

### 运行算例

在仓库根目录配置并激活 [trackB 环境](../trackB/environment.yml) 后，可单独运行某个阶段。例如

```shell
conda activate t04-b-transport
python from_scratch/stage1_clean_qwz.py
python from_scratch/stage7_wave_imaging_and_dos.py
```
