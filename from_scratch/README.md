# 七阶段渐进式从零建模脚本（`from_scratch/`）

本目录提供一套不依赖黑箱封装、从洁净哈密顿量一步步推导搭建至实空间波场成像的 **7 个递进式 Python 物理实验脚本**（已清理早期过渡版旧讲义文件，所有正式推导与结论已完整并入 [`../paper/T04_PRB_合稿主框架.pdf`](../paper/T04_PRB_合稿主框架.pdf)）。

## 脚本阶段说明

| 阶段脚本 | 对应物理主题与验证目标 | 对应论文章节 |
| :--- | :--- | :--- |
| [`stage1_clean_qwz.py`](stage1_clean_qwz.py) | 洁净 QWZ 体能带、单位球面缠绕陈数 $C$、开边条带能谱及 $(\pi,\pi)$ 谷质量畴壁手性边缘态波函数 $\chi_\mp$ 验证 | 第 II.A 节 |
| [`stage2_scba_and_symmetry.py`](stage2_scba_and_symmetry.py) | 四种 Pauli 无序的自洽玻恩有效质量 $\bar{m}(W)$ 迭代求解与单样本粒子–空穴对称性 $\pm E_n$ 本征谱数值核对 | 第 II.A、III.A 节 |
| [`stage3_rgf_instrument.py`](stage3_rgf_instrument.py) | 半无限引线 $(\pi,\pi)$ 谷动量匹配对比、López–Sancho 双倍层表面格林函数与按列 RGF 仪器搭建校准 | 第 II.B 节、附录 B |
| [`stage4_tai_and_cylinder.py`](stage4_tai_and_cylinder.py) | 平庸起点 $m=2.2$ 下四通道 TAI 平台涌现、洁净拓扑侧 $m=1.8$ 反向破缺及开边条带 vs. 周期圆柱几何手术 | 第 III.B、IV.B 节 |
| [`stage5_strong_disorder.py`](stage5_strong_disorder.py) | 强无序端 $W=8.5$ 下 A 类（$\sigma_0$）指数局域与 D 类（$\sigma_z$）零能体退局域尺寸标度及 $E_F$ 微调雪崩 | 第 V.A 节 |
| [`stage6_phase_diagrams.py`](stage6_phase_diagrams.py) | 二维 $(W,m)$ 与 $(W,E_F)$ 平面电导相图及单轨道选择性无序 $D_{A,B}$ 的镜像能窗平移 | 第 III.C 节 |
| [`stage7_wave_imaging_and_dos.py`](stage7_wave_imaging_and_dos.py) | 左端口稳态注入二维实空间散射波强 $n_{\mathrm{inj}}(x,y)$ 四物相成像与周期边界零能体态密度奇异峰计算 | 第 IV.B、V.C 节 |

## 运行方式

在仓库根目录激活 `t04-b-transport` 环境后直接运行任意阶段脚本：

```bash
conda activate t04-b-transport
python from_scratch/stage1_clean_qwz.py
python from_scratch/stage7_wave_imaging_and_dos.py
```
