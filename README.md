# 无序的矩阵结构与拓扑安德森绝缘体：Qi–Wu–Zhang 模型中的对比研究

> **T04 凝聚态物理课题仓库（量子输运数值 · 物理机制原理图 · 模块化 PRB 双栏论文 · 全套原始数据）**  
> Matrix Structure of Disorder and the Topological Anderson Insulator in the Two-Dimensional Qi–Wu–Zhang Model

本仓库收录二维两带陈绝缘体 **Qi–Wu–Zhang (QWZ) 模型**在四种完备 Pauli 矩阵无序 $V_{\mathbf{r}}D$（$D \in \{\sigma_0, \sigma_z, \sigma_x, \sigma_y\}$）及一般厄米混合无序下的**完整理论推导、大规模非微扰递归格林函数（RGF）量子输运代码、实空间波束/键流成像、超材料实验模拟、117 组逐样本数据集以及中文 PRB 双栏论文源码与终稿**。

---

## 快速导航（Start Here）

| 核心模块 | 关键入口文件 | 内容概览 |
| :--- | :--- | :--- |
| **三人合稿 PRB 主框架** | [`paper/T04_PRB_合稿主框架.pdf`](paper/T04_PRB_合稿主框架.pdf) | 中文 `REVTeX 4.2` 双栏完整物理版（20 页，16 图 2 表），含完整解析推导、B 线全套结果及 A/C 线标准合入接口 |
| **B 线独立交付版论文** | [`paper/TrackB_PRB_独立交付版.pdf`](paper/TrackB_PRB_独立交付版.pdf) | B 线独立可编译中文 PRB 双栏论文（16 页），与合稿共享同一套 `B_*.tex` 模块 |
| **LaTeX 源码与合稿说明** | [`paper/prb_submission/`](paper/prb_submission/README_合稿说明.md) | 模块化 `.tex` 源文件、APS 标准 `refs_t04.bib` 与合稿编译指南 |
| **核心输运求解与扫描包** | [`trackB/`](trackB/README.md) | 表面格林函数、按列 RGF、`Kwant` 机器精度核验、散射绕数、超长条带及光子/电路模拟 |
| **七阶段渐进建模脚本** | [`from_scratch/`](from_scratch/README.md) | `stage1`–`stage7` 从零推导与数值实验脚本（洁净边缘态 $\to$ 玻恩自能 $\to$ RGF 仪器 $\to$ 实空间波场成像） |
| **16 幅论文矢量图与脚本** | [`figs/trackB/`](figs/trackB/README.md) | 4 幅核心物理机制原理图 + 12 幅数值与实空间成像组图（PDF 矢量图 + PNG 预览） |
| **逐样本原始数据集** | [`data/trackB/`](data/trackB/README.md) | 全部参数点的逐构型 `.npz` 原始电导数据及 25 张 `.csv/.json` 统计汇总与基准核验表 |
| **课题规范与专题文档** | [`docs/`](docs/README.md) | 全组统一记号约定、三线协同研究 Pipeline 与人工超材料实验映射备忘 |

---

## 核心物理主线与机制图示

我们在统一的实空间紧束缚哈密顿量（平庸绝缘起点 $m = 2.2,\ E_F = 0$，均匀分布全宽 $W$，电导单位 $e^2/h$）下，贯通**弱—中—强三重无序尺度**回答三个核心物理问题：

![全组三线交汇总览图](figs/trackB/prb_fig1_merge_B.png)

### 1. 洁净典型手性边缘态的诞生与半无限电极谷动量匹配（第 II 节）
- **边界质量畴壁锁死**：在 $(\pi,\pi)$ 谷连续展开下，体内能带反转区（$M_{\mathrm{in}}=m-2<0$）与外侧真空（$M_{\mathrm{out}}>0$）构成 Jackiw–Rebbi 变号畴壁；一阶边界微分方程 $q_y \to -\mathrm{i}\partial_y$ 筛除发散分支，将下/上边界束缚态严格锁死在正交赝自旋本征态 $\chi_\mp$（$\langle\sigma_x\rangle = \mp 1$），赋予反向手性群速度 $v_x = \pm 1$。
- **引线谷动量匹配**：当拓扑低能态位于 $(\pi,\pi)$ 谷时，左右半无限引线必须在 $k_y = \pi$ 截面具备穿过费米能的实动量行波通道［如匹配接触 $(m_{\mathrm{lead}}=2, u_{\mathrm{lead}}=-1)$］方能实现无反射注入（$T \to 1$）。

![洁净晶格跃迁、畴壁锁死与引线谷动量匹配](figs/trackB/prb_schem_edge_and_valley.png)

### 2. 弱至中等无序：彩虹图求和、对易符号律与单轨道能级钉扎（第 III 节）
- **矩阵对易选择定则**：自洽玻恩近似（SCBA）对所有非交叉嵌套“彩虹图”精确求和，在二次动量曲率项 $+\frac{1}{2}q^2\sigma_z$ 协同下，质量重整化符号由 $D\sigma_z D = s_D\sigma_z$ 唯一决定：
  - **对易组 $[D,\sigma_z]=0$（$\sigma_0, \sigma_z,\ s_D=+1$）**：单粒子自能逐位恒等，使有效质量 $\bar{m}$ 减小越过 $\bar{m}=2$（$W_* \approx 2.50$），诱导出历经**有谱隙 TAI-I** 与**迁移率隙 TAI-II**（跨过散射率开启点 $W_\Gamma = 4.854$）的精确量子化平台 $\langle G\rangle \to e^2/h$；
  - **反对易组 $\{D,\sigma_z\}=0$（$\sigma_x, \sigma_y,\ s_D=-1$）**：使 $\bar{m}$ 增大，既禁阻平庸侧 TAI，又在洁净拓扑侧（$m=1.8$）提前抹平陈绝缘体平台。
- **单轨道能级钉扎与镜像移窗**：单轨道无序 $D_{A,B}=(\sigma_0\pm\sigma_z)/2$ 因纯轨道布洛赫态零振幅湮灭（如 $D_A|(\pi,\pi),B\rangle = 0$ 将能级严格钉扎在 $-0.20$）与有效化学势移动，将量子化平台镜像推至 $E_F \in [-0.38,-0.20]$ 或 $[+0.20,+0.38]$。

![费曼图结构、对易符号律、迁移率隙与单轨道钉扎](figs/trackB/prb_schem_feynman_and_matrix.png)

### 3. 二维实空间波束/键流微观成像与超长条带跨边衰减（第 IV 节）
- **四物相实空间直接成像**：左端口稳态注入波强 $n_{\mathrm{inj}}(x,y)$ 与有向键流直观拍下入射波在十倍于洁净能隙的强随机势（$W=4.0 \gg \Delta_{\mathrm{clean}}=0.40$）中自动汇聚为紧贴下边缘的单向手性束流；闭合横向边界为周期圆柱后透射率骤降逾 $20\text{--}30$ 个数量级，扭转圆柱反射矩阵给出严格整数绕数 $Q = -1$。
- **超平均场有限宽衰减分异**：固定宽度 $M=40$ 将长度拉长 48 倍至 $L=1920$ 时，破缺粒子–空穴对称性的 $\sigma_0$ 因隙内水坑“踏脚石”跨边隧穿衰减至 $G_{\mathrm{typ}}=0.545\,e^2/h$，而精确保持对称性的 $\sigma_z$ 仍高达 $0.9998\,e^2/h$。

![左端口注入散射波束在四种物相中的实空间成像](figs/trackB/prb_B_wave_imaging.png)

### 4. 强无序端对称类分道與人工超材料可检验预言（第 V–VI 节）
- **A 类局域 vs. D 类零能模共振逾渗**：在边缘平台瓦解后的强无序端（$W \gtrsim 6$），单样本破坏粒子–空穴对称性的 $\sigma_0$（Altland–Zirnbauer **A 类**）单调指数安德森局域化；严格保持 $\sigma_x H^*\sigma_x = -H$ 的随机质量无序 $\sigma_z$ 同构于手性 $p_x+\mathrm{i}p_y$ 波超导 BdG 模型（**D 类**），在 $E_F=0,\ 6 \le W \le 12$ 区间通过负质量缺陷岛边界的 **Majorana–Shockley 零能模**共振逾渗维持反常增长的体透射，对 $\Delta E_F = 10^{-4}$ 微调与对称动能项 $-t_0(\cos k_x+\cos k_y)\sigma_0$ 呈雪崩敏感，直至超强无序 $W \ge 13$ 下最终局域化。
- **人工超材料硬件方案**：给出飞秒激光直写螺旋光子波导阵列的**子晶格选择性准能窗平移**预言，以及双节点有源 QWZ 拓扑电路（含运算放大器负阻抗变换器 INIC）中边缘平台（$Q_{\mathrm{eff}} \sim 150$）与 D 类体退局域（$Q_{\mathrm{eff}} \gtrsim 5\times 10^3$）的元件品质因数判据。

![全无序相图全景、跨边隧穿与 D 类零能模逾渗机制](figs/trackB/prb_schem_phases_and_classD.png)

![螺旋光子波导与双节点有源拓扑电路硬件蓝图](figs/trackB/prb_schem_metamaterials.png)

---

## 仓库目录结构

```text
CondensedMatterPhysics_PJ/
├── README.md                              # 仓库主文档（物理概览、目录导航与复现说明）
├── paper/                                 # 论文 PDF 终稿与模块化 LaTeX 源码
│   ├── T04_PRB_合稿主框架.pdf              # 三人合稿中文 PRB 双栏完整物理版（20 页）
│   ├── TrackB_PRB_独立交付版.pdf           # B 线独立可编译中文 PRB 双栏版（16 页）
│   └── prb_submission/                    # REVTeX 4.2 + ctex 模块化源文件与 BibTeX 文献库
├── trackB/                                # 核心量子输运求解器、系综扫描与超材料模拟包
│   ├── environment.yml                    # Conda 环境依赖定义
│   ├── clean_strip.py / strip_transport.py# 表面格林函数与按列 RGF 核心求解器
│   ├── run_sweeps.py                      # 多进程并行无序系综扫描引擎
│   ├── verify_kwant.py / verify_eta.py    # Kwant 散射矩阵机器精度对标与虚部收敛核验
│   ├── review_scba.py / review_strong.py  # SCBA 标度、强无序对数方差与对称电极分析
│   ├── review_generalized_born.py         # 单轨道能谱移窗、连续混合 D(θ) 与显式 PHS 破缺
│   ├── review_current.py / review_topology_proof.py # 二维键流成像、反射绕数 Q 与超长条带
│   ├── wang_benchmark.py                  # 二维 D 类 p+ip 超导热金属文献基准复现
│   └── photonic_counterpart.py            # 螺旋光子波导 Floquet 演化与有源拓扑电路损耗模拟
├── from_scratch/                          # 七阶段渐进式从零建模与物理图像验证脚本 (stage1–stage7)
├── figs/trackB/                           # 论文全部 16 幅矢量组图/原理图 (.pdf/.png) 与绘图脚本
├── data/trackB/                           # 117 组逐样本原始数据 (.npz) 与统计/核验汇总表 (.csv/.json)
└── docs/                                  # 全组参数记号冻结约定、三线协同 Pipeline 与专题文档
```

---

## 快速复现与编译指南

所有命令均在**仓库根目录**执行。

### 1. 配置 Python 环境与求解器基准核验
```bash
conda env create -f trackB/environment.yml
conda activate t04-b-transport

# 洁净条带基准与 Kwant 散射矩阵逐样本机器精度核对（最大绝对误差 < 7.3e-9 e^2/h）
python -m trackB.clean_strip
python -m trackB.verify_kwant
python -m trackB.verify_disorder
```

### 2. 一键重绘论文全部 16 幅 PRB 矢量组图与物理原理图
利用 `data/trackB/` 中已保存的逐样本数据集，直接复现正文与附录的全部图形：
```bash
python figs/trackB/build_prb_physics_schematics.py
python figs/trackB/build_prb_trackB_figures.py
python figs/trackB/build_prb_extended_figures.py
python figs/trackB/B-device-schematic.py
```

### 3. 按阶段运行从零建模物理验证脚本（`from_scratch/`）
```bash
python from_scratch/stage1_clean_qwz.py
python from_scratch/stage2_scba_and_symmetry.py
python from_scratch/stage3_rgf_instrument.py
python from_scratch/stage7_wave_imaging_and_dos.py
```

### 4. 重新运行大规模无序系综扫描（可选）
```bash
# 将重算结果输出至独立目录 rerun-data（避免覆盖基准归档数据）
python -m trackB.run_sweeps --suite all --workers 8 --output rerun-data
```

### 5. 编译中文 PRB 双栏论文（需 TeX Live `xelatex` + `bibtex` + `revtex4-2`）
```bash
cd paper/prb_submission

# 编译全组合稿主框架 -> ../T04_PRB_合稿主框架.pdf
xelatex -interaction=nonstopmode main_prb.tex
bibtex main_prb
xelatex -interaction=nonstopmode main_prb.tex
xelatex -interaction=nonstopmode main_prb.tex

# 编译 B 线独立交付版 -> ../TrackB_PRB_独立交付版.pdf
xelatex -interaction=nonstopmode trackB_standalone.tex
bibtex trackB_standalone
xelatex -interaction=nonstopmode trackB_standalone.tex
xelatex -interaction=nonstopmode trackB_standalone.tex
```
