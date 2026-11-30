# T04 小组 PRB 双栏合稿工程说明（完整物理版 · 无页数限制）

本目录按照 `T04-研究pipeline与分工.pdf` 与 `T04-课程论文-约定与计划.md` 构建了**三人合稿的中文 PRB 双栏（`REVTeX 4.2` + `ctex`）完整物理版主框架**与 **B 线独立可编译交付版**。遵照最新修订要求，**已彻底删除原附录 D（个人贡献说明与分数分配）**，且不做人为页数压缩，将洁净手性边缘态解析诞生、电极谷动量匹配、费曼图适用边界、一般厄米矩阵代数、二维实空间键流与波束成像、强无序乘性统计与对称性破缺以及人工超材料实验预言全部完整呈现。

## 1. 核心产物路径

- **全组合稿主框架 PDF**：`../T04_PRB_合稿主框架.pdf`（由 `main_prb.tex` 编译生成）
- **B 线独立可编译交付 PDF**：`../TrackB_PRB_独立交付版.pdf`（由 `trackB_standalone.tex` 编译生成，共享同一套 `B_*.tex` 模块）
- **全部 PRB 标准矢量图（含 4 幅核心物理机制原理图 `prb_schem_*.pdf` 与 12 幅数值组图，STIX 衬线字体、统一记号 $G\ (e^2/h)$、$\langle G\rangle$、$G_{\mathrm{typ}}$）**：`../../figs/trackB/prb_*.pdf` 及 `B-device-schematic.pdf`、`B-review-current.pdf`

## 2. 模块化合稿文件结构

| 文件 | 归属 | 章节对应与合稿替换方式 |
| :--- | :--- | :--- |
| `main_prb.tex` | 全组总控 | 中文 PRB 双栏总控入口，统一宏包、记号定义与参考文献调用（仅含附录 A–C，无附录 D） |
| `AC_interfaces.tex` | A + C 槽位与共用理论 | 完整编写了第 I 节引言、第 II.A 节（含典型手性边缘态从边界畴壁微分方程的逐步解析推导）、第 III.A 节（彩虹图 vs. 交叉干涉图、对易符号律与二次动量对数积分）、第 V.B 节（D 类 $p+\mathrm{i}p$ 超导映射与 Majorana–Shockley 零能模机理）及附录 A/C 框架，并用色框标出 A/C 组图合入槽位 |
| `B_sec2_method.tex` | **B 线正文** | 第 II.B 节：推迟格林函数精确母方程、Schur 补引线自能、洁净边缘态验证与半无限电极 $(\pi,\pi)$ 谷动量匹配物理（`prb_B_clean_and_leads.pdf`）、器件示意图及四类散射/空间观测量 |
| `B_sec3_weak.tex` | **B 线正文** | 第 III.B–C 节：四种 Pauli 无序主电导曲线、涨落双峰与 $m=1.8+\sigma_x$ 反向破缺（`prb_B_main_weak.pdf`）；穿透深度标度 $x=M(2-\bar{m})$、跨越 $W_\Gamma=4.854$ 的 TAI-II 迁移率隙窗口、一般厄米矩阵恒等式、单轨道全能谱扫描与连续混合 $D(\theta)$（`prb_B_scba_and_mixing.pdf` + `tab:B_orbital`） |
| `B_sec4_edge.tex` | **B 线正文** | 第 IV.B 节：单构型二维纵向有向键流分布（`B-review-current.pdf`）、四物相左注入实空间波束密度成像（`prb_B_wave_imaging.pdf`）、配对条带—圆柱系综统计、双向注入边缘翻转、反射绕数 $Q=-1$ 及 $L=1920$ 超长条带衰减标度（`prb_B_edge_topology.pdf`） |
| `B_sec5_strong.tex` | **B 线正文** | 第 V.A 节：乘性透射级联与对数正态矩偏离、$W=8.5$ 条带—圆柱尺寸标度、对称 $\sigma_z$ 链引线核验与 $\ln M$ 拟合、$6\le W\le 15$ 退局域上界与对数方差反转、$E_F$ 微调雪崩及显式晶格 PHS 破缺 $-t_0(\cos k_x+\cos k_y)\sigma_0$（`prb_B_strong_scaling.pdf` + `prb_B_strong_mechanisms.pdf`） |
| `B_sec6_exp_conclusion.tex` | **B 线 + 全组结论** | 第 VI 节：螺旋光子波导阵列（子晶格选择性激光写入能窗平移预言）与双节点有源 QWZ 拓扑电路（品质因数 $Q_{\mathrm{eff}}$ 存活门槛，`prb_B_exp_counterparts.pdf`）及全文三尺度总结 |
| `B_appendix.tex` | **B 线附录** | 附录 B：López–Sancho 双倍层迭代方程、RGF 按列递推、`Kwant` 机器精度交叉验证、散射绕数 50,000 轮 Bootstrap 置信区间表及两项外部文献基准复现（`prb_B_app_benchmarks.pdf`） |
| `trackB_standalone.tex` | **B 线独立版** | 独立编译输出 `../TrackB_PRB_独立交付版.pdf`（无附录 D） |
| `refs_t04.bib` | 全组共用 | 完整 APS 标准 BibTeX 文献库 |

## 3. 编译命令（Windows TeX Live `xelatex` + `bibtex`）

注意保持入口 `.tex` 文件名为纯英文（避免 Windows 版 8-bit `bibtex.exe` 处理中文 `\jobnameNotes.bib` 报错），编译完成后复制到 `paper/` 根目录：

```powershell
cd d:\Admin-Data\Desktop\凝聚态物理论文\paper\prb_submission
xelatex -interaction=nonstopmode main_prb.tex
bibtex main_prb
xelatex -interaction=nonstopmode main_prb.tex
xelatex -interaction=nonstopmode main_prb.tex
Copy-Item main_prb.pdf ..\T04_PRB_合稿主框架.pdf -Force
```
