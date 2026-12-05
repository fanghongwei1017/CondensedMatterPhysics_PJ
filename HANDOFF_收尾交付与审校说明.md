# T04 课程论文合稿收尾交付与审校说明

> **交付日期**：2026-12-05  
> **对应 Git 基线**：`fanghongwei1017/CondensedMatterPhysics_PJ` 分支 `main`（提交 `81ab53f` 之后的最新同步）  
> **当前成稿**：`paper/T04_PRB_矩阵无序_修订稿.pdf`（20 页，REVTeX 4.2 PRB 双栏，22 幅图，3 张表，32 条引用，零编译错误、零未定义引用/文献、零 Overfull `\hbox`）  
> **关键时间节点**（见 `docs/T04-课程论文-约定与计划.md`）：**12/6 24:00 初稿提交**；12/7–12/9 互评；12/17 17:00 终稿提交。

本交付包面向 **A/B/C 三线组员及其 AI 审校/写作代理（Claude / Codex / Antigravity 等）**。包内保留了与 Git 仓库一致的相对目录结构，包含完整 LaTeX 源稿、已编译 PDF、全部 22 幅图、三条研究线的支撑数值数据、统计分析脚本、84 项单元测试与核查记录，**解压后即可离线编译、逐数核对并继续修改完善合稿**。

---

## 一、已完成的主体合稿工作（请在此基础上收尾，勿误回退）

1. **引言与物理全景图（图 1、图 2）**：
   - 图 1（`paper/prb_submission/physical_picture.tex`）已改为 PRB 克制学术配色的 TikZ 方案 C（无序强度定性主轴 + 4 张对齐机制卡片）。
   - 图 2（`figs/bulk/overview.pdf`，由 `src/bulk/overview.py` 生成）已将陈标记曲线由早期 8 样本 $L=24$ 升级为 **C 线正式 50 样本 $L=40$ 数据**（`data/C/C_marker_{s0,sz,sx}_m2.2_E0_L40.npz`）。
2. **Track A 理论审核与修订**：
   - 已逐项复算审核 Track A 提交 `61c8222`（详见 `docs/TrackA核查.md`），在 `A_born.tex` 中补入一阶玻恩质量反转显式公式 $W_c^{(1)}(m)=\sqrt{12(m-2)/I(m)}$，并在 `A_appendix.tex` 保留完整自能选支、收敛与网格检验。
3. **Track C 正式生产数据与 6 幅定稿图全面接入**：
   - 两轮正式计算共 13,760 个标记样本 + 15,000 个周期体谱样本，全部通过 `pytest trackC/tests`（84/84 通过）与 7 项云端试算逐样本验收（最大绝对差 $\le 3.2\times 10^{-13}$）。
   - 6 幅单栏 PDF（`figs/C/*.pdf`）及全部正式统计数（`trackC/analysis_output.txt`、`data/C/C_analysis.json`）已接入正文第 II C、III A、III C、IV A、V C、VI B 节及附录 C（图 7、11、12、18、19、22 与表 III）。
4. **双语摘要、参考文献与 AI 声明框架**：
   - `main_prb.tex` 已含同步更新的中英文摘要；`refs_t04.bib` 已补入经 Crossref 核对的 `Oganesyan2007`、`Atas2013`、`Slevin2009`、`Mildenberger2007` 并修正 `BiancoResta2011` 页码为 `241106(R)`；`B_sec6_exp_conclusion.tex` 文末已设 `\section*{人工智能工具使用声明}`。

---

## 二、待组员完成的收尾修改与审校清单

### 【P0】12/6 提交初稿前必须处理

1. **作者信息与版头格式**（`paper/prb_submission/main_prb.tex` 第 33–35 行）
   - 目前为占位 `\author{凝聚态物理课程 T04 小组}` 与 `\noaffiliation`。
   - 请确认三人真实姓名、署名顺序、学号/院系（或按课程要求是否匿名/双语标题），并同步核查 `\hypersetup{pdfauthor=...}` 元数据。

2. **三方会签 AI 使用声明与补全 `AI_USAGE.md`**
   - 检查 `paper/prb_submission/B_sec6_exp_conclusion.tex` 末尾 `\section*{人工智能工具使用声明}` 措辞，确认是否符合任课老师/助教要求。
   - 根目录 `AI_USAGE.md` 目前已记录 B 线、C 线与合稿的使用情况，**缺少 Track A 条目**；请 A 线组员补充一行实际使用说明（若未使用亦请注明“未使用”以保持记录完整）。

3. **原文复核 C 线标注的 3 条文献细节**（源自 `trackC/RESULTS.md` §6，此前仅核对过摘要）
   - `Slevin2009`（PRB 80, 041304(R)）：核实 $\nu=2.59$ 数值与 Chalker–Coddington 模型定义；确认正文中“固定 $\nu=2.59$、不宣称独立测定 $\nu$”的表述严谨无误。
   - `Mildenberger2007`（PRB 75, 245321）：核实第 V C 节中关于 D 类热金属对数发散态密度与直接平台转变 $\rho(E)\sim|E|\ln(1/|E|)$ 的转述；另可评估是否在讨论 Griffiths 稀有构型效应时补引 Mildenberger *et al.*, Phys. Rev. B **73**, 121301(R) (2006)。
   - `Ulcakar2026`（`arXiv:2606.03426`）：提交前再检索一次是否已有正式期刊卷页号，并核实 $W_c=6.01(2)$ 与本文无序宽度 $W$ 定义一致。

4. **全稿物理口径与“不要写过头”红线终审**（对照 `trackC/RESULTS.md` §6 与 `docs/TrackA核查.md`）
   - 确认全文任何角落（含中英文摘要、引言、第 IV/V 节、结论、图 1 文字）均满足：
     - **不**宣称当前尺寸（输运 $M\le80$、周期谱 $L\le64$、标记 $L\le40$）已证明 $\sigma_z$ 在热力学极限存在扩散热金属相（应表述为“在所及尺寸无局域化迹象，与 D 类热金属行为相容，但不能与极宽临界区截然分开”）。
     - **不**把 $7.5\times10^{-4}<|E|<2.4\times10^{-2}$ 上约 1.5 个数量级的 DOS 上升写死为“确证对数发散”，需保留“无法区分对数律与弱幂律”及“Griffiths 稀有构型也可抬升零能 DOS”的说明。
     - $W_{c1}$ 给出区间 $2.25<W_{c1}<2.5$（线性内插 2.36 仅作参考）。
     - $\sigma_0$ 在 $L=40$ 的平台值 $-0.91(1)$ 明确为有限尺寸值（且 $\mathrm{d}\bar c/\mathrm{d}\ln L=-0.12(4)$ 单调趋近 $-1$），**不**写成“量子化失效”。
     - 明确标度拟合固定了 $\nu=2.59$，本数据无法独立约束 $\nu$；明确 $\sigma_y$ 标记仅算至 $L=24$（$\sigma_x$ 有 $L=24,32,40$）。

---

### 【P1】强烈建议在初稿/互评前打磨

1. **审阅第 19–20 页浮动体排布与 4 条 `float is stuck` 提示**
   - `main_prb.tex` 沿用了 `revtex4-2` 的 `nofloatfix` 选项，编译日志有 4 条无害的 `LaTeX Warning: A float is stuck`。目前 20 页整体视觉紧凑，但 **表 III 与图 22（附录 C）浮动到了第 20 页，与参考文献第 19–32 条同页**。
   - 若组员希望附录图表完全出现在参考文献之前，可尝试微调 `C_marker_appendix.tex` 中 `table*` 字体/间距或将 `main_prb.tex` 选项改为 `floatfix` 后重新逐页检查 PDF 是否有空白页。
2. **局部中文排版与语言润色**
   - 第 11 页右栏底部（`B_sec5_strong.tex` 第 31 行）与第 4 页右栏（`C_marker_method.tex` / `C_spectra_method.tex`）有几处 `Underfull \hbox`（因行内长公式跨行导致字距略拉宽），微调断句即可消除。
   - 通读全稿统一符号与术语：例如正文各处对局域陈标记体均值统一用 $\bar c$（图 2 用 $-\langle\bar c\rangle$，已于第 II C 节与图 2 注说明）、无量纲电导 $g=G/(e^2/h)$、粒子–空穴对称性破折号统一为 `--`。
3. **参考文献核查与清理**
   - `paper/prb_submission/refs_t04.bib` 共 43 条，其中正文实引 32 条，另有 11 条未引用备用条目（`Anderson1958`, `Klitzing1980`, `TKNN1982`, `BHZ2006`, `Konig2007`, `WuReview2016`, `Ludwig1994`, `Fulga2020`, `Liu2020`, `Zhang2021`, `Haldane1988`）。可评估引言是否补引部分奠基文献，或终稿前清理未用条目。
   - 核对 B 线独有而不在 `paper/refs_check.md` 中的 9 条文献（`Datta1995`, `MacKinnon1985`, `Fulga2012`, `JackiwRebbi1976`, `Khudaiberdiev2025`, `Anderson1980Log`, `Titum2015`, `Lee2018Circuit`, `Hofmann2019`）的作者、年份、卷页与 DOI。

---

### 【P2】面向 12/17 终稿与复现包完善

1. **稿件语言形态决策**（`CONVENTIONS.md` §9）：确认最终交稿仅需“中文主稿 + 英文标题摘要”，还是需另备完整英文版。
2. **统一绘图脚本与清理旧过渡文件**：目前 `scripts/rebuild_figures.py` 重绘 `figs/trackB/` 与 `figs/bulk/`，C 线 6 图通过 `figs/C/*.py` 独立运行；终稿前可将 6 个 C 线脚本并入 `rebuild_figures.py`，并决定是否从仓库移除已不再引用的旧过渡文件（`figs/bulk/marker_maps.pdf`、`figs/bulk/spectra_torus.pdf`、`data/bulk/marker_*`、`data/bulk/spectra_*` 以及旧快照 `paper/T04_PRB_合稿源稿与计算.zip`）。

---

## 三、交付包目录结构与“现行有效 vs 历史留档”说明

> **给 AI Agent 的重要提示**：审校正文数值时，请务必读取下表中标注为 **【现行有效】** 的数据文件；`data/bulk/marker_*` 与 `data/bulk/spectra_*` 是 C 线正式数据合入前的早期小样本（8 构型 / 32 构型）留档，**正文已全部替换为 `data/C/`，切勿混用！**

```text
T04_PRB_合稿收尾交付包/
├── HANDOFF_收尾交付与审校说明.md     # 本文件（收尾审校总入口）
├── README.md                         # 仓库总览（已同步至 20 页 / 22 图）
├── CONVENTIONS.md                    # 三线共享模型、符号与随机种子约定
├── AI_USAGE.md                       # AI 工具使用台账（待 Track A 补录）
├── requirements-ci.txt               # C 线与基础数值依赖
│
├── paper/
│   ├── T04_PRB_矩阵无序_修订稿.pdf   # 【现行有效】已编译 20 页成稿 PDF
│   ├── 修订稿复现说明.md             # 完整复现命令说明
│   ├── refs.bib & refs_check.md      # C 线 Crossref 逐条核对记录（61 条）
│   ├── prb_submission/               # 【现行有效】LaTeX 源稿目录（无临时编译垃圾）
│   │   ├── main_prb.tex              # 主入口（含中英文摘要、\graphicspath）
│   │   ├── refs_t04.bib              # 合稿文献库（实引 32 条）
│   │   ├── AC_interfaces.tex         # 引言、第 II A 节、第 V B 节及章节编排宏
│   │   ├── physical_picture.tex      # 图 1（TikZ 方案 C 全文物理全景图）
│   │   ├── overview.tex              # 图 2（引入 figs/bulk/overview.pdf）
│   │   ├── A_born.tex / A_appendix.tex              # 第 III A 节（含图 6、7）与附录 A
│   │   ├── B_sec2_method.tex ~ B_sec6_exp_conclusion.tex / B_appendix.tex  # B 线正文与附录 B
│   │   ├── C_marker_method.tex / C_spectra_method.tex                      # 第 II C 节
│   │   ├── C_marker_results.tex / C_spectra_results.tex                    # 第 IV A、V C 节
│   │   ├── C_marker_appendix.tex                                           # 附录 C（表 III、图 22）
│   │   └── README_合稿说明.md / trackB_standalone.tex
│   ├── trackA/                       # 【历史对照】Track A 原始三页分稿 A1345.tex/.pdf
│   └── trackB/读图与应用.md           # 【参考说明】B 线各图详细读图指南
│
├── figs/
│   ├── README.md                     # 【现行有效】22 幅图总索引
│   ├── bulk/                         # 【现行有效】overview.pdf（图 2）、scba_diagnostics.pdf（图 6）
│   ├── C/                            # 【现行有效】6 幅 C 线正式图 PDF 及同名重绘脚本 .py
│   ├── trackB/                       # 【现行有效】13 幅 B 线正式图 PDF
│   └── trackA/                       # 【历史对照】Track A 原始 3 幅独立图 PDF
│
├── data/
│   ├── MANIFEST.md                   # C 线正式 22 个数据文件清单
│   ├── C/                            # 【现行有效】C 线全部正式数据（20 个 npz + 洁净扫描 + C_analysis.json）
│   ├── trackB/                       # 【现行有效】B 线全部输运与实验模拟数据（118 文件 + README.md）
│   ├── bulk/                         # 【部分有效】scba_maps.npz & scba_resolution.csv 为现行有效；
│   │                                 #            marker_* & spectra_* 为早期小样本留档（正文已停用）
│   └── trackA/                       # 【历史对照】trackA_phase_boundaries.npz
│
├── trackC/                           # 【现行有效】C 线全部计算/分析代码、84 项单元测试、RESULTS.md、analysis_output.txt
├── src/                              # 【现行有效】bulk/（overview.py, scba_maps.py）、trackB/、trackA/
├── scripts/rebuild_figures.py        # B 线与 bulk 图统一重绘脚本
├── examples/                         # 七阶段教学与波场成像辅助模块
└── docs/                             # 课题计划、文献导读 PDF、分工 PDF、Track A 核查、B 线实验对应文档
```

> **说明**：为控制交付包体积并避免误用旧版本，本 ZIP 未打包 Git 仓库中的三份历史归档大文件：`paper/archive/T04_PRB_合稿主框架.pdf`、`paper/trackB/TrackB_PRB_独立交付版.pdf`、`paper/T04_PRB_合稿源稿与计算.zip`（旧 12/4 快照），以及 `figs/bulk/` 中已退役的两幅旧图（`marker_maps.pdf`、`spectra_torus.pdf`）。上述归档仍在 GitHub 仓库中完整保留。

---

## 四、正文图表、章节与支撑数据全量映射表

### 4.1 章节编辑入口

| 章节 | 标题 | 页码 | 源码文件 | 归属 |
| --- | --- | --- | --- | --- |
| I | 引言 | p.1–3 | `AC_interfaces.tex`, `physical_picture.tex`, `overview.tex` | 合稿 / C / B |
| II A | 两轨道模型、质量反转与边缘态 | p.2 | `AC_interfaces.tex` | A |
| II B | 两端电导、键电流与散射绕数 | p.2–4 | `B_sec2_method.tex` | B |
| II C | 占据态的实空间拓扑标记与体能谱 | p.4–6 | `C_marker_method.tex`, `C_spectra_method.tex` | C |
| III A | 矩阵结构与有效质量的重整化 | p.6–7 | `A_born.tex` | A + C（图 7） |
| III B | 无序诱导与破坏电导平台 | p.6–8 | `B_sec3_weak.tex` | B |
| III C | 平台起升、电导与谱隙、单轨道能窗 | p.7–9 | `B_sec3_weak.tex` | B |
| IV A | 电导平台上的体拓扑响应 | p.9–11 | `C_marker_results.tex` | C |
| IV B | 边界条件、手性电流与有限宽度效应 | p.10–13 | `B_sec4_edge.tex` | B |
| V A | 平台终止后的体输运与零能对称性 | p.11–14 | `B_sec5_strong.tex` | B |
| V B | 随机质量的粒子–空穴对称性 | p.14 | `AC_interfaces.tex` | A |
| V C | 周期体系的能级统计、逆参与率标度与低能态密度 | p.14–16 | `C_spectra_results.tex` | C |
| VI A–B | 实验对应与结论 + AI 使用声明 | p.16–17 | `B_sec6_exp_conclusion.tex` | B / 合稿 |
| 附录 A | 有效介质的推迟分支与单轨道能窗 | p.16–17 | `A_appendix.tex` | A |
| 附录 B | 输运递推、绕数校准与有限尺寸检验 | p.17–19 | `B_appendix.tex` | B |
| 附录 C | 局域陈标记的数值核验、窗口收敛与文献基准 | p.18–20 | `C_marker_appendix.tex` | C |

### 4.2 全部 22 幅图与 3 张表溯源表

| 编号 | 标签 | 页码 | 图像/表格来源 | 绘图/生成脚本 | 核心支撑数据 |
| --- | --- | --- | --- | --- | --- |
| 图 1 | `fig:physical_picture` | p.3 | `physical_picture.tex`（TikZ） | 直接编译 | 全文定性总览 |
| 图 2 | `fig:merge_overview` | p.3 | `figs/bulk/overview.pdf` | `src/bulk/overview.py` | `data/trackB/B_summary.csv`, `data/C/C_marker_*_L40.npz`, `data/bulk/scba_maps.npz` |
| 图 3 | `fig:B_device` | p.4 | `figs/trackB/B-device-schematic.pdf` | `src/trackB/B-device-schematic.py` | 几何示意图 |
| 图 4 | `fig:schem_edge_valley` | p.5 | `figs/trackB/prb_schem_edge_and_valley.pdf` | `src/trackB/build_prb_physics_schematics.py` | 解析示意 |
| 图 5 | `fig:B_clean_leads` | p.5 | `figs/trackB/prb_B_clean_and_leads.pdf` | `src/trackB/build_prb_extended_figures.py` | 洁净晶格现场计算 |
| 图 6 | `fig:scba_diagnostics` | p.7 | `figs/bulk/scba_diagnostics.pdf` | `src/bulk/scba_maps.py` | `data/bulk/scba_maps.npz`, `scba_resolution.csv` |
| 图 7 | `fig:C_born_mass` | p.7 | `figs/C/marker_born_mass.pdf` | `figs/C/marker_born_mass.py` | `data/C/C_marker_*_L24.npz`, `C_marker_clean_m1.9-3_E0_L24.npz` |
| 图 8 | `fig:B_weak` | p.8 | `figs/trackB/prb_B_main_weak.pdf` | `src/trackB/build_prb_trackB_figures.py` | `data/trackB/B_*_g_*.npz`, `B_summary.csv`, `B_scan_additions.csv` |
| 图 9 | `fig:schem_feynman` | p.8 | `figs/trackB/prb_schem_feynman_and_matrix.pdf` | `src/trackB/build_prb_physics_schematics.py` | 机制示意 |
| 图 10 | `fig:B_scba_mix` | p.10 | `figs/trackB/prb_B_scba_and_mixing.pdf` | `src/trackB/build_prb_extended_figures.py` | `data/trackB/B_generalized_born.json`, `B_summary.csv` |
| 图 11 | `fig:C_marker_vs_W` | p.11 | `figs/C/marker_vs_W.pdf` | `figs/C/marker_vs_W.py` | `data/C/C_marker_{s0,sz,sx}_m2.2_E0_L{24,32,40}.npz` |
| 图 12 | `fig:C_markermaps` | p.11 | `figs/C/marker_maps.pdf` | `figs/C/marker_maps.py` | `data/C/C_marker_{s0,sz,sx}_m2.2_E0_L40.npz` |
| 图 13 | `fig:B_current_map` | p.12 | `figs/trackB/B-review-current.pdf` | `src/trackB/review_current.py` | `data/trackB/B_review_current.npz` |
| 图 14 | `fig:B_edge` | p.12 | `figs/trackB/prb_B_edge_topology.pdf` | `src/trackB/build_prb_trackB_figures.py` | `data/trackB/B_topology_proof.json`, `B_review_current.npz` |
| 图 15 | `fig:B_wave` | p.13 | `figs/trackB/prb_B_wave_imaging.pdf` | `src/trackB/build_prb_extended_figures.py` | `examples/stage7_wave_imaging_and_dos.py` |
| 图 16 | `fig:B_strong` | p.13 | `figs/trackB/prb_B_strong_scaling.pdf` | `src/trackB/build_prb_trackB_figures.py` | `data/trackB/B_bulk_size_g_*.npz`, `B_review_strong*.csv` |
| 图 17 | `fig:B_strong_mech` | p.14 | `figs/trackB/prb_B_strong_mechanisms.pdf` | `src/trackB/build_prb_extended_figures.py` | `data/trackB/B_review_contacts*.csv`, `B_generalized_born.json` |
| 图 18 | `fig:C_spectral_strong` | p.15 | `figs/C/spectral_strong.pdf` | `figs/C/spectral_strong.py` | `data/C/C_spec_{s0,sz}_m2.2_E0_L{32,48,64}pbc.npz` |
| 图 19 | `fig:C_dos_zero` | p.15 | `figs/C/dos_zero_energy.pdf` | `figs/C/dos_zero_energy.py` | `data/C/C_spec_{s0,sz}_m2.2_E0_L{32,48,64}pbc.npz` |
| 图 20 | `fig:B_exp` | p.17 | `figs/trackB/prb_B_exp_counterparts.pdf` | `src/trackB/photonic_counterpart.py` | `data/trackB/B_photonic_counterpart.json` |
| 图 21 | `fig:B_benchmarks` | p.19 | `figs/trackB/prb_B_app_benchmarks.pdf` | `src/trackB/build_prb_trackB_figures.py` | `data/trackB/B_wang_*.npz`, `B_review_controls*.csv` |
| 图 22 | `fig:C_benchmark` | p.20 | `figs/C/marker_benchmark.pdf` | `figs/C/marker_benchmark.py` | `data/C/C_marker_s0_m-1_E0_L{16,24,32,40}.npz` |
| 表 I | `tab:B_orbital` | p.9 | `B_sec3_weak.tex` | `src/trackB/review_generalized_born.py` | `data/trackB/B_generalized_born.json` |
| 表 II | `tab:B_winding_ci` | p.19 | `B_appendix.tex` | `src/trackB/journal_winding_check.py` | `data/trackB/B_topology_proof.json` |
| 表 III | `tab:C_marker_sweep` | p.20 | `C_marker_appendix.tex` | `trackC/analyze.py` | `data/C/C_analysis.json`, `trackC/analysis_output.txt` |

---

## 五、给 AI Agent 的一键核查指南（Verification Playbook）

解压本交付包后，在交付包根目录运行下列命令即可独立完成从单元测试、数据核对到 PDF 编译的全链路验收：

### 5.1 编译论文并自动检查日志
```bash
cd paper/prb_submission
xelatex -interaction=nonstopmode -halt-on-error main_prb.tex
bibtex main_prb
xelatex -interaction=nonstopmode -halt-on-error main_prb.tex
xelatex -interaction=nonstopmode -halt-on-error main_prb.tex
# 核对：零 Error、零 Undefined reference/citation、零 Overfull \hbox
# 确认无误后覆盖正式输出：cp main_prb.pdf ../T04_PRB_矩阵无序_修订稿.pdf
```

### 5.2 复核 C 线全部统计数字、测试与图件（约 1–2 分钟）
```bash
python -m pytest trackC/tests -q            # 预期：84 passed
python trackC/check_against_pilot.py        # 预期：7 个参考文件全部逐样本一致，max diff <= 3.2e-13
python trackC/analyze.py                    # 重新计算全部 C 线数字，与 trackC/analysis_output.txt 和 data/C/C_analysis.json 比对
for f in marker_vs_W marker_maps marker_benchmark marker_born_mass spectral_strong dos_zero_energy; do
  python figs/C/$f.py
done
python src/bulk/overview.py                 # 重绘图 2（联合 B 线电导与 C 线 L=40 陈标记）
```
> **环境提示**：Windows 下部分精简版 Python 的 SciPy 调用 `eigh(driver="evr")` 可能触发 LAPACK 异常（`0xc06d007f`），建议优先使用 Conda / MKL / OpenBLAS 完整环境（参见 `src/trackB/environment.yml` 与 `requirements-ci.txt`）。

### 5.3 核查 B 线与 A 线数据
- **B 线数据汇总核对**：检查 `data/trackB/B_summary.csv`、`B_scan_additions.csv`、`B_topology_proof.json`、`B_generalized_born.json`、`B_photonic_counterpart.json` 与 `B_sec3_weak.tex`–`B_sec6_exp_conclusion.tex` 及 `B_appendix.tex` 中的数字一致性（详细读图口径见 `paper/trackB/读图与应用.md`）。
- **A 线自洽玻恩核对**：检查 `data/bulk/scba_maps.npz`、`data/bulk/scba_resolution.csv` 及 `docs/TrackA核查.md`（与 `A_born.tex`、`A_appendix.tex` 逐项对照）。

### 5.4 可直接发给组员 AI Agent 的审校 Prompt 模板

```text
请先通读交付包根目录的 HANDOFF_收尾交付与审校说明.md、CONVENTIONS.md、trackC/RESULTS.md 与 docs/TrackA核查.md，然后以 PRB 审稿人和论文合稿编辑的视角，对 paper/prb_submission/main_prb.tex 及其引用的全部 .tex/.bib 文件执行以下独立审校：
1. 运行 pytest trackC/tests -q 与 trackC/check_against_pilot.py，并将正文（含摘要、表 III、附录 C）中所有 C 线数字与 trackC/analysis_output.txt / data/C/C_analysis.json 逐一比对，报告任何舍入或口径偏差。
2. 逐项比对 B_sec3_weak.tex ~ B_sec6_exp_conclusion.tex 及 B_appendix.tex 中的电导/绕数/实验参数与 data/trackB/ 对应汇总文件是否完全一致。
3. 核查 A_born.tex 与 A_appendix.tex 的解析公式、边界条件及符号约定是否与正文其他章节完全一致（重点检查陈数符号、d_z(k)、s_D、W_c^(1) 与 W_*）。
4. 逐条对照 trackC/RESULTS.md 第 6 节的“不要写过头的地方”，审查全文（含英文摘要与结论）是否存在过度推断。
5. 核查 refs_t04.bib 全部 32 条已引用文献的格式、作者、卷页与正文转述准确性（重点核对 Slevin2009、Mildenberger2007、Ulcakar2026 及 B 线文献）。
6. 汇总所有发现的问题（按“必须修正 / 建议优化 / 排版细节”分级），给出具体到文件名与行号的修改建议，并在确认修改后用 XeLaTeX + BibTeX 重新编译检查零报错。
```

---

## 六、修改回传与协作约定

1. **优先方式（Git PR）**：基于 `fanghongwei1017/CondensedMatterPhysics_PJ` 最新 `main` 分支新建分支（如 `polish/final-review`），提交改动并发起 Pull Request。
2. **离线方式**：直接修改解压后的 `paper/prb_submission/*.tex`、`refs_t04.bib`、`AI_USAGE.md` 等文本文件，连同重编后的 `paper/T04_PRB_矩阵无序_修订稿.pdf` 与一份简短修改说明打包发回。
3. **数据冻结保护**：`data/C/` 与 `data/trackB/` 中的原始 `.npz` 属于已完成验收的正式计算数据，请勿直接手工改写；若确需补算，请另存新文件并记录种子与脚本版本。
