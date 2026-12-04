# Track A 的计算、复现与物理结论

2026 年 12 月 1 日 21:46（北京时间），jinghang108 在 `main` 提交了 `A1-A5`。这是一份围绕二维 QWZ 模型的三页理论分稿，讨论不同在位无序如何改变平均能带的狄拉克质量。合稿中相应的结果见图 6；量子化平台、体拓扑响应及强无序输运分别有独立的输运与实空间数据。[原始提交](https://github.com/fanghongwei1017/CondensedMatterPhysics_PJ/commit/61c8222ef64375d99a88e533403528242e31d4ff) · [独立稿](../paper/trackA/A1345.pdf) · [修订合稿](../paper/T04_PRB_矩阵无序_修订稿.pdf)

## 原始提交交付了什么

| 材料 | 可以从中得到什么 |
| --- | --- |
| [A1345.tex](../paper/trackA/A1345.tex) 和 PDF | 自洽玻恩近似（SCBA）的自能方程、弱无序质量修正、粒子–空穴对称性讨论。三幅数值图随提交单独提供。 |
| [自能求解器](../src/trackA/trackA_scba_solver.py) 和 [NPZ](../data/trackA/trackA_phase_boundaries.npz) | 在 `160 × 160` 动量网格上迭代局域复自能。归档了 21 个裸质量和 21 个费米能对应的质量交叉位置，以及基准参数下 51 个无序强度的曲线。 |
| 三幅图及[对应绘图脚本](../src/trackA/) | [质量随无序强度变化](../figs/trackA/trackA_m_bar_curve.pdf)、[裸质量扫描](../figs/trackA/trackA_phase_boundary_Wm.pdf)、[费米能扫描](../figs/trackA/trackA_phase_boundary_WEF.pdf)。三图均从同一份 NPZ 绘制。 |

## 复算核对

从独立工作目录运行原版求解器，全参数重算所得 NPZ 的 11 个字段与提交版逐项相等，数值字段的最大绝对差为零。三个原绘图脚本都能从重算数据生成 PDF 和 PNG。两条质量曲线各 51 个点，两条交叉线各 21 个点；新旧 PDF 中四条矢量曲线归一化后的最大坐标差小于 5.5×10⁻⁷。安装 NumPy 和 Matplotlib 后，可在仓库根目录运行以下命令。求解器写入 `data/trackA/`，绘图脚本从该目录读取数据并将 PDF 和 PNG 写入 `figs/trackA/`。在仓库外运行时，使用脚本的绝对路径即可。

```sh
python src/trackA/trackA_scba_solver.py
python src/trackA/trackA_plot_m_bar.py
python src/trackA/trackA_plot_phase_boundary.py
python src/trackA/trackA_plot_phase_boundary_WEF.py
```

在 $m=2.2$、$E_F=0$，洁净模型在 $(\pi,\pi)$ 谷的质量为 $m-2=0.2$。对角无序的散射顶角满足 $D\sigma_zD=+\sigma_z$，质量向反转点移动。换成 $\sigma_x$ 或 $\sigma_y$ 后，这一项变号，质量向相反方向移动。

| 核对量 | 数值与含义 |
| --- | --- |
| 对角无序的零能质量交叉 | 原包采用 $\eta=10^{-3}$ 和 $\Delta W=0.1$，线性插值得 $W=2.497666$。在 $N_k=80,160,320$、$\eta=0.001,0.003$ 的六组局部复算中，插值结果介于 2.49734 与 2.49768。 |
| 两种求解条件 | 合稿的 $W_*=2.49707$ 取自强制散射率为零的实支。一级玻恩展开给出约 2.42。三者均检验质量反转，数值比较须保留各自的近似与展宽条件。 |
| $W=4$ 的重整化质量 | 原包给出对角组 $\bar m=1.76165$、非对角组 $\bar m=2.68135$。标量无序和随机质量共用同一条 SCBA 曲线，源于这两个顶角在该近似中给出相同的自能。 |

## 哪些表述需要改，合稿怎样处理

1. **有限费米能下，“相界”应标明所用判据。** 原图遍历 $E_F$，对每个能量只寻找 $\bar m=2$。例如 $E_F=0.5$、$W\simeq2.38559$ 时，复算得到 $\bar m\simeq2.00004$，重整化费米能 $E_F-\mathrm{Re}\,\Sigma_0\simeq0.57433$，散射率 $-\mathrm{Im}\,\Sigma_0\simeq0.07489$。尽管谷质量接近零，费米能仍偏离交叉能量。合稿图 6 分别给出质量反转线、有效谷带边和散射率。要划定费米能处的迁移率边界，仍需同一参数平面上的局域化或输运标度。[原判据，第 104–115 行](https://github.com/fanghongwei1017/CondensedMatterPhysics_PJ/blob/61c8222ef64375d99a88e533403528242e31d4ff/trackA_scba_solver.py#L104-L115) · [合稿图 6 的计算](../src/bulk/scba_maps.py)
2. **弱无序区的两种对角无序都能形成边缘平台。** 原稿第 99 行称质量无序“彻底失效”，其自身的质量曲线却与标量无序重合。按本项目的陈数取向，$L=24$、$m=2.2$、$W=4$ 时，两者的中心区局域陈标记分别为 $-0.866\pm0.024$ 和 $-0.923\pm0.012$；有限样品的标记有边界与统计修正。合稿用反射绕数、开边与周期电导、边缘键流和中心标记共同判定平台。双周期样品在标量无序下还出现了低能体态，平台本身不足以证明存在干净的硬谱隙。[原稿，第 99–110 行](https://github.com/fanghongwei1017/CondensedMatterPhysics_PJ/blob/61c8222ef64375d99a88e533403528242e31d4ff/A1345.tex#L99-L110) · [中心标记数据](../data/bulk/marker_summary.csv) · [低能谱数据](../data/bulk/spectra_summary.csv)
3. **逐构型对称性解释了强无序区为何可能分化。** 对本项目使用的洁净哈密顿量，$\sigma_x H_0^*(\mathbf k)\sigma_x=-H_0(-\mathbf k)$。实在位随机质量保留这个约束，一般的在位标量无序在单个构型中将其破坏。两者在 SCBA 中质量相同，强无序下的零能体透射仍可随尺寸呈现不同趋势。合稿中随机质量条带在 $W=12,13$ 两个采样点之间出现尺寸趋势反转；热力学临界点及普适指数仍未确定。[原稿，第 119–131 行](https://github.com/fanghongwei1017/CondensedMatterPhysics_PJ/blob/61c8222ef64375d99a88e533403528242e31d4ff/A1345.tex#L119-L131) · [合稿强无序结果](../paper/prb_submission/B_sec5_strong.tex)
4. **有限能量的方程和数值精度还需要更完整的记录。** 代码迭代的是复数 $\Sigma_z$。反演格林函数时，分母应使用复矢量的 $\tilde{\mathbf d}\cdot\tilde{\mathbf d}$（普通平方和），取实部的步骤属于重整化质量的定义。原求解器未输出迭代次数、残差或是否达到 300 步上限，NPZ 也没有存全二维扫描的复自能。全量复算中有 14 个互异参数点在达到 300 步时仍未满足原迭代阈值，集中在对角无序的零能区间 $W=4.5$ 至 $4.9$。例如 $m=2.2$、$W=4.8$ 时，将上限提高到 2000 后，第 445 步满足原阈值，散射率由 0.04288 变为 0.04337，质量仅变约 0.0000043。这一误差主要影响该处的展宽。若要报告交叉线精度，宜保存这些量，并检验 $N_k$、$\eta$ 和 $\Delta W$ 的依赖。合稿已经提供代表点的网格和展宽对照。[原求解器，第 15–59 行](https://github.com/fanghongwei1017/CondensedMatterPhysics_PJ/blob/61c8222ef64375d99a88e533403528242e31d4ff/trackA_scba_solver.py#L15-L59) · [合稿数值对照](../data/bulk/scba_resolution.csv)

独立稿的三幅图单独存放，第 108 行中心陈标记符号写作 $+1$（本模型 $0<m<2$ 取向下应为 $-1$），第 136 行的小结标题被注释，文末除 4 个重复参考文献键外，`Medvedyeva2010` 与 `Wang2021` 的作者列表有误（合稿 `refs_t04.bib` 与 C 线核对库均已采用 Crossref 核对的正确作者）。原始提交保留了组员交付时的版本；修订合稿的理论正文与附录可从这里阅读。[理论正文](../paper/prb_submission/A_born.tex) · [数值方法附录](../paper/prb_submission/A_appendix.tex)
