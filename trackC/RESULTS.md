# C 线正式结果摘要

2026-12-05，代码版本 `trackC-0.4.0`。数据：两轮正式计算合并后的 `data/C/`（20 个文件）。

**数字的出处。** 第 0–4 节的数字都出自 `python trackC/analyze.py` 的输出：完整表格存在 `trackC/analysis_output.txt`，同样的数字以 JSON 形式存在 `data/C/C_analysis.json`。只有第 0 节里两行逐样本比对的数字出自 `check_against_pilot.py`。均值的误差是样本标准误；其余误差是对无序样本做自助重抽样（bootstrap，种子固定，两次运行结果逐位相同）得到的标准差或 68% 区间。括号里的数字是末位的误差，如 $-0.998(2)$ 表示 $-0.998\pm0.002$。

## 0. 数据与验收

| 项目 | 结果 |
|---|---|
| 合并 | 第一轮（每点第 0–19 号样本，机器 1，代码 0.2.0）加第二轮（其余样本，机器 2，代码 0.3.0）；20 个文件样本齐全，两个来源没有重复样本 |
| 样本数 | 标记 $m=2.2$：每点 50 个（$W=0$ 为 1 个）；基准 $m=-1$：$L=16,24,32$ 每点 100 个，$L=40$ 每点 50 个；谱：每点 100 个。合计 13760 个标记样本、15000 个谱样本 |
| 与云端试算比对 | 7 个参考文件全部逐样本一致，最大差 $3.2\times10^{-13}$ |
| 两台机器互相比对 | 机器 2 为验收重算的 928 个样本，机器 1 在第一轮里也算过；两者最大差 $4.9\times10^{-13}$，种子全部一致 |
| 种子 | 全部样本的种子都符合规则 $[3,\ \text{无序类型},\ \mathrm{round}(4W),\ \text{样本序号},\ L]$；没有非有限值 |
| 求和规则 | $\lvert\sum_{\mathbf r}c(\mathbf r)\rvert$ 的最大值为 $2.4\times10^{-11}$ |
| 占据数 | $\sigma_z$、$\sigma_x$、$\sigma_y$ 无序的每个样本占据数恰为 $L^2$；$\sigma_0$ 无序下有涨落，$\lvert N_\mathrm{occ}-L^2\rvert$ 最大为 74（$m=2.2$）和 69（$m=-1$） |
| 费米能处的简并 | 最高占据能级到 $E_F$ 的距离最小为 $5.7\times10^{-7}$，没有样本的能级落在 $E_F$ 上 |

## 1. 主结果：$m=2.2$ 的体平均标记（图 `marker_vs_W`、`marker_maps`）

**平台。** 与 $\sigma_z$ 对易的两种无序（$\sigma_0$、$\sigma_z$）都把平庸相（$\bar c=0$）变成 $\bar c\approx-1$ 的相，与 $\sigma_z$ 反对易的两种（$\sigma_x$、$\sigma_y$）不会。

| | 平台处的均值 | 中位数 | 位置 |
|---|---|---|---|
| $\sigma_z$，$L=24/32/40$ | $-0.974(5)$ / $-0.990(3)$ / $-0.998(2)$ | $-0.979$ / $-0.991$ / $-0.997$ | $W=4.5$ |
| $\sigma_0$，$L=24/32/40$ | $-0.85(2)$ / $-0.87(1)$ / $-0.91(1)$ | $-0.887$ / $-0.904$ / $-0.942$ | $W=4$ |
| $\sigma_x$（$L=24,32,40$）、$\sigma_y$（$L=24$） | 全部 $W$ 下 $\lvert\bar c\rvert\le0.0057$，这个最大值就是干净极限 $L=24$ 的有限尺寸值；$W\ge4$ 时 $\lvert\bar c\rvert\le1.1\times10^{-4}$ | | |

- $\sigma_z$ 在 $L=40$ 时有六个点（$3.5\le W\le5.25$）满足 $\bar c<-0.9$。
- $\sigma_0$ 的平台没有到 $-1$，但随尺寸增大单调逼近：$W=4$ 处 $\mathrm d\bar c/\mathrm d\ln L=-0.12(4)$。分布有偏（少数样本偏离大），所以中位数比均值更接近 $-1$。
- 两者的差别可以从谱数据看出原因：$\sigma_0$ 无序把能隙填满了局域态（$L=64$、$W=4$–$4.5$ 时，离 $E_F$ 最近的能级平均在 $\lvert E\rvert\approx1.3\times10^{-3}$ 到 $2.1\times10^{-3}$），而 $\sigma_z$ 在平台区仍留着谱隙（同样条件下最近的能级在 $\lvert E\rvert\approx0.08$）。单样本图（`marker_maps`）里也能看到 $\sigma_0$ 样本有从边界伸进来的斑块。
- $\sigma_x$、$\sigma_y$ 的能隙从不关闭：所有样本中最高占据能级到 $E_F$ 的距离不小于 0.227。两者在 $L=24$ 的 11 个 $W$ 上统计一致（均值之差最大为合并标准误的 1.9 倍）。

**进入平台（$W_{c1}$）。** 尺寸斜率 $\mathrm d\bar c/\mathrm d\ln L$ 在 $W=2.25$ 与 $2.5$ 之间变号（$\sigma_0$：$+7.6\sigma\to-2.7\sigma$；$\sigma_z$：$+2.4\sigma\to-1.4\sigma$）。线性内插得到的不动点：$\sigma_0$ 为 $W=2.36$（68% 区间 2.34–2.39），$\sigma_z$ 为 $2.36$（2.32–2.44）；不动点处的标记值约为 $-0.11$ 和 $-0.10$。网格间距是 0.25，内插本身带系统误差，稳妥的说法是 $2.25<W_{c1}<2.5$，两种无序在误差内相同。

**离开平台。**

- $\sigma_0$：尺寸斜率从平台内一直到 $W=6.25$ 都为负（标记随尺寸向 $-1$ 流动；$W=6.0$、$6.25$ 处为 $-2.5\sigma$、$-3.1\sigma$），在 $6.5\le W\le7.0$ 与零相容，在 $W\ge7.5$ 为正（向 0 流动；$W=7.5$、$8$、$10$ 处为 $+1.6\sigma$、$+2.2\sigma$、$+3.2\sigma$）。对 $6\le W\le8.5$ 做单参数标度拟合 $\bar c=F[(W-W_c)L^{1/\nu}]$（$\nu=2.59$ 固定，$F$ 为三次多项式）得 $W_{c2}=7.1(2)$（$7.140\pm0.196$，$\chi^2/\mathrm{dof}=13.7/19$）；换成二次多项式或窗口 6.25–8 得 7.14、7.18。临界点处的标记值 $F(0)=-0.26$，与基准（第 3 节）的 $+0.25$ 大小相同。到 $W=10$ 标记已接近 0（$L=40$：$-0.0065\pm0.0016$），样本间的涨落随尺寸减小（标准差 $0.035$、$0.028$、$0.012$）。
- $\sigma_z$：$W\ge5.5$ 的所有点上都没有超过 $1.9\sigma$ 的尺寸依赖，找不到交叉点。$5.5\le W\le10$ 之间单样本标记的标准差一直在 0.09–0.21；到 $W=10$ 仍是 $0.087$、$0.098$、$0.095$（三个尺寸相同），同处 $\sigma_0$ 已降到上面的 $0.012$。也就是说 $\sigma_z$ 离开平台后进入一段既不流向 $-1$ 也不流向 0 的区间，到 $W=15$ 才安静下来（标准差 $\le0.011$）。

## 2. 弱无序：质量重整化（图 `marker_born_mass`）

把 $L=24$ 的无序平均标记画在一阶玻恩质量 $\bar m=m-s_D\,(W^2/12)\,I(m)$ 上（$I(2.2)=0.40835$；$s_D=+1$ 对 $\sigma_0,\sigma_z$，$-1$ 对 $\sigma_x,\sigma_y$），与同尺寸**干净**模型在质量 $\bar m$ 处的标记比较，没有任何拟合参数：

- $\sigma_0$：$W=0.5$–$2.5$（$\bar c$ 从 $-0.0064$ 变到 $-0.149$，跨一个多数量级）与干净曲线之比为 0.92–0.98，$W=2.75$ 为 1.03。
- $\sigma_z$：$W\le1.5$ 时比值 0.99–1.02，$W=2$–$2.75$ 为 0.80–0.89。
- $\sigma_x$、$\sigma_y$（质量增大，标记减小）：$W=1,2$ 时比值 1.03–1.17；$W=3$ 时标记只有 $3\times10^{-4}$，比值约 2。

四种无序落在同一条干净曲线的两侧，这是“对易无序减小质量、反对易无序增大质量”的直接证据。一阶玻恩给出的 $\bar m=2$ 在 $W=2.424$，实测不动点 2.36 比它低约 3%。干净模型在 $m=2$、$L=24$ 的标记是 $-0.132$，与实测不动点处的标记值（$-0.11$、$-0.10$）相当。所以在 $L\le40$ 上，进入平台的转变表现为“质量被重整化的干净能带反转”，而不是量子霍尔型的标度：用 $\nu=2.59$ 的标度形式拟合 $2\le W\le3$ 的数据，$\chi^2/\mathrm{dof}$ 为 $102.8/10$（$\sigma_0$）和 $24.9/10$（$\sigma_z$），不能用。

## 3. 文献基准：$m=-1$、$\sigma_0$ 无序（图 `marker_benchmark`）

- 尺寸斜率在 $W\le5.75$ 为正（$\ge2.4\sigma$），$W=6.0$、$6.25$ 与零相容（$+0.8\sigma$、$+0.5\sigma$），$W=6.5$ 为 $-1.7\sigma$，$W\ge7$ 为负（$\ge4.5\sigma$）。
- 标度拟合（$L=16$–$40$，$5\le W\le7$，三次多项式，$\nu=2.59$ 固定，28 个点）：$W_c=6.14(9)$（$6.144\pm0.093$，68% 区间 6.06–6.24），$\chi^2/\mathrm{dof}=16.3/23$，$F(0)=0.247$。
- 换拟合设置（二次多项式；窗口 5.5–6.5；$\nu=2.0$ 或 $3.2$；去掉 $L=16$；去掉 $L=40$）得到的 $W_c$ 在 6.09–6.22 之间。
- 文献值 $W_c=6.01(2)$（arXiv:2606.03426）：我们的结果高 0.13，为合并误差的 1.4 倍，两者相容。我们的尺寸小（$L\le40$），精度比文献低得多，这个比较的作用是验证标记的实现和无序的定义，而不是改进 $W_c$。
- $\nu$ 定不出来：$\nu=2.0$、$2.59$、$3.2$ 三个拟合的 $\chi^2$ 为 17.1、16.3、19.2（自由度都是 23），数据区分不了它们。

## 4. 强无序端：$E_F$ 附近的态（图 `spectral_strong`、`dos_zero_energy`）

周期边界，$L=32,48,64$，每点 100 个样本，每个样本取离 $E_F=0$ 最近的 32 个本征态。$D_2$ 是典型逆参与率的有效尺寸指数，$\exp\langle\ln\mathrm{IPR}\rangle\propto L^{-D_2}$，只用三个尺寸共有的能量窗口内的态；局域态 $D_2=0$，二维扩展态 $D_2=2$。

| | $\sigma_0$ | $\sigma_z$ |
|---|---|---|
| 平台区（$W=4$–$5$） | $\langle r\rangle$ 随尺寸降向 Poisson（$-7\sigma$ 到 $-11\sigma$），$D_2=0.17$–$0.29$：能隙里是局域态 | 同样局域（$\langle r\rangle$ 下降 $-7\sigma$ 到 $-9\sigma$，$D_2=-0.01$–$0.21$）；最近的能级离 $E_F$ 远，是隙边的尾态 |
| $\langle r\rangle$ 不随尺寸下降的区间 | $6.25\le W\le8$，其间 $\langle r\rangle=0.57$–$0.61$，贴近 GUE 值 0.5996；$W=8$ 已有 $-1.9\sigma$ 的下降，$W=9$ 为 $-3.4\sigma$ | $6\le W\le10$；其中 $6\le W\le8$ 时 $\langle r\rangle=0.56$–$0.60$，$W=9$ 降到 0.57，$W=10$ 为 $0.53\to0.56$（随尺寸上升，$+2.4\sigma$） |
| $D_2$ 的最大值 | $1.50(3)$，在 $W=7$ | $1.53(4)$，在 $W=6.75$ |
| $D_2>1$ 的范围 | $6.25$–$8$ | $6$–$10$ |
| 更强的无序 | $W=9$：$D_2=0.74(5)$；$W=10$：$0.28(7)$；$W\ge12$：与 0 相容，$\langle r\rangle\to$ Poisson | $W=10$：$1.14(7)$；$W=11$：$0.89(7)$；$W=12$：$0.57(8)$；$W\ge13$：$\le0.16$，$\langle r\rangle$ 降向 Poisson |
| $E=0$ 附近的态密度（$W=8$） | 平坦：$\mathrm d\rho/\mathrm d\ln\lvert E\rvert=-0.0004(8)$，$\rho\approx0.10$ | 向零能上升：$-0.044(2)$，$\rho$ 从 0.15（$\lvert E\rvert=2.4\times10^{-2}$）升到 0.30（$7.5\times10^{-4}$） |

- $\sigma_0$：$D_2$ 的峰在 $W=7$，与标记给出的 $W_{c2}=7.1(2)$ 一致。强无序一侧在向局域流动：$W=9$–$12$ 四个点上，相邻两个尺寸之间的指数 $D_2(48,64)$ 都小于 $D_2(32,48)$（$W=10$：$0.47(12)\to-0.03(12)$），四个点的加权平均变化为 $-0.32(8)$。这符合“单个临界点加有限尺寸临界区”的图像。
- $\sigma_z$：$6\le W\le10$ 的九个点上，同样的变化有正有负，加权平均为 $+0.03(4)$，与零相容（$\sigma_0$ 在同一区间为 $-0.07(3)$）；$\langle r\rangle$ 也不随尺寸下降。到 $W=11$ 才出现下降（$D_2$ 的变化 $-0.51(20)$，$\langle r\rangle$ 的斜率 $-2.0\sigma$；$W=9$–$12$ 四个点的加权平均为 $-0.18(9)$，主要来自 $W=11$），$W\ge13$ 局域。不局域的区间宽约 4，是 $\sigma_0$（约 1.75）的两倍多。
- $\sigma_z$ 的态密度对 $\ln\lvert E\rvert$ 的斜率在 $W=7,8,10,12$ 处依次为 $-0.034(2)$、$-0.044(2)$、$-0.062(2)$、$-0.079(4)$，越来越陡；$\sigma_0$ 在这四处都与零相容。
- 这与第 1 节标记的行为（$\sigma_z$ 在 $5.5\le W\le10$ 无尺寸依赖、涨落不减）互相印证。

单个 $W$ 上“相邻尺寸指数的变化”会有 $\pm3\sigma$ 以内的起伏（例如 $\sigma_0$ 在 $W=8$ 为 $+0.28(11)$，$\sigma_z$ 在 $W=6.5$ 为 $+0.33(11)$），只有相邻几个 $W$ 的共同趋势才有意义，不要引用单个点。

## 5. 图与图注

六幅图都在 `figs/C/`，各有一个同名脚本，只读 `data/C/`。单栏宽 3.375 英寸，最小字号 7 pt。在论文里用 `\includegraphics{C/<名字>.pdf}` 引用。

| 文件 | 内容 |
|---|---|
| `marker_vs_W.pdf` | 主图：$\bar c(W)$，(a) $\sigma_0$（三个尺寸）加 $\sigma_x$，(b) $\sigma_z$ |
| `marker_maps.pdf` | 单样本的 $c(\mathbf r)$ 实空间分布，四种情形 |
| `marker_benchmark.pdf` | 文献基准：(a) 原始曲线与文献 $W_c$，(b) 标度坍缩 |
| `marker_born_mass.pdf` | 弱无序：四种无序的标记与干净模型在玻恩质量处的标记 |
| `spectral_strong.pdf` | (a) $\langle r\rangle$，(b) $D_2$，$\sigma_0$ 与 $\sigma_z$ |
| `dos_zero_energy.pdf` | $W=8$ 时零能附近的态密度，$\sigma_0$ 与 $\sigma_z$ |

版面有限时的取舍建议：`marker_vs_W` 和 `spectral_strong` 进正文；`marker_born_mass` 最好与 A 线的自洽玻恩结果放在一起；`marker_benchmark`、`marker_maps`、`dos_zero_energy` 可以进附录。

### 英文图注

引用键是 `paper/refs.bib` 里已有的。

1. **`marker_vs_W`** — Bulk-averaged local Chern marker $\bar c$ versus disorder strength $W$ for $m=2.2$ and $E_F=0$ on open $L\times L$ samples. (a) Disorder proportional to $\sigma_0$ for $L=24$, 32, 40 and, for comparison, to $\sigma_x$ for $L=40$. (b) Disorder proportional to $\sigma_z$. Each point is the mean over 50 disorder realizations (one sample at $W=0$); error bars are standard errors and mostly smaller than the symbols. Dotted lines mark $\bar c=0$ and $-1$. The value printed in each panel is the mean at the bottom of the plateau for $L=40$.
2. **`marker_maps`** — Local Chern marker $c(\mathbf r)$ of single disorder realizations (the first sample of each data set) on open $40\times40$ lattices for $m=2.2$: (a) $\sigma_0$ disorder, $W=4$; (b) $\sigma_z$ disorder, $W=4.5$; (c) $\sigma_x$ disorder, $W=4$; (d) $\sigma_0$ disorder, $W=7$. The color scale is clipped at $\pm2$; the boundary sites, which compensate the bulk so that the marker sums to zero, exceed it. Dashed squares show the central $20\times20$ block over which $\bar c$ (given below each map) is averaged.
3. **`marker_benchmark`** — Benchmark against Ref. \cite{Ulcakar2026}: $m=-1$ with $\sigma_0$ disorder. (a) $\bar c$ versus $W$ for $L=16$–40 (100 realizations per point, 50 for $L=40$). The gray band is the published critical disorder $W_c=6.01(2)$; the diamond with a horizontal error bar is the result of our scaling fit, $W_c=6.14(9)$. (b) The same data against the scaling variable $(W-W_c)L^{1/\nu}$ with $\nu=2.59$ fixed \cite{Slevin2009}; the line is the cubic scaling function fitted to the points with $5\le W\le7$ (filled symbols), with $\chi^2/\mathrm{dof}=16.3/23$. Open symbols were not used in the fit.
4. **`marker_born_mass`** — Weak disorder: $-\bar c$ at $L=24$ versus the first-order Born mass $\bar m=m-s_D W^2 I(m)/12$ for $m=2.2$ [$I(2.2)=0.408$], with $s_D=+1$ for $\sigma_0$ and $\sigma_z$ disorder and $s_D=-1$ for $\sigma_x$ and $\sigma_y$ disorder (50 realizations per point). The line is the marker of the clean model with mass $\bar m$ at the same size; no parameter is fitted. The top axis gives the disorder strength corresponding to $\bar m$. The dotted line marks the clean transition $\bar m=2$.
5. **`spectral_strong`** — Eigenstates closest to $E_F=0$ on periodic $L\times L$ samples for $m=2.2$ (100 realizations per point). (a) Mean level-spacing ratio $\langle r\rangle$ of the 32 levels nearest $E_F$ (for $\sigma_z$ disorder, of the positive ones); dotted lines mark the Poisson and GUE values \cite{Oganesyan2007,Atas2013}. (b) Effective exponent $D_2$ of the typical inverse participation ratio, $\exp\langle\ln\mathrm{IPR}\rangle\propto L^{-D_2}$, obtained from $L=32$, 48, 64 within a common energy window; error bars are bootstrap errors. Only $W\ge3.5$ is shown: at weaker disorder $E_F$ lies in a gap.
6. **`dos_zero_energy`** — Density of states per state near $E=0$ at $W=8$ for (a) $\sigma_0$ and (b) $\sigma_z$ disorder on periodic samples ($m=2.2$; $L=32$, 48, 64; 100 realizations). Filled (open) symbols are bins above (below) the mean level spacing of the respective size. Lines are fits $\rho=a+b\ln|E|$ to the filled symbols, with $b=-0.0004(8)$ in (a) and $b=-0.044(2)$ in (b).

### 中文图注

1. **`marker_vs_W`** — $m=2.2$、$E_F=0$ 时开边界 $L\times L$ 样本的体平均局域陈标记 $\bar c$ 随无序强度 $W$ 的变化。(a) 无序正比于 $\sigma_0$（$L=24,32,40$），并以 $\sigma_x$ 无序（$L=40$）作对照；(b) 无序正比于 $\sigma_z$。每个点是 50 个无序样本的平均（$W=0$ 只有一个样本），误差棒为标准误，多数小于符号。点线标出 $\bar c=0$ 和 $-1$。图中的数字是 $L=40$ 时平台最低处的均值。
2. **`marker_maps`** — $m=2.2$ 时开边界 $40\times40$ 格点上单个无序样本（各数据集的第一个样本）的局域陈标记 $c(\mathbf r)$：(a) $\sigma_0$ 无序，$W=4$；(b) $\sigma_z$ 无序，$W=4.5$；(c) $\sigma_x$ 无序，$W=4$；(d) $\sigma_0$ 无序，$W=7$。色标在 $\pm2$ 处截断；边界格点补偿体内的贡献使标记全样本求和为零，其值超出色标。虚线方框是计算 $\bar c$（标在各图下方）所用的中心 $20\times20$ 区域。
3. **`marker_benchmark`** — 与文献 \cite{Ulcakar2026} 的对照：$m=-1$、$\sigma_0$ 无序。(a) $L=16$–$40$ 的 $\bar c$ 随 $W$ 的变化（每点 100 个样本，$L=40$ 为 50 个）；灰带是文献给出的临界无序 $W_c=6.01(2)$，带水平误差棒的菱形是本文标度拟合的结果 $W_c=6.14(9)$。(b) 同一组数据对标度变量 $(W-W_c)L^{1/\nu}$ 作图，$\nu=2.59$ 固定 \cite{Slevin2009}；曲线是对 $5\le W\le7$ 的点（实心符号）拟合的三次标度函数，$\chi^2/\mathrm{dof}=16.3/23$。空心符号未参与拟合。
4. **`marker_born_mass`** — 弱无序：$L=24$ 的 $-\bar c$ 对一阶玻恩质量 $\bar m=m-s_DW^2I(m)/12$ 作图（$m=2.2$，$I(2.2)=0.408$；每点 50 个样本），$\sigma_0$、$\sigma_z$ 无序取 $s_D=+1$，$\sigma_x$、$\sigma_y$ 无序取 $s_D=-1$。曲线是同尺寸干净模型在质量 $\bar m$ 处的标记，没有拟合参数。上轴给出与 $\bar m$ 对应的无序强度。点线是干净模型的转变点 $\bar m=2$。
5. **`spectral_strong`** — $m=2.2$ 时周期边界 $L\times L$ 样本中离 $E_F=0$ 最近的本征态（每点 100 个样本）。(a) 离 $E_F$ 最近的 32 个能级（$\sigma_z$ 无序只取其中的正能级）的平均能级间距比 $\langle r\rangle$；点线为 Poisson 值和 GUE 值 \cite{Oganesyan2007,Atas2013}。(b) 典型逆参与率的有效指数 $D_2$，$\exp\langle\ln\mathrm{IPR}\rangle\propto L^{-D_2}$，由 $L=32,48,64$ 在共同的能量窗口内得到；误差棒为自助法误差。只画了 $W\ge3.5$：无序更弱时 $E_F$ 在能隙里。
6. **`dos_zero_energy`** — $W=8$ 时 $E=0$ 附近每个态的态密度：(a) $\sigma_0$ 无序，(b) $\sigma_z$ 无序（周期边界，$m=2.2$，$L=32,48,64$，各 100 个样本）。实心（空心）符号是高于（低于）相应尺寸平均能级间距的能量区间。直线是对实心符号的拟合 $\rho=a+b\ln|E|$，(a) 中 $b=-0.0004(8)$，(b) 中 $b=-0.044(2)$。

## 6. 写进论文时的注意事项

### 数据支持的说法

1. $\sigma_0$、$\sigma_z$ 无序在 $m=2.2$ 诱导出 $\bar c\to-1$ 的相；$\sigma_x$、$\sigma_y$ 不会，其能隙也从不关闭。
2. 弱无序下四种无序的标记都落在干净模型的曲线上，横坐标是一阶玻恩质量，方向由无序与 $\sigma_z$ 对易还是反对易决定。
3. $\sigma_0$ 经过 $W_{c2}=7.1(2)$ 处的转变回到平庸的局域相；临界点的标记值、$D_2$ 的峰位都与此一致，$E=0$ 的态密度没有结构。
4. $\sigma_z$ 离开平台后，在 $6\lesssim W\lesssim10$ 有一段到 $L=64$（谱）和 $L=40$（标记）都看不出局域化趋势的区间，伴随向零能上升的态密度；$W\gtrsim13$ 局域。
5. 基准 $W_c=6.14(9)$ 与文献 $6.01(2)$ 相容。

### 不要写过头的地方

- **$\sigma_z$ 的中间区间是不是“热金属相”。** $D_2=1.1$–$1.5$ 远小于 2，尺寸只到 64，单凭 C 线的数据不能把“金属相”和“很宽的临界区”彻底分开。建议写成“在所及尺寸上没有局域化的迹象，与 D 类无序体系的热金属相一致”，并把 B 线电导随尺寸的变化作为主要证据。
- **态密度。** 上升在 $7.5\times10^{-4}<\lvert E\rvert<2.4\times10^{-2}$（一个半数量级）内与 $\ln\lvert E\rvert$ 成线性，但这个范围不足以区分对数律和弱幂律。低于平均能级间距的区间（图中空心符号）反映的是有限样本最低一两个能级的统计，不要拿来拟合。
- **$W_{c1}$。** 给区间 $2.25<W_{c1}<2.5$，内插值 2.36 只作参考。
- **$\sigma_0$ 的平台值。** $-0.91(1)$ 是 $L=40$ 的有限尺寸值，不是“量子化被破坏”。
- **$\nu$。** 标度拟合固定了 $\nu=2.59$，我们的数据定不出 $\nu$（第 3 节），不要报告自己的 $\nu$。
- **$\sigma_y$ 只有 $L=24$。** 关于 $\sigma_y$ 的结论只在这个尺寸上成立；$\sigma_x$ 有三个尺寸。

### 文献数值的核对情况

下面三处我只核对了摘要，正文没有通读。引用前请打开原文确认，尤其是定义是否与我们的一致。

| 用到的说法 | 核对到的内容 | 出处 |
|---|---|---|
| $\nu=2.59$ | 摘要给出 $\nu=2.593$，区间 $[2.587,\,2.598]$，对象是 Chalker–Coddington 网络模型 | `Slevin2009`（Slevin、Ohtsuki，PRB 80, 041304） |
| 量子霍尔临界点的 $D_2$，可与 $\sigma_0$ 的峰值 $1.50(3)$ 比较 | 摘要给出 $\Delta_q=2q(1-q)[b_0+b_1(q-1/2)^2]$，$b_0=0.1291$，$b_1=0.0029$；由此 $\Delta_2=-0.54$，$D_2=2+\Delta_2\approx1.46$（这一步是我算的，不是文中原话） | Evers、Mildenberger、Mirlin，PRL 101, 116803 (2008)，arXiv:0804.2334；**不在 `refs.bib` 里**，要比较就得加一条 |
| D 类体系的态密度 | 摘要：热金属相中 $\rho(E)$ 在 $E\to0$ 时对数发散；两个绝缘相中 $\rho(0)$ 有限；平台转变点处 $\rho(E)\sim\lvert E\rvert\ln(1/\lvert E\rvert)$，趋于零 | `Mildenberger2007`（PRB 75, 245321） |

第三条对解释有用：如果 $\sigma_z$ 的中间区间只是两个绝缘相之间的临界点，按这篇文献态密度应当下降，而我们看到的是上升。但同一组作者的另一篇文章（Mildenberger 等，PRB 73, 121301 (2006)，也只看了摘要，也不在 `refs.bib` 里）指出，在另一种 D 类模型的霍尔绝缘区里，稀有的无序构型也能造成零能处幂律发散的态密度（Griffiths 相），所以态密度上升本身还不是金属相的证明。这两点写进讨论时都要有。

### 给 A、B 的对表数字

- A：$I(2.2)=0.40835$；一阶玻恩 $W_{c1}=2.424$；标记的不动点 2.36（区间 2.25–2.5）。请给出自洽玻恩的 $W_{c1}$ 来比。
- B：$\sigma_0$ 的 $W_{c2}=7.1(2)$；$\sigma_z$ 不局域的区间约为 $6$–$10$，$W\gtrsim13$ 局域。请对照电导平台的终点和 $G(L)$ 的趋势。

### 方法部分草稿里的三个 TODO 现在可以填

1. `appC_marker.tex` 求和规则的上界：正式数据中 $\lvert\sum_{\mathbf r}c(\mathbf r)\rvert\le2.4\times10^{-11}$。
2. `appC_marker.tex` 体区域的取法：$L=40$、$\sigma_z$、$W=4.5$ 时，中心区域取 $24^2$、$20^2$、$16^2$、$12^2$ 得 $-0.994(2)$、$-0.998(2)$、$-0.996(2)$、$-0.999(3)$，在误差内与取法无关；取到 $28^2$、$32^2$ 则为 $-0.977(2)$、$-0.931(4)$，已经受边界影响。$\sigma_0$、$W=4$ 时四个区域给出 $-0.869(13)$、$-0.909(12)$、$-0.927(13)$、$-0.937(15)$，区域越小越接近 $-1$，说明偏离主要来自靠近边界的部分。
3. `sec2_marker_C.tex` 里哈密顿量和粒子–空穴对称性的公式标签，等 A 的小节定稿后替换。

## 7. 复现

在仓库根目录：

```bash
python -m pytest trackC/tests -q                  # 84 passed
python trackC/merge_rounds.py trackC_production_round1.zip trackC_production_round2only.zip --plan production   # 合并 -> data/C
python trackC/check_against_pilot.py              # 验收：7 个文件与云端试算逐样本一致
python trackC/run_clean_scan.py                   # 干净模型的质量扫描，约半分钟 -> data/C/C_marker_clean_m1.9-3_E0_L24.npz
python trackC/analyze.py                          # 全部数字，约一分钟 -> data/C/C_analysis.json
for f in marker_vs_W marker_maps marker_benchmark marker_born_mass spectral_strong dos_zero_energy; do python figs/C/$f.py; done
```

两台机器互相比对的做法：把第二轮包里 `acceptance/` 下的 7 个 npz 和第一轮包里的 npz 各解压到一个目录，然后 `python trackC/check_against_pilot.py --ref <acceptance 目录> --data <第一轮目录>`。

`data/C/` 里除了 20 个合并后的数据文件，还有两个由上面的命令生成的文件：`C_marker_clean_m1.9-3_E0_L24.npz`（干净模型，35 个质量值，不含无序，在云端算的，本地一条命令可重算）和 `C_analysis.json`。

## 8. 入库清单

- 把压缩包在仓库根目录解压：新增或更新 `trackC/`、`figs/C/`（六个脚本、六个 PDF）、`data/C/`（22 个文件，最大 1.2 MB，合计 11 MB）。不动别人的文件。
- `data/README.md` 写着数据目录在 12 月 3 日 24:00 之后只读。C 线的数据晚到，入库前在组里说一声。
- 数据文件里的 `code_version` 是 `trackC-0.2.0+65418a1 trackC-0.3.0+nogit`：第二台机器不在 git 仓库里运行，所以没有提交号。两台机器的结果已经逐样本比对过（第 0 节）。
- 在 `AI_USAGE.md` 的“之后的使用”表里加一行，例如：

  | 2026-12-05 | C | Claude | 两轮正式数据的合并与验收；分析脚本（尺寸斜率、标度拟合、与玻恩质量的对比、IPR 指数、态密度，误差用固定种子的自助法）；六幅定稿图及其脚本；结果摘要与图注初稿。正式数据由 C 在两台本地机器上运行产生，云端只做合并、验收、统计分析和作图，另在云端算了干净模型的质量扫描（不含无序，本地可一条命令重算） | `trackC/tc/analysis.py`、`trackC/analyze.py`、`trackC/run_clean_scan.py`、`trackC/RESULTS.md`、`trackC/tests/test_analysis.py`、`figs/C/`、`data/C/C_analysis.json`、`data/C/C_marker_clean_m1.9-3_E0_L24.npz` |
