# B 模块输运复现

从零开始可先看 [读图与应用](读图与应用.md)，再按这里的 B-1 搭建和核对。统计扫描、原始数据的字段与作图方法见 [重跑全部无序扫描和图](#重跑全部无序扫描和图)。

## B-1 干净条带的两端电导

这次的测量在 \(W=0,\ E_F=0\) 进行。样品沿 \(x\) 方向长 \(L=120\) 格，沿 \(y\) 方向宽 \(M=40\) 格，横向两侧保持开边界。样品的 \(m\) 依次取 \(1.0,\ 1.8,\ 2.2\)。两端始终使用 \(m_{\mathrm{lead}}=2,\ U_{\mathrm{lead}}=-1\) 的相同引线。

## 1. 搭出一列，再接成条带

每个格点有 A、B 两个轨道。一列有 \(M\) 个格点，按 \(y=0\) 的 A、B，\(y=1\) 的 A、B 依次排列。一列的哈密顿量 \(H_n\) 因此是 \(2M\times2M\) 的矩阵。以两格宽为例，先把在位能填在对角，再填上横向连接。

\[
H_n=
\begin{pmatrix}
m\sigma_z&T_y^\dagger\\
T_y&m\sigma_z
\end{pmatrix}.
\]

矩阵的行是去向，列是来向。由 \(y\) 跳到 \(y+1\) 用 \(T_y\)，反向用 \(T_y^\dagger\)。同理，相邻两列在同一个 \(y\) 上用 \(T_x\) 相连，把整列向右的连接记作 \(J=I_M\otimes T_x\)。横向只填写实际相邻的格点，最上和最下的格点各留一条边。代码对应 [clean_strip.py](clean_strip.py) 的 `slice_hamiltonian`。本文使用的 \(T_x,T_y\) 与 [Ulčakar 等，式 (1)](https://arxiv.org/html/2606.03426v2) 相同。

## 2. 用两张矩阵代表左右引线

引线像一排向外无限重复的列。若 \(E_F=0\) 时引线有传播模式，它就能给样品送入电子波，也能把透射出去的波带走。引线的 \(-1\) 在位势把整套引线能量平移到适合这个测量的范围。

样品只和引线最靠近的一列直接相连。因此先计算引线最靠近这一列的响应，叫**表面格林函数** \(g^r_{\mathrm{surf}}\)。López Sancho 的办法每一轮消去中间相隔的层，把被消去的层的影响加进前后仍保留的层，等效层间距每轮加倍。引线全部折算到接触点以后，左端和右端的修正记为 \(\Sigma_L,\Sigma_R\)，叫**自能**。

\[
\Sigma_L=Jg^r_{\mathrm{surf},L}J^\dagger,\qquad
\Sigma_R=J^\dagger g^r_{\mathrm{surf},R}J.
\]

左右公式的顺序由接触方向决定。代码对应 `surface_green` 和 `lead_self_energies`。引线用 \(E+i\eta_{\mathrm{lead}}\) 计算延迟响应，中央样品使用实能量 \(E=E_F\)。[López Sancho 等，§2](https://doi.org/10.1088/0305-4608/15/4/009)

## 3. 递归每一列的波响应

把格林函数理解成一张响应表。在左端给电子波一个输入 \(s\)，表里的每个元回答“这个输入在另一个轨道上产生多少带相位的波幅”。递推到第 \(n\) 列时记两张表。

- \(R_n\) 记录当前最末一列在本列内的响应，对应 `edge_green`。
- \(P_n\) 记录第 1 列到当前最末一列的响应，对应 `across`。

先想只有两列样品。设 \(\psi_1,\psi_2\) 是两列的波幅。第一列的方程可以整理成 \(\psi_1=R_1(s+J^\dagger\psi_2)\)，其中 \(R_1=(EI-H_1-\Sigma_L)^{-1}\)。代入第二列的方程，得到

\[
\bigl[EI-H_2-\Sigma_R-JR_1J^\dagger\bigr]\psi_2=J R_1 s.
\]

左边的 \(JR_1J^\dagger\) 描述从第 2 列回到第 1 列，再返回第 2 列的响应。代码把同一件事重复到第 \(L\) 列。令 \(K_n=EI-H_n\)，在末列把 \(K_L\) 减去右引线的 \(\Sigma_R\)，递推式为

\[
R_n=(K_n-JR_{n-1}J^\dagger)^{-1},\qquad
P_n=R_nJP_{n-1},\qquad P_1=R_1.
\]

单列样品的两端自能同时并入第 1 列。宽 \(40\) 时每步求解 \(80\times80\) 的矩阵，最后得到从第一列到末列的 \(P_L\)。代码对应 `end_to_end_green`。[Lewenkopf 和 Mucciolo，§3](https://arxiv.org/pdf/1304.3934)

## 4. 从波幅算到两端电导

引线能注入和接走的传播模式由 \(\Gamma_\alpha=i(\Sigma_\alpha-\Sigma_\alpha^\dagger)\) 给出相应权重。Caroli 公式用这些权重把 \(P_L\) 换成总透射率，也就是用 \(e^2/h\) 作单位的电导 \(g\)。

\[
g=\operatorname{Tr}\!\left(\Gamma_R P_L\Gamma_L P_L^\dagger\right),
\qquad G=(e^2/h)\,g.
\]

\(\operatorname{Tr}\) 是对角元之和，用于合计所有传输通道。Kwant 按格点独立地搭同一个样品，用散射矩阵得到从左端 `0` 到右端 `1` 的总透射率。实现见 [verify_kwant.py](verify_kwant.py)。[Caroli 公式的格林函数写法，式 (14)–(16)](https://arxiv.org/pdf/1304.3934#page=3) · [Kwant 双引线示例](https://kwant-project.org/doc/1/tutorial/first_steps)

## 5. 数值核对

| 样品的 \(m\) | 递归格林函数 \(g\) | Kwant \(g\) | 绝对差 |
| --- | ---: | ---: | ---: |
| 1.0 | 0.9994835958 | 0.9994835925 | \(3.341\times10^{-9}\) |
| 1.8 | 0.9999664697 | 0.9999664699 | \(1.841\times10^{-10}\) |
| 2.2 | \(1.794955955\times10^{-20}\) | \(1.794955954\times10^{-20}\) | \(2.446\times10^{-30}\) |

三个例子均通过 \(10^{-8}\) 的绝对误差要求。在三个例子中，Kwant 均数到左引线有 13 个入射传播模式。\(m=1.8\) 时最大的透射概率约为 \(0.99996647\)，第二大约为 \(4.5\times10^{-25}\)，一个通道主导透射。\(m=2.2\) 时引线仍能注入，穿过有限条带的透射已经极小。

本例的引线恰有一个能带边缘在 \(E_F=0\)。初次用 \(\eta_{\mathrm{lead}}=10^{-9}\) 时，\(m=1.0\) 相差约 \(1.84\times10^{-7}\)。扫描多个 \(\eta_{\mathrm{lead}}\) 后，本算例取 \(10^{-12}\)。同样的两端自能下，小条带逐列算法与直接求解完整矩阵的末端传播块也一致。

## 在本机重跑

在项目根目录的 PowerShell 运行以下命令。前两行使用单线程计算小矩阵。

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
conda run --name t04-b-transport python -m trackB.clean_strip
conda run --name t04-b-transport python -m trackB.verify_kwant
```

本机验证用 Python 3.12.16、NumPy 2.5.5、SciPy 1.18.1、Kwant 1.5.0。在另一台已安装 Conda 的机器上可以按环境文件安装。

```powershell
conda create --name t04-b-transport --solver classic --override-channels -c conda-forge --file trackB/environment.yml
```

只看一个样品时，在命令末尾加 `--mass 1.8`。查看两格宽的一列是什么样，可以用同一个环境打印它的 \(4\times4\) 矩阵。

```powershell
conda run --name t04-b-transport python -c "from trackB.clean_strip import slice_hamiltonian; print(slice_hamiltonian(2, 1.8))"
```

## 重跑全部无序扫描和图

在项目根目录运行。先核对几个固定样本，再扫描所有参数。已有的每个完整数据点会被跳过。要从空目录核对一轮，给 `run_sweeps` 加 `--output` 并指定另一个目录。`--suite` 也可指定 `reference`、`main`、`cylinder`、`size` 或 `energy` 单独计算。电脑核心数少时调低 `--workers`。

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
conda run --name t04-b-transport python -m trackB.verify_disorder
conda run --name t04-b-transport --no-capture-output python -u -m trackB.run_sweeps --suite all --workers 12
conda run --name t04-b-transport --no-capture-output python -u -m trackB.wang_benchmark --workers 4
conda run --name t04-b-transport python -m trackB.plot_results
conda run --name t04-b-transport python -m trackB.edge_profile
conda run --name t04-b-transport python -m trackB.verify_eta
```

本次补算可用以下命令单独复现。`bulk_size` 固定 \(m=2.2\)、\(E_F=0\)、\(W=8.5\) 和 \(L=3M\)，比较 \(M=20,40,60,80\) 的横向周期器件。`refinement` 固定 \(M=40,L=120\)，为既有的开边扫描加入 \(\Delta W=0.1\) 的局部网格。两套采样保留原有扫描文件。

```powershell
conda run --name t04-b-transport --no-capture-output python -u -m trackB.run_sweeps --suite bulk_size --workers 8
conda run --name t04-b-transport --no-capture-output python -u -m trackB.run_sweeps --suite refinement --workers 8
conda run --name t04-b-transport python -m trackB.plot_results --additions-only
conda run --name t04-b-transport python -X utf8 -m trackB.verify_eta --bulk-size
conda run --name t04-b-transport python -m trackB.verify_disorder --additions
conda run --name t04-b-transport python figs/trackB/build_prb_trackB_figures.py
conda run --name t04-b-transport python figs/trackB/B-device-schematic.py
```

加密扫描包含 \(m=2.2\) 的 \(\sigma_0,\sigma_z\) 开边器件，窗口为 \(W=2.2\)–\(3.2\) 和 \(W=5.4\)–\(6.8\)，每个新增点取 200 个实现。另扫描 \(m=1.8\) 的 \(\sigma_x\) 开边器件，窗口为 \(W=1.8\)–\(2.6\)，每个新增点取 100 个实现。与原网格重合的点从原数据读取。D 类圆柱比较的每个尺寸、每种无序取 160 个实现。\(\eta_s\) 降低一个数量级后，所抽查的 32 个配对随机质量样本在 \(M=20,80\) 的典型电导分别变化约 0.009% 和 0.20%。T04 存量 49 项 Kwant 对照的最大绝对误差为 \(7.26\times10^{-9}\)，新增 3 项抽查的最大绝对误差为 \(4.84\times10^{-7}\)。

| 文件 | 内容 |
| --- | --- |
| `data/trackB/B_Kwant_check.csv` | 4 个干净样品与 45 项无序验证的逐项核对。Kwant 比较用 \(10^{-8}\) 的绝对差阈值。常规完整切片 RGF 对照用 \(10^{-7}\)。触发稀疏求解的样本由 Kwant 独立核对。 |
| `data/trackB/B_eta_check.csv` | 选取六个强无序点，各 64 个成对样本，比较两种样品展宽。 |
| `data/trackB/B_*_g_*.npz` | 每份器件按 \(W\) 保留所有 `g` 和 `log_g`。用 `n` 选取每行的有效样本。`w`、`seed_w_index`、`realization` 重建输入。`metadata` 是 JSON 字符串，含参数、程序散列、库版本和种子构造。`sparse_fallbacks` 记录每行通过全样品求解复核的数目。 |
| `data/trackB/B_wang_*.npz` | Wang 等的扩展对表。`w` 使用该文的无序单位，归一化后参数和热导单位在 `metadata`。 |
| `data/trackB/B_edge_eigenchannel.npz` | 波强度对照的同一份无序矩阵、两种边界各自的最强透射入射态以及透射数据。 |
| `data/trackB/B_summary.csv` | 每点的均值、样本标准差、均值标准误、中位数、典型值以及原始文件名。`B_paired_boundaries.csv` 记录同一随机样本由开边改圆柱后的差值统计。 |
| `data/trackB/B_scan_additions.csv` | 57 个新增参数点的汇总，包括电导和对数电导的统计量及稀疏回退次数。对应原始数据为 `B_bulk_size_*.npz` 和 `B_refinement_*.npz`。 |
| `data/trackB/B_bulk_eta_check.csv` | \(W=8.5\) 随机质量圆柱在 \(M=20,80\) 各取 32 个无序实现，配对比较两种样品展宽。 |
| `data/trackB/B_added_Kwant_check.csv` | 新增扫描的三个指定样本与 Kwant 的逐项核对。 |
| `figs/trackB/build_prb_*.py`、`figs/trackB/B-device-schematic.py` | 生成论文全部 PRB 组图、物理机制原理图与输运器件示意图。 |
| `figs/trackB/` | 论文全部 16 幅矢量图 PDF、预览 PNG 和 [图件索引](../figs/trackB/README.md)。 |
| `paper/prb_submission/` | 中文 PRB 双栏合稿主框架、B 线独立交付版源码与参考文献（见 [合稿说明](../paper/prb_submission/README_合稿说明.md)）。 |

正式扫描的样品展宽为 \(\eta_s=10^{-8}\)，默认引线展宽为 \(\eta_\ell=10^{-12}\)。轨道选择性无序在 \(E_F=-0.3\) 处用 \(\eta_\ell=10^{-11}\)，使引线消元稳定。Wang 对表的理想导线采用解析自能。开边样品的引线用 López Sancho 消元，圆柱引线按离散横向动量求同一表面问题。对提示病态的递归样品，用同一能量和自能直接分解整个样品的稀疏矩阵。比如 \(W=6\) 的一个 \(\sigma_z\) 圆柱样本，初次递推给出约 6.04，全样品求解给出约 0.00262716，后者与 Kwant 相差 \(5.1\times10^{-11}\)。G 的大小在代码和图中以 \(e^2/h\) 作单位，Wang 热输运单独标出单位。

展宽核对用相同的无序场将 \(\eta_s\) 降低一个数量级。在 \(W=8.5\)、\(E_F=0\) 时，三个宽度的典型值变化都小于 0.5%，尺寸增长趋势保留。在 \(W=13\) 时的极小透射对展宽更敏感，随尺寸下降的趋势保留。

## 本轮评审补算

从项目根目录运行。新增无序回合沿用已记录的种子规则。

~~~powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
conda run --name t04-b-transport --no-capture-output python -u -m trackB.review_sweeps --workers 4
conda run --name t04-b-transport python -m trackB.review_sweeps --verify-cylinders
conda run --name t04-b-transport --no-capture-output python -u -m trackB.review_contacts --workers 4
conda run --name t04-b-transport python -m trackB.review_controls
conda run --name t04-b-transport python -m trackB.review_scba
conda run --name t04-b-transport python -m trackB.review_current
conda run --name t04-b-transport python -m trackB.review_strong
conda run --name t04-b-transport python from_scratch/stage2_scba_and_symmetry.py
~~~

圆柱偶宽／奇宽、拓扑侧宽度扫描、对称金属引线对照共新增 46 个器件参数点、4,456 个无序样本。
逐样本文件以 `B_review_cylinder_`、`B_review_reverse_`、`B_review_contacts_g_` 开头。
`B_review_summary.csv` 和 `B_review_contacts_summary.csv` 汇总对应结果，
`B_review_cylinder_kwant.csv` 记录圆柱对照的独立验证。
SCBA 重排残差及虚部阈值复算见 `B_review_scba_*.csv`。
键电流数据见 `B_review_current.npz`。强无序尺寸、方差、能量数据和斜率复统计见
`B_review_strong_*.csv`。图以 `B-review-` 开头。

## 深度评审补算：广义双不变量、散射拓扑证明与现实实验对应物

以下命令复现广义二阶玻恩双不变量 \((s(D),\varepsilon(D))\) 与粒子--空穴破缺检验、超越 \(g\approx 1\) 的三项纯输运拓扑证明（固定宽度长程标度 \(L=40\text{--}1920\)、双向注入手性电流、Fulga--Hassler--Akhmerov 散射矩阵反射绕数 \(Q\)），以及螺旋光子波导阵列与有源二维 QWZ 拓扑电路的微观模拟：

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
conda run --name t04-b-transport python -m trackB.review_generalized_born
conda run --name t04-b-transport python -m trackB.review_topology_proof
conda run --name t04-b-transport python -m trackB.photonic_counterpart
```

对应输出数据保存在 `data/trackB/B_generalized_born.json`、`data/trackB/B_topology_proof.json` 和 `data/trackB/B_photonic_counterpart.json`；论文最终双栏组图与物理机制原理图统一由 `figs/trackB/build_prb_*.py` 生成。全组参数与记号约定参见 [课程论文约定与计划](../docs/T04-课程论文-约定与计划.md)。
