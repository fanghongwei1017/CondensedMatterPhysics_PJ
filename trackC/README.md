# C 线：实空间拓扑与局域化诊断，兼引言与文献库

目标：用局域陈标记证明电导平台是拓扑的，从体态的角度为强无序端的结论提供旁证；同时负责引言、`paper/refs.bib` 和论文模板。详见 `docs/` 里 pipeline 文档的 3.3 节。

**正式计算已经完成并合并，结果见 [`RESULTS.md`](RESULTS.md)**：验收情况、全部数字、六幅图的图注、写进论文时的注意事项。数字由 `python trackC/analyze.py` 给出（存为 `data/C/C_analysis.json`），图由 `figs/C/` 下的同名脚本画出。

计算是怎么跑的见 [`HANDOVER.md`](HANDOVER.md)（现状、命令、验收标准、回传清单）和 [`HANDOVER_ROUND2.md`](HANDOVER_ROUND2.md)（只跑第二轮的机器）。

## 任务

| 编号 | 内容 | 对应的命令 |
|---|---|---|
| C-1 | 局域陈标记与干净极限定标 | `python -m pytest trackC/tests -q` |
| C-2 | 复现文献基准：$m=-1$、$\sigma_0$ 无序，不同 $L$ 的标记曲线在 $W\approx6.0$ 附近交叉 | `run_marker.py --preset bench` |
| C-3 | 主结果：$m=2.2$，体平均标记 $\bar c(W)$，$L=24,32,40$；三幅空间分布图 | `run_marker.py --preset main`（另有 `sy`） |
| C-4 | 谱诊断：$E_F=0$ 附近的能级间距比、逆参与率、态密度 | `run_spectral.py --preset main` |
| C-5 | 引言与文献综述初稿 | — |
| C-6 – C-9 | 加分项：拓扑一侧 $m=1.8$（`topo`）；$L=48$（`big`）；标度坍缩；Bott 指标 | 有余力再做 |

C-2 到 C-4 加上 `sy` 可以用一条命令跑完：`python trackC/run_all.py --workers 8`。两台机器分着跑时，一台用 `--only-round 1`（每点第 0–19 号样本），另一台用 `--only-round 2`（其余样本），最后 `python trackC/merge_rounds.py 第一轮.zip 第二轮.zip --plan production` 合并。

## 代码结构

```
trackC/
  HANDOVER.md        交接文档（入口）
  HANDOVER_ROUND2.md 只跑第二轮的机器用的交接文档
  tc/model.py        哈密顿量（开/周期边界）、无序抽样与种子、k 空间陈数（定标用）
  tc/marker.py       Bianco–Resta 局域陈标记、体平均、按环平均的剖面
  tc/spectral.py     E_F 附近的能级（shift-invert）、IPR、能级间距比、态密度
  tc/presets.py      参数预设（W 网格、尺寸、样本数），改统计量只改这里
  tc/jobs.py         把一次运行切成小块（chunk），每块一个文件
  tc/runner.py       并行、断点续跑、进度与剩余时间
  tc/collecting.py   把小块合并成 data/C/ 下的数据文件
  tc/merging.py      把几台机器各自汇总的数据文件按样本合并
  tc/analysis.py     分析：尺寸斜率、标度拟合、玻恩质量、IPR 指数、态密度；误差用固定种子的自助法
  tc/plotting.py     C 线各图共用的颜色、标记、样式
  run_all.py         分轮跑完全部正式计算并打包（--only-round K 只跑一轮，--pack-only 只打包）
  merge_rounds.py    合并各轮的包，写进 data/C/，并对照预设检查样本是否齐全
  acceptance.py      只跑后一轮的机器的验收：重算一小部分参考样本，与云端试算比对
  analyze.py         读 data/C/，打印论文里用到的全部数字，并写进 data/C/C_analysis.json
  run_clean_scan.py  干净模型的标记随质量的变化（L=24），弱无序对比图要用
  run_marker.py  run_spectral.py  collect.py
  verify_quick.py  check_against_pilot.py  dump_reference_matrix.py
  RESULTS.md         正式结果摘要（数字、图注、注意事项）
  analysis_output.txt  analyze.py 的完整输出
  tests/             84 项测试，其中 test_model.py 就是约定核对清单
  reference/         参考数值：quick 预设的结果、4×4 参考矩阵、云端试算数据（pilot/）
  handover/          共享改动的补丁、给 A/B 的同步说明、云端试算图
figs/C/              每幅图一个同名脚本，只读 data/C/；六幅定稿图的 PDF 也在这里
```

## 从数据到数字和图

```bash
python trackC/merge_rounds.py 第一轮.zip 第二轮.zip --plan production   # 合并 -> data/C（已完成）
python trackC/check_against_pilot.py     # 验收：与云端试算逐样本比对
python trackC/run_clean_scan.py          # 干净模型的质量扫描，约半分钟
python trackC/analyze.py                 # 全部数字，约一分钟；两次运行的输出逐位相同
python figs/C/marker_vs_W.py             # 六幅图各一条命令，输出 figs/C/<同名>.pdf
```

| 图 | 内容 |
|---|---|
| `marker_vs_W` | 主图：$\bar c(W)$，$\sigma_0$、$\sigma_z$ 各三个尺寸，$\sigma_x$ 作对照 |
| `marker_maps` | 单样本的 $c(\mathbf r)$ 空间分布，四种情形 |
| `marker_benchmark` | 文献基准 $m=-1$：原始曲线与标度坍缩 |
| `marker_born_mass` | 弱无序：四种无序的标记与干净模型在玻恩质量处的标记 |
| `spectral_strong` | $E_F$ 附近的能级间距比与 IPR 指数 |
| `dos_zero_energy` | 零能附近的态密度，$\sigma_0$ 与 $\sigma_z$ |

## 约定的落实（与 `CONVENTIONS.md` 对照）

- 模型、跃迁矩阵、格点与轨道的编号：`tc/model.py` 开头的说明；`tests/test_model.py` 逐条验证（平面波检验对应傅里叶约定，$i\sigma_y$ 为实矩阵，粒子–空穴对称性只在干净模型和 $\sigma_z$ 无序下成立）。
- 无序：$V_{\mathbf r}$ 在 $[-W/2,W/2]$ 均匀分布，$W$ 为全宽。
- 种子：`SeedSequence([3, 无序类型, round(4W), 样本序号, L])`。前四项是约定里的四项，“$W$ 序号”取 $W$ 在 0.25 网格上的序号；**第五项 $L$ 是 C 线加的**，为的是不同尺寸的样本彼此独立。规则只在 `tc/model.py` 的 `seed_entropy` 一处。
- 陈标记的符号：$c(\mathbf r)=-4\pi\,\mathrm{Im}\sum_\alpha\langle\mathbf r\alpha|PxQyP|\mathbf r\alpha\rangle$，体平均等于占据带的陈数 $C=\frac1{2\pi}\int F$（$F=\partial_{k_x}A_y-\partial_{k_y}A_x$，$A=i\langle u|\nabla_{\mathbf k}u\rangle$）。定标结果：**$m=+1$ 时为 $-1$，$m=-1$ 时为 $+1$**，$|m|>2$ 时为 0。
- 数据文件名与内容：`data/C/C_marker_<无序>_m<m>_E0_L<L>.npz`、`data/C/C_spec_<无序>_m<m>_E0_L<L>pbc.npz`，含 `params`（JSON 字符串）、`seeds`、`code_version` 和逐样本数组。用 `tc.collecting.load(path)` 读取。

## 数据文件里有什么

标记（开边界）：`W`、`nsamp`、`cbar[iW, 样本]`（中心 $(L/2)^2$ 区域的平均）、`ring[iW, 样本, d]`（距边界 $d$ 的方环上的平均，可以事后换体区域的取法）、`csum`（全样本求和，应为 0）、`etop`（最高占据能级到 $E_F$ 的距离）、`nocc`、`cmap_mean[iW]`（样本平均的空间分布）、`cmap_nsamp[iW]`（`cmap_mean` 平均了多少个样本；等于 `nsamp`，只有合并了样本部分重叠的几份结果时才会更少）、`cmap_samples[iW, 0:2]`（前两个样本的空间分布）、`seeds`。

谱（周期边界）：`W`、`nsamp`、`evals[iW, 样本, k]`（最靠近 $E_F$ 的 $k$ 个能级）、`ipr[iW, 样本, k]`、`seeds`。

未完成的样本在浮点数组里是 NaN，在 `seeds` 里是 $-1$。$W=0$ 只有一个样本。

只含一部分样本的文件（某一轮单独汇总的结果）在 `params` 里多一项 `sample_range`；合并后的文件多一项 `merged_from`（来源的文件名），`code_version` 列出各来源的代码版本。

## 自检

- 干净极限：$m=\pm1$ 时 $\lvert\bar c\rvert=1$ 且两者反号，$m=2.2$ 时接近 0；全样本求和为 0
- 标记的两种算法（显式投影算符、占据子空间）结果一致；$\sigma_x$ 与 $\sigma_y$ 无序由 90° 旋转相联系
- 稀疏 shift-invert 得到的能级与稠密对角化一致；能级间距比在随机矩阵上给出 Poisson 与 GUE 的标准值

## 容易踩的坑

- 标记的符号和归一化因文献而异，以干净模型的定标为准。无能隙区标记不量子化是正常现象。
- 转变点附近尺寸效应很大，结论看随尺寸的变化趋势。
- $\sigma_z$ 无序下能谱关于零对称，占据态固定取 $E<0$ 的本征态；能级间距比只用 $E>0$ 一侧。
- 计算量按 $L^6$ 增长，内存按 $L^4$ 增长（$L=40$ 每个进程约 0.7 GB，$L=48$ 约 1.3 GB）。
