# C 线交接文档（云端 → 本地执行端）

版本 2026-12-04，代码版本 `trackC-0.3.0`。读完这一份就能接手，不需要翻聊天记录。

> **12 月 5 日更新：两轮正式计算都已完成，合并后的数据在 `data/C/`，分析和六幅定稿图也已完成，结果见 [`RESULTS.md`](RESULTS.md)。** 本文档保留作为计算过程的记录，正文没有再改：文中的“75 项测试”是当时的数字，现在是 84 项（代码版本 `trackC-0.4.0`，新增的是分析与作图部分，计算部分未动）。

> **12 月 4 日更新：正式计算的第二轮改由另一台机器来跑。** 本文档的读者（第一执行端）只跑第一轮（4.4 节）；第二执行端的文档是 [`HANDOVER_ROUND2.md`](HANDOVER_ROUND2.md)；两轮的结果用 `merge_rounds.py` 合并（4.6、4.7 节）。相对 0.2.0，`tc/model.py`、`tc/marker.py`、`tc/spectral.py`、`tc/presets.py` 没有改动，已经算出来的结果全部有效。手里还是 0.2.0 的包也可以照常完成第一轮：把下文的 `--only-round 1` 换成 `--rounds 20` 即可。

## 0. 现状

- **课题**：课程论文 T04，“无序的矩阵结构如何决定拓扑安德森绝缘体的出现与消失”，Qi–Wu–Zhang 模型，三人小组。C 线负责实空间拓扑诊断（局域陈标记、谱诊断）、引言和文献库。
- **已完成**：C 线的全部计算代码、75 项测试、作图脚本，以及一轮验证流程用的小规模试算。这些都在云端跑通并核对过。
- **交给本地的事**：云端机器只有 2 个慢核，且每次回复后休眠，正式统计量跑不了。本地要做的是：装好、核对、跑正式计算、验收、把结果包发回、提交到仓库。**不需要写新的物理代码。**
- **期限**：初稿 12 月 6 日 24:00（课程所在时区）截止，计划当天白天提交。正式数据最好 12 月 4 日内回传。

**最短路径**（每一步的说明、预期输出和出错时的处理见第 4–7 节）：

```bash
python -m pytest trackC/tests -q                                   # 1. 75 passed
python trackC/run_all.py --plan quick --workers 2                  # 2. 一分钟预演
python trackC/verify_quick.py                                      #    all 22 checks passed
git checkout -b C/marker-code && git add trackC figs/C && git commit -m "C: marker and spectral code"   # 3. 先提交代码
python trackC/run_all.py --workers 8 --only-round 1                # 4. 正式计算的第一轮（每点前 20 个样本），可中断续跑
python trackC/check_against_pilot.py --data trackC/export/production_round1   # 5. 验收
# 6. 把 trackC/export/trackC_production_round1.zip 发回云端对话
# 7. 第二轮的包到手后合并入库（4.7 节）：
python trackC/merge_rounds.py trackC_production_round1.zip trackC_production_round2only.zip --plan production
```

## 1. 包里有什么

压缩包的顶层就是仓库根目录的结构，在仓库根目录解压即可；只新增 `trackC/` 和 `figs/C/` 下的文件，不覆盖别人的文件。在任意空目录解压也能独立运行。

| 路径 | 内容 |
|---|---|
| `trackC/HANDOVER.md` | 本文档 |
| `trackC/HANDOVER_ROUND2.md` | 第二执行端的文档（只跑第二轮） |
| `trackC/README.md` | 代码结构、约定的落实、数据文件格式 |
| `trackC/tc/` | 计算包：模型、局域陈标记、谱诊断、预设、分块运行、汇总、合并、作图公用部分 |
| `trackC/run_all.py` | **一条命令分轮跑完正式计算并打包**；`--only-round K` 只跑其中一轮 |
| `trackC/merge_rounds.py` | 把两台机器各自跑出的两轮结果按样本合并，写进 `data/C/` |
| `trackC/acceptance.py` | 只跑第二轮的机器用的验收（`run_all.py --only-round 2` 会自动调用） |
| `trackC/run_marker.py`、`run_spectral.py`、`collect.py` | 单项运行与汇总 |
| `trackC/verify_quick.py` | 装好之后的跨机器核对 |
| `trackC/check_against_pilot.py` | 正式数据的验收：与云端试算逐样本比对 |
| `trackC/tests/` | 75 项测试 |
| `trackC/reference/` | 参考数值：quick 预设的结果、$4\times4$ 参考矩阵、云端试算数据 `pilot/`（7 个文件，0.8 MB） |
| `trackC/handover/shared_changes.patch` | 三个共享文件的改动（见第 4.3 节） |
| `trackC/handover/SYNC_NOTE.md` | 发给 A、B 的同步说明，可直接贴进 PR 或群里 |
| `trackC/handover/pilot_figs/` | 五张云端试算图，看正式图大致长什么样 |
| `figs/C/*.py` | 五个作图脚本，只读 `data/C/` |

## 2. 已经核实的部分

| 项目 | 结果 |
|---|---|
| 测试 | `python -m pytest trackC/tests -q`：75 passed。覆盖跃迁矩阵与 $H(\mathbf k)$ 的对应、厄米性、粒子–空穴对称性（只对干净模型和 $\sigma_z$ 无序成立）、无序抽样与种子、标记的两种独立算法互验、$\sigma_x$/$\sigma_y$ 的旋转等价、稀疏与稠密对角化互验、能级间距比的 Poisson/GUE 标准值、分块运行与汇总、断点续跑、两轮的拆分（不重不漏）与合并（等于单机一次跑完的结果） |
| 两台机器分跑 | 在全新目录里演练过：0.2.0 的包跑第一轮、0.3.0 的包只跑第二轮、第三处合并；合并结果通过 `verify_quick.py` 的 22 项核对。正式预设上演练了验收、第二轮的开头、中断、`--pack-only` 和合并 |
| 标记定标（干净极限，$L=24$） | $m=+1$：$\bar c=-1.0000$；$m=-1$：$+1.0000$；$m=1.8$：$-0.8368$（靠近转变点的有限尺寸效应）；$m=2.2$：$-0.0057$；$m=3$：$0.0000$。全样本求和均小于 $10^{-11}$ |
| 交付包自检 | 在全新目录解压后，测试、quick 预演、`verify_quick.py`、`check_against_pilot.py`、五个作图脚本、共享补丁均通过 |
| 云端试算（只验证流程，不进论文） | 见附录 C |

## 3. 已定事项（照此执行，不要改）

1. **课程允许使用 AI，论文里需要声明**（2026-12-03 由 C 确认）。声明文字由 C 补写；使用记录在 `AI_USAGE.md`，这次的记录行已包含在共享补丁里。
2. **论文中英文都需要，是两份完整的稿子**（2026-12-04 由 C 确认）；不影响本地的计算任务。
3. **种子规则**：`SeedSequence([3, 无序类型, round(4W), 样本序号, L])`，无序类型 `s0`=0、`sz`=1、`sx`=2、`sy`=3。第五项 `L` 是 C 线加的，**需要同步给 A、B**（第 4.3 节）。规则只在 `trackC/tc/model.py` 的 `seed_entropy` 一处，不要改。
4. **标记的符号**：$c(\mathbf r)=-4\pi\,\mathrm{Im}\sum_\alpha\langle\mathbf r\alpha|PxQyP|\mathbf r\alpha\rangle$；$m=+1$ 时体平均为 $-1$，$m=-1$ 时为 $+1$。$m=2.2$ 的 TAI 平台上 $\bar c\to-1$。
5. **参数预设**在 `trackC/tc/presets.py`，与 `CONVENTIONS.md` 第 3、4 节一致：
   - `main`：$m=2.2$；$\sigma_0$、$\sigma_z$ 用 29 个 $W$（0–8 步长 0.5，2–4 与 5–7 加密到 0.25，另加 8.5、10、12、15），$\sigma_x$ 用 12 个 $W$；$L=24,32,40$；每点 50 个样本。
   - `bench`：$m=-1$、$\sigma_0$；$W=4,5,5.5,5.75,6,6.25,6.5,7,8$；$L=16,24,32$ 每点 100 个样本，$L=40$ 每点 50 个。
   - 谱 `main`：周期边界 $L=32,48,64$；$\sigma_0$、$\sigma_z$；25 个 $W$（1–18）；每点 100 个样本，每个样本取最靠近 $E_F=0$ 的 32 个能级。
   - `sy`：$\sigma_y$，$L=24$，12 个 $W$，每点 50 个样本（与 $\sigma_x$ 等价的对照）。

## 4. 本地任务（按顺序）

所有命令在仓库根目录运行。需要 Python、numpy、scipy、matplotlib（≥ 3.6）、pytest；仓库的 `environment.yml` 都包含。云端核对用的版本是 Python 3.13、numpy 2.5、scipy 1.18、matplotlib 3.11，更旧的版本没有测过，以 4.1 的核对结果为准。

### 4.1 解压并核对（约 2 分钟）

```bash
python -m pytest trackC/tests -q              # 预期：75 passed
python trackC/run_all.py --plan quick --workers 2
python trackC/verify_quick.py                 # 预期：all 22 checks passed
```

`verify_quick.py` 依次比较随机数序列、一个参考哈密顿量、体平均标记、$E_F$ 附近的能级。**任何一项 MISMATCH 都先停下来**（第 7 节），不要带着不一致去跑正式计算。

### 4.2 先提交代码，再开始计算

数据文件会记录运行时的代码版本（`trackC-0.3.0+<git 短哈希>`；`trackC/` 下有未提交的改动时后面带 `-dirty`），所以先把代码提交了再跑，记录下来的哈希才对应一个真实的提交。

- 分支 `C/marker-code`，内容是 `trackC/` 和 `figs/C/*.py`，按 `CONTRIBUTING.md` 开 PR。
- `trackC/runs/`、`trackC/export/` 已被 `trackC/.gitignore` 排除。
- 在 `requirements-ci.txt` 加上 `scipy` 之前，CI 的测试会因为缺 scipy 而失败，属于预期，由 4.3 的 PR 解决。

### 4.3 共享改动：单独开 PR，等三人批准，不要自行合并

```bash
git checkout -b shared/c-sync main
git apply --3way trackC/handover/shared_changes.patch
```

补丁改三个文件，在初始仓库上和在别处改过 `CONVENTIONS.md` 的仓库上都试过，能干净地打上。如果仍然打不上，就按下面的内容手工改：

| 文件 | 改动 |
|---|---|
| `requirements-ci.txt` | 加一行 `scipy` |
| `CONVENTIONS.md` 第 4 节 | 补两条：“$W$ 序号”取 `round(4W)`；四项之后各线可追加条目，C 线追加第五项 $L$ |
| `CONVENTIONS.md` 第 8 节 | 填入定标结果：$m=+1$ 时为 $-1$，$m=-1$ 时为 $+1$ |
| `CONVENTIONS.md` 第 9 节 | 论文语言：中英文都需要；AI 规范：允许使用，需声明 |
| `AI_USAGE.md` | 勾选“允许使用、需声明”；把“代码由组员独立完成”一句改为“每个人都要能解释自己那部分并对正确性负责”；加一行 2026-12-03 的使用记录 |

PR 加 `shared` 标签，正文用 `trackC/handover/SYNC_NOTE.md` 的内容，同时把它发给 A、B。

这个分支是从 `main` 拉出来的，上面没有 `trackC/` 的代码。提交并推送之后**切回 `C/marker-code`**（`git checkout C/marker-code`）再开始 4.4 的计算。

### 4.4 正式计算

先看本机的预计时间和内存（不到 1 分钟；去掉 `--max-samples 20` 就是两轮合计）：

```bash
python trackC/run_marker.py --preset main --max-samples 20 --bench --workers 8
```

然后一条命令跑完第一轮：

```bash
python trackC/run_all.py --workers 8 --only-round 1
```

（0.2.0 的包没有 `--only-round`，用 `--rounds 20`，效果相同。如果已经在跑不带这两个选项的默认命令：等输出里出现 `round 1 packed: ...` 之后按 Ctrl-C 停掉即可，第一轮的包不受影响。）

- `--workers` 取物理核数（Linux 用 `lscpu`，macOS 用 `sysctl -n hw.physicalcpu` 查看；`os.cpu_count()` 给的是逻辑核数，通常是物理核数的两倍）。内存：$L=40$ 每个进程峰值约 0.7 GB（云端实测 0.71 GB），8 个进程约 6 GB；不够就减小 `--workers`。
- 正式计算分两轮，两轮的样本不重叠。**第一轮**是每点的第 0–19 号样本，由本机来算，结束时生成 `trackC/export/trackC_production_round1.zip`；**第二轮**是其余的样本，由第二执行端按 `HANDOVER_ROUND2.md` 来算，生成 `trackC_production_round2only.zip`。两个包最后用 `merge_rounds.py` 合并（4.7 节）。
- 只有一台机器时，不带 `--only-round` 运行 `python trackC/run_all.py --workers 8` 就是原来的做法：先第一轮、再补齐全部样本，结束时直接写进 `data/C/`，不需要合并。
- 每轮内的顺序：谱 `main` → 标记 `main` → `bench` → `sy`。
- **随时可以中断**（Ctrl-C、`kill`、关机都行），重新运行同一条命令就从断点继续；已完成的小块在 `trackC/runs/` 下。0.3.0 在中断时立刻结束全部工作进程；0.2.0 在 `run_all.py` 运行中按 Ctrl-C 之后可能留下几个空闲的 python 工作进程（不再占用 CPU，但不会自己退出），Linux/macOS 用 `pkill -f trackC/run_` 清掉，Windows 在任务管理器里结束。
- 看进度：`python trackC/run_marker.py --preset main --max-samples 20 --status`。
- 后台运行（Linux/macOS）：`mkdir -p trackC/runs && nohup python trackC/run_all.py --workers 8 --only-round 1 > trackC/runs/run_all.log 2>&1 &`，用 `tail -f trackC/runs/run_all.log` 看输出。macOS 可在命令前加 `caffeinate -i` 防止休眠。Windows 直接开一个终端窗口运行，并关掉自动休眠。

计算量（按云端单核计；本机以 `--bench` 的输出为准）：

| 预设 | 样本数 | 云端单核 |
|---|---|---|
| 谱 `main` | 15000 | 2.1 小时 |
| 标记 `main` | 10059 | 22.4 小时 |
| 标记 `bench` | 3150 | 4.2 小时 |
| 标记 `sy` | 551 | 9 分钟 |
| 合计 | | 约 29 个 CPU 小时；第一轮约占 11 个，其余归第二执行端 |

云端单核每个样本的时间：标记 $L=24$ 约 1.0 s，$L=32$ 约 5 s，$L=40$ 约 18–21 s；谱 $L=32/48/64$ 约 0.17/0.42/0.92 s。

### 4.5 验收

第一轮结束后做一次，两轮合并之后再做一次：

```bash
python trackC/check_against_pilot.py --data trackC/export/production_round1   # 第一轮
python trackC/check_against_pilot.py                                          # 合并之后，查 data/C
```

预期输出 `all 7 comparable files reproduce the cloud pilot sample by sample`。云端试算和正式预设用的是同一组种子，重叠的样本必须逐个一致（标记容差 $10^{-6}$，能级 $10^{-7}$）。完整的验收标准见第 5 节。

### 4.6 回传

把 `trackC/export/trackC_production_round1.zip` 发回云端对话，**第一轮一结束就发，不用等第二轮**。包里是 20 个数据文件和一个 `run_info.json`（机器、库版本、各步耗时，自动生成），只有几 MB。第二执行端交回的是 `trackC_production_round2only.zip`（预计 10 MB 上下），同样发回云端对话。

云端拿到之后做：交叉点与 $W_c$ 的估计、标度分析、定稿图、各节文字。

### 4.7 入库、作图、提交数据

两个包都到手之后，在仓库根目录合并（云端也会做同样的合并并把结果发回，以先到者为准，两边的结果应当逐样本一致）：

```bash
python trackC/merge_rounds.py trackC_production_round1.zip trackC_production_round2only.zip --plan production
python trackC/check_against_pilot.py
```

第一条把两轮按样本合并，写进 `data/C/`，预期最后一行是 `all 20 files of plan 'production' hold the full number of samples`；两个包里都有的样本会逐个比对，对不上就拒绝合并（退出码 2），这时不要用任何数据，把输出发回。第二条预期 `all 7 comparable files reproduce the cloud pilot sample by sample`。之后作图：

```bash
python figs/C/marker_benchmark.py
python figs/C/marker_vs_W.py
python figs/C/marker_maps.py
python figs/C/spectral_strong.py
python figs/C/dos_zero_energy.py
```

- 图写到 `figs/C/<同名>.pdf`。云端做完分析后可能会给出改过的作图脚本，以后来的为准。
- 在 `data/MANIFEST.md` 登记数据文件。
- 分支 `C/data`：`data/C/*.npz`、`data/MANIFEST.md`、`figs/C/*.pdf`。数据只增不改；只提交两轮合并之后的最终文件。

### 4.8 选做（时间有余再跑）

| 命令 | 内容 | 备注 |
|---|---|---|
| `python trackC/run_marker.py --preset topo --workers 8` | $m=1.8$ 拓扑一侧，$\sigma_x$ 无序提前破坏陈绝缘体 | 之后 `python trackC/collect.py marker topo` |
| `python trackC/run_marker.py --preset big --workers 4` | $L=48$ 的几个点 | 每个进程估计约 1.3 GB（未实测） |
| `python trackC/run_spectral.py --preset big --workers 8` | 周期边界 $L=96$ | 之后 `python trackC/collect.py spec big` |

## 5. 验收标准

全部满足才算完成：

1. `pytest`：75 passed；`verify_quick.py`：22 项全过。
2. `check_against_pilot.py`：7 个文件全部 `ok`（第一轮的包和合并后的 `data/C/` 各查一次）。
3. 合并后的数据文件共 20 个，`merge_rounds.py --plan production` 报告样本齐全：标记 `main` 9 个（$\sigma_0$、$\sigma_z$、$\sigma_x$ × $L=24,32,40$），`bench` 4 个，`sy` 1 个，谱 6 个（$\sigma_0$、$\sigma_z$ × $L=32,48,64$）。
4. 样本数（`collect.py` 会打印每个文件的范围）：`main` 与 `sy` 每点 50，`bench` 每点 100（$L=40$ 为 50），谱每点 100；$W=0$ 只有 1 个样本，属正常。
5. `python trackC/collect.py marker main` 等命令打印的两项检查：`max |sum over sample|` 小于 $10^{-9}$；`smallest distance of an occupied level to E_F` 不是 0。
6. 物理上的粗检：$\sigma_x$ 与 $\sigma_y$ 的 $|\bar c|$ 全程小于 0.02；$m=2.2$、$W=0$ 时 $\bar c$ 在 $L=24$ 为 $-0.0057$，且绝对值随 $L$ 减小；$\sigma_0$、$\sigma_z$ 在 $W\approx4$–$5$ 的 $\bar c$ 随 $L$ 增大而更接近 $-1$。
7. 单个数据文件不超过 20 MB（预计每个不到 2 MB）。

第 6 条若不成立，不要自行“修”数据，把现象连同数据包一起回传。

## 6. 边界

可以做：

- 调 `--workers`、中断与续跑、只跑一部分（`--sizes 24,32`、`--kinds s0,sz`）。
- 修运行环境的问题（装包、路径、权限）。
- 按 `CONTRIBUTING.md` 在 C 线自己的目录下提交、开 PR。

不要做：

- 不改 `tc/model.py`、`tc/marker.py`、`tc/spectral.py` 的数值逻辑和种子规则。确有必要改时，先停下来告诉 C；改了之后 `verify_quick.py` 和 `check_against_pilot.py` 都不再有意义，要重新建立参考值。
- 不改 `tc/presets.py` 里已有预设的 $W$ 网格、尺寸和样本数；想加东西就新增一个预设。
- 不把 `quick`、`pilot` 的结果放进 `data/C/`（`collect.py` 默认不会）。
- 不自行合并共享文件的 PR；不改 A、B 目录下的东西。
- 数据包回传并确认之前，不删 `trackC/runs/`。

## 7. 故障排查

| 现象 | 处理 |
|---|---|
| `verify_quick.py` 第一行（随机数序列）就 MISMATCH | numpy 版本给出不同的随机数序列。换用较新的 numpy（≥ 1.22）重试；仍不一致就停下来回报版本号，不要继续 |
| 只有标记或能级 MISMATCH，前两行通过 | 回报 `verify_quick.py` 的完整输出和 numpy/scipy 版本、BLAS 库（`python -c "import numpy; numpy.show_config()"`） |
| `MemoryError` 或机器开始换页 | 减小 `--workers`；先用 `--sizes 24,32` 跑完小尺寸，再单独跑 `--sizes 40` |
| 比 `--bench` 的估计慢很多 | 线性代数库的线程数应为 1（脚本已设置环境变量 `OMP_NUM_THREADS` 等；如果环境里预先设成了别的值，改回 1）；笔记本接上电源；`--workers` 不要超过物理核数 |
| 某些小块失败（运行结束时会列出） | 重新运行同一条命令，只会重算失败的部分；反复失败就回报报错原文 |
| 谱计算报 `ArpackNoConvergence` | 同上，重跑一次；仍失败则回报是哪个 $(W, L)$ |
| Windows 上多进程报错 | 用 `python trackC/run_all.py ...` 直接从终端运行，不要在交互式解释器或 notebook 里调用 |
| 补丁打不上 | 按 4.3 的表手工改 |

## 8. 云端接下来做什么

不依赖本地数据、已经可以开始的：

- `paper/refs.bib`：从 Crossref 和 arXiv 的元数据生成并逐条核对。
- 方法部分的文字（`sec2_marker_C`、`appC_marker`），中英文。

等数据回传之后：

- 基准的交叉点与 $W_c$ 估计（含误差）、标度坍缩；主结果与谱诊断的定稿图。
- `sec4_topo_C`、`sec5_strong_C`、`sec1_intro` 的文字，中英文。

12 月 4 日的进展：`paper/refs.bib`（61 条，逐条核对）和方法部分、附录 C 的中英文初稿已经交给 C；“中英文都需要”已确认为两份完整的稿子。

## 9. 时间表

| 时间 | 本地 | 云端 |
|---|---|---|
| 12 月 3 日夜 – 4 日 | 4.1–4.4；第一轮结束即回传 | 文献库、方法部分文字 |
| 12 月 4 日 – 5 日上午 | 第二执行端跑第二轮并交回；两轮合并、验收、入库 | 合并、分析、定稿图、结果部分文字 |
| 12 月 5 日 | 三条线合并、交叉审阅 | 按审阅意见改 |
| 12 月 6 日 | 白天提交初稿（24:00 截止） | — |

## 附录 A：命令速查

```bash
python trackC/run_marker.py --list                         # 列出预设
python trackC/run_marker.py --preset main --status         # 进度
python trackC/run_marker.py --preset main --bench          # 本机耗时与内存估计
python trackC/run_marker.py --preset main --workers 8      # 单独跑一个预设
python trackC/collect.py marker main                       # 汇总到 data/C 并打印均值与检查项
python trackC/collect.py marker main --zip                 # 同时打包到 trackC/export/
python trackC/run_all.py --only-round 1 --pack-only        # 不计算，把第一轮已完成的部分打包（提前回传用）
python trackC/merge_rounds.py A.zip B.zip --plan production   # 合并两台机器的结果到 data/C 并检查是否齐全
python trackC/dump_reference_matrix.py                     # 重新生成 4x4 参考矩阵
```

## 附录 B：数据文件

- 标记：`data/C/C_marker_<无序>_m<m>_E0_L<L>.npz`；谱：`data/C/C_spec_<无序>_m2.2_E0_L<L>pbc.npz`。
- 读取：`from tc import collecting; params, arr = collecting.load(path)`。字段说明见 `trackC/README.md`。
- `params` 里有 $m$、$E_F$、无序类型、$W$ 列表、尺寸、样本数、边界条件、标记的定义、种子规则；另有 `seeds`（逐样本）和 `code_version`。

## 附录 C：参考数值（云端，低统计量，只用于比对）

体平均标记 $\bar c$，$m=2.2$，$L=24$，每点 10 个样本（均值 ± 标准误）：

| $W$ | 3 | 4 | 4.5 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|
| $\sigma_0$ | $-0.481\pm0.042$ | $-0.844\pm0.029$ | $-0.810\pm0.052$ | $-0.677\pm0.055$ | $-0.573\pm0.034$ | $-0.225\pm0.032$ | $-0.124\pm0.025$ |
| $\sigma_z$ | $-0.299\pm0.041$ | $-0.915\pm0.017$ | $-0.955\pm0.013$ | $-0.971\pm0.020$ | $-0.504\pm0.068$ | $-0.385\pm0.050$ | $-0.153\pm0.046$ |

$\sigma_x$ 在所有 $W$ 上 $|\bar c|\le0.006$。

基准 $m=-1$、$\sigma_0$，每点 20 个样本：

| $W$ | 4 | 5 | 5.5 | 5.75 | 6 | 6.25 | 6.5 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|---|
| $L=16$ | 0.874 | 0.533 | 0.424 | 0.295 | 0.263 | 0.226 | 0.194 | 0.137 | 0.031 |
| $L=24$ | 0.898 | 0.552 | 0.407 | 0.310 | 0.318 | 0.244 | 0.173 | 0.090 | 0.032 |

标准误在 0.012–0.045 之间。两条曲线在 $W=6.25$ 与 $6.5$ 之间换序，与文献值 $W_c=6.01\pm0.02$（arXiv:2606.03426）大致相符，但这个统计量定不了 $W_c$，要靠正式数据。

正式数据的前 10 个（基准为前 20 个）样本与上表所用的样本完全相同，50 个样本的均值应在两到三倍标准误之内与上表一致。
