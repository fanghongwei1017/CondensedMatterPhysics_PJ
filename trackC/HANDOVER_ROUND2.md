# C 线第二轮交接文档（给第二执行端）

版本 2026-12-04，代码版本 `trackC-0.3.0`。读完这一份就能开工，不需要翻聊天记录，也不需要读 `HANDOVER.md`（那是第一执行端的文档）。

## 0. 你要做的事

C 线的正式计算分成两轮，两轮的样本互不重叠：

| | 样本 | 谁来算 |
|---|---|---|
| 第一轮 | 每个参数点的第 0–19 号样本 | 第一执行端（另一台机器，与你无关） |
| **第二轮** | **每个参数点的第 20 号及之后的样本** | **你** |

每个样本的随机数种子由（无序类型、$W$、样本序号、$L$）唯一确定，所以两台机器不需要交换任何文件，各算各的，最后由云端把两边的结果按样本合并。

**最短路径**（在解压出来的目录里运行，即包含 `trackC/` 的那一层）：

```bash
python -m pytest trackC/tests -q                       # 1. 预期 75 passed
python trackC/run_all.py --only-round 2 --workers 8    # 2. 先自动验收，通过后开始第二轮；可中断续跑
# 3. 把 trackC/export/trackC_production_round2only.zip 交回给 C
```

`--workers` 换成本机的物理核数。**不需要 git，不需要提交任何东西，不需要写新代码。**

期限：论文初稿 12 月 6 日截止，这一轮的数据越早交回越好，建议不晚于 12 月 5 日上午（以 C 的安排为准）。来不及全部算完时见 3.5 节。

## 1. 背景（知道这些就够）

- 课题：无序的 Qi–Wu–Zhang 模型中的拓扑安德森绝缘体。C 线算两类量：开边界下的**局域陈标记**（对 $2L^2\times2L^2$ 的稠密矩阵做对角化，$L=16$–$40$，计算量的主体）和周期边界下 $E_F$ 附近的**能级与逆参与率**（稀疏矩阵，很快）。
- 每个参数点要对许多无序样本做平均：主结果每点 50 个样本，文献基准每点 100 个（$L=40$ 为 50 个），谱每点 100 个。前 20 个归第一轮，其余归第二轮。
- 程序把样本切成小块（标记每块 5 个样本，谱每块 10 个），每块算完写一个文件，所以随时可以中断，重跑同一条命令就从断点继续。

## 2. 包里有什么

压缩包解压后得到 `trackC/` 和 `figs/C/` 两个目录。**请解压到一个新的空目录**，不要和第一执行端共用目录。

| 路径 | 内容 |
|---|---|
| `trackC/HANDOVER_ROUND2.md` | 本文档 |
| `trackC/run_all.py` | 一条命令：验收 → 跑第二轮 → 汇总 → 打包 |
| `trackC/acceptance.py` | 验收：重算一小部分参考样本，与云端试算逐样本比对 |
| `trackC/merge_rounds.py` | 合并两轮的结果（不是你的任务，见第 7 节） |
| `trackC/run_marker.py`、`run_spectral.py`、`collect.py` | 单项运行与汇总（`run_all.py` 会调用它们） |
| `trackC/tc/` | 计算包：模型、局域陈标记、谱诊断、参数预设、分块运行、汇总、合并 |
| `trackC/tests/` | 75 项测试 |
| `trackC/reference/` | 参考数值，验收时用 |
| 其余（`HANDOVER.md`、`README.md`、`handover/`、`figs/C/`） | 第一执行端和作图用的东西，你用不到 |

## 3. 步骤

### 3.1 环境

需要 Python 3.9 或更新的版本、numpy、scipy，跑测试还需要 pytest（作图才用到 matplotlib，你不需要）。云端核对用的是 Python 3.13、numpy 2.5、scipy 1.18；更旧的版本没有测过，是否可用以 3.2 的验收结果为准。

### 3.2 测试与验收

```bash
python -m pytest trackC/tests -q          # 几秒钟，预期 75 passed
```

验收不用单独运行，`run_all.py --only-round 2` 开头会自动做，**不通过就不会开始计算**。它做的事：第二轮的样本和云端的参考数据没有任何重叠，无从比对，所以先在 `trackC/runs_acceptance/` 里重算一小部分第一轮的样本（共 928 个，都是小尺寸），再与包里的云端试算数据逐样本比较。通过时的最后一行是：

```
acceptance passed: all 7 reference files reproduced sample by sample (628 samples, largest difference ..., ... min). This machine may produce data.
```

在云端的两个慢核上这一步用了 4.7 分钟（8.8 个 CPU 分钟），本机用 8 个进程估计一两分钟。想先单独看一眼验收结果，可以运行 `python trackC/acceptance.py --workers 8`；之后 `run_all.py` 再做时会直接复用已算好的部分，只需几秒。

验收不通过时停下来，按第 6 节处理，**不要用 `--skip-acceptance` 绕过去**。

### 3.3 估算本机耗时（可选，不到 1 分钟）

```bash
python trackC/run_marker.py --preset main --from-sample 20 --bench --workers 8
```

它对每个尺寸实测一个样本，打印第二轮主体部分的 CPU 时间和按 `--workers` 折算的墙上时间。第二轮的全部工作量：

| 预设 | 内容 | 第二轮样本数 | 云端单核（12 月 4 日实测） |
|---|---|---|---|
| 谱 `main` | $\sigma_0$、$\sigma_z$；$L=32,48,64$；25 个 $W$；每点 80 个 | 12000 | 2.1 小时 |
| 标记 `main` | $m=2.2$；$\sigma_0$、$\sigma_z$（28 个 $W$）、$\sigma_x$（11 个 $W$）；$L=24,32,40$；每点 30 个 | 6030 | 17.4 小时 |
| 标记 `bench` | $m=-1$、$\sigma_0$；9 个 $W$；$L=16,24,32$ 每点 80 个，$L=40$ 每点 30 个 | 2430 | 3.3 小时 |
| 标记 `sy` | $\sigma_y$；$L=24$；11 个 $W$；每点 30 个 | 330 | 6 分钟 |
| 合计 | 2958 个小块 | 20790 | 约 23 个 CPU 小时 |

云端的核很慢（标记每个样本 $L=24/32/40$ 约 1.1/6.3/24 s，谱 $L=32/48/64$ 约 0.17/0.54/1.14 s），而且两次实测之间有两成左右的浮动；一般的台式机或工作站会快不少，以本机 `--bench` 的输出为准。

### 3.4 运行

```bash
python trackC/run_all.py --only-round 2 --workers 8
```

- `--workers` 取**物理核数**（Linux 用 `lscpu`，macOS 用 `sysctl -n hw.physicalcpu` 查看；`os.cpu_count()` 给的是逻辑核数，通常是物理核数的两倍）。内存：$L=40$ 每个进程峰值约 0.72 GB，8 个进程约 6 GB；不够就减小 `--workers`。
- 顺序：验收 → 谱 `main` → 标记 `main` → `bench` → `sy` → 汇总并打包。每个预设内部，所有参数点先各算下一块，再算再下一块，小尺寸在前；所以中途停下时，已有的样本在各参数点之间是均匀的。
- **随时可以中断**（Ctrl-C、`kill`、关机都行），重新运行同一条命令就从断点继续。按下 Ctrl-C 后程序立刻退出，工作进程一并结束，正在算的那一块作废（最多损失每个进程一块的时间）。已完成的小块在 `trackC/runs/` 下。
- 看进度：`python trackC/run_marker.py --preset main --from-sample 20 --status`（其余预设把 `main` 换成 `bench`、`sy`，谱用 `run_spectral.py`）。
- 后台运行（Linux/macOS）：`mkdir -p trackC/runs && nohup python trackC/run_all.py --only-round 2 --workers 8 > trackC/runs/round2.log 2>&1 &`，用 `tail -f trackC/runs/round2.log` 看输出。macOS 可在命令前加 `caffeinate -i` 防止休眠。Windows 直接开一个终端窗口运行，并关掉自动休眠。
- 这条命令**不会**去算第一轮的样本，也**不会**往 `data/C/` 写东西；它只产生 `trackC/runs/`、`trackC/runs_acceptance/` 和 `trackC/export/`。

正常结束时的最后几行：

```
round 2 packed: trackC/export/trackC_production_round2only.zip  (20 data files, ... MB, complete, acceptance passed)  <- send this file back
round 2 finished. This zip holds only this round's samples: combine it with the other rounds by
    python trackC/merge_rounds.py <zip of round 1> <zip of round 2> --plan production
```

### 3.5 交回

把 **`trackC/export/trackC_production_round2only.zip`** 交给 C（由 C 发回云端对话）。预计 10 MB 上下，里面是 20 个数据文件、一个自动生成的 `run_info.json`（机器、库版本、各步耗时、验收结果）和 `acceptance/` 目录（验收时重算的 7 个小文件，供云端复核）。

**来不及全部算完**：先 Ctrl-C 停下，然后

```bash
python trackC/run_all.py --only-round 2 --pack-only
```

它不做任何计算，只把已完成的部分汇总打包成同名的 zip（输出里会标明 `UNFINISHED: 已完成块数 of 总块数`）。交回之后可以再用 3.4 的命令接着算，算完后生成的 zip 会覆盖这一个，到时再交一次。

在 C 确认收到并合并成功之前，不要删 `trackC/runs/`。

## 4. 验收标准

全部满足才算完成：

1. `pytest`：75 passed。
2. 验收：7 个参考文件全部 `ok`，最后一行是 `acceptance passed`。
3. `run_all.py` 最后一行的括号里是 `20 data files`、`complete`、`acceptance passed`。
4. 汇总步骤打印的每个文件的样本数范围（`samples per W: a-b`）：

   | 文件 | 应为 |
   |---|---|
   | `C_marker_{s0,sz,sx}_m2.2_E0_L{24,32,40}.npz`（9 个）、`C_marker_sy_m2.2_E0_L24.npz` | 30-30 |
   | `C_marker_s0_m-1_E0_L{16,24,32}.npz` | 80-80 |
   | `C_marker_s0_m-1_E0_L40.npz` | 30-30 |
   | `C_spec_{s0,sz}_m2.2_E0_L{32,48,64}pbc.npz`（6 个） | 80-80 |

   这些文件里第 0–19 号样本的位置是空的（NaN），也没有 $W=0$ 那一行，属正常：那些归第一轮。
5. 运行结束时没有列出失败的小块。

物理上对不对不在这里判断，要等两轮合并之后由云端来看。看到可疑的现象不要自行“修”数据，连同数据包一起告诉 C。

## 5. 边界

可以做：

- 调 `--workers`、中断与续跑。
- 调整先后：想先算某个预设，可以单独运行它，例如 `python trackC/run_marker.py --preset bench --from-sample 20 --workers 8`，之后照常运行 3.4 的命令（已完成的小块会被跳过）。**单独运行时必须带 `--from-sample 20`**，否则会去重算第一轮的样本。
- 修运行环境的问题（装包、路径、权限）。

不要做：

- 不改 `trackC/tc/` 里的任何代码，尤其是 `model.py`、`marker.py`、`spectral.py` 的数值逻辑、种子规则，以及 `presets.py` 里的 $W$ 网格、尺寸和样本数。改了之后两台机器的结果就对不上了。
- 不去算第一轮（不要运行不带 `--only-round 2` / `--from-sample 20` 的正式计算命令）。算了也不会出错，只是白费时间。
- 不向课题仓库提交、推送或开 PR；不动 A、B 两条线的任何东西。数据入库由 C 在合并之后做。
- 不把验收用的 `trackC/runs_acceptance/` 里的东西当成正式数据。

## 6. 故障排查

| 现象 | 处理 |
|---|---|
| 验收出现 `MISMATCH` 或 `MISSING` | 停下来。运行 `python trackC/run_all.py --plan quick --workers 2` 和 `python trackC/verify_quick.py`，把两者的完整输出连同 numpy、scipy 的版本和 `python -c "import numpy; numpy.show_config()"` 的输出交给 C。`verify_quick.py` 第一行（随机数序列）就不一致时，问题出在 numpy 的随机数序列上，换成与云端相近的版本（numpy 2.x）再试 |
| `MemoryError` 或机器开始换页 | 减小 `--workers`；或先单独跑小尺寸：`python trackC/run_marker.py --preset main --from-sample 20 --sizes 24,32 --workers 8`，再减小进程数运行 3.4 的命令 |
| 比 `--bench` 的估计慢很多 | 线性代数库的线程数应为 1（脚本已设置 `OMP_NUM_THREADS` 等环境变量；如果环境里预先设成了别的值，改回 1）；笔记本接上电源；`--workers` 不要超过物理核数 |
| 某些小块失败（运行结束时会列出） | 重新运行同一条命令，只会重算失败的部分；反复失败就把报错原文交给 C |
| 谱计算报 `ArpackNoConvergence` | 同上，重跑一次；仍失败则报告是哪个 $(W, L)$ |
| Windows 上多进程报错 | 用 `python trackC/run_all.py ...` 直接从终端运行，不要在交互式解释器或 notebook 里调用 |
| 中断后目录里有 `*.tmp*.npz` | 没写完的临时文件，不影响结果，可以不管 |
| `--pack-only` 提示 `nothing to pack` | 第二轮还没有任何小块完成 |

## 7. 合并（备查：由云端或 C 来做，不是第二执行端的任务）

两个包都到手之后，在任意一处装有本包的地方运行：

```bash
python trackC/merge_rounds.py trackC_production_round1.zip trackC_production_round2only.zip --plan production
python trackC/check_against_pilot.py
```

- 第一条把两轮按样本合并，写进 `data/C/`（20 个文件），并对照预设检查样本是否齐全；齐全时最后一行是 `all 20 files of plan 'production' hold the full number of samples`。两边都有的样本会逐个比对，对不上就拒绝合并。
- 第二条是合并结果的验收，预期 `all 7 comparable files reproduce the cloud pilot sample by sample`。
- 第一轮的包由 0.2.0 版代码产生、第二轮的由 0.3.0 版产生，这没有问题：0.3.0 只增加了“分机器跑”和“合并”的功能，数值部分一个字没动，用旧包做第一轮、新包做第二轮再合并的流程已经在小规模预设上从头到尾演练过。

## 8. 请 C 转达给第一执行端的话

1. **只跑第一轮。** 还没开始正式计算：用 `python trackC/run_all.py --workers 8 --rounds 20`。已经在跑默认的两轮命令：等输出里出现 `round 1 packed: trackC/export/trackC_production_round1.zip` 之后按 Ctrl-C 停掉即可（让它继续跑也不会出错，只是和第二执行端重复劳动）。0.2.0 版在 `run_all.py` 运行中按 Ctrl-C 之后，可能留下几个 python 工作进程：它们把已经领到的几个小块算完就空闲下来，不再占用 CPU，但不会自己退出。Linux/macOS 用 `pkill -f trackC/run_` 清掉，Windows 在任务管理器里结束多余的 python 进程。0.3.0 已修正。
2. 第一轮的包照旧：`python trackC/check_against_pilot.py --data trackC/export/production_round1` 验收后，把 `trackC_production_round1.zip` 发回。
3. 第一轮结束之后（不要在计算进行中替换文件），把仓库里的 `trackC/` 更新到 0.3.0：在仓库根目录解压本包覆盖，`python -m pytest trackC/tests -q` 应为 75 passed，然后提交到 `C/marker-code` 分支。相对 0.2.0 的改动：新增 `acceptance.py`、`merge_rounds.py`、`tc/merging.py`、`tests/test_rounds.py`、本文档；`run_all.py`、`collect.py`、`tc/jobs.py`、`tc/runner.py`、`tc/collecting.py` 增加了选项，并修正了中断时的进程清理；版本号、两份文档和 `.gitignore` 有更新；`tc/model.py`、`tc/marker.py`、`tc/spectral.py`、`tc/presets.py` 未改。
4. `AI_USAGE.md` 的 12 月 4 日一行请补上这次的内容，例如：“第二轮分机运行与两轮结果合并的脚本、验收脚本、第二轮交接文档（`trackC/`）”。

## 附录：命令速查

```bash
python trackC/run_all.py --only-round 2 --workers 8                       # 验收 + 第二轮 + 打包
python trackC/run_all.py --only-round 2 --pack-only                       # 不计算，只把已完成的部分打包
python trackC/acceptance.py --workers 8                                   # 只做验收
python trackC/run_marker.py --preset main --from-sample 20 --status       # 第二轮的进度
python trackC/run_marker.py --preset main --from-sample 20 --bench        # 本机耗时与内存估计
python trackC/run_marker.py --list                                        # 列出预设
```
