# C 线正式数据清单

2026 年 12 月 5 日补交，两台机器共完成 13,760 个陈标记样本和 15,000 个谱样本。每项实验的完整无序强度网格及逐点样本数分别保存在 `W`、`nsamp`。含 $W=0$ 的网格在该点只有一个干净样本。

第一轮数据版本为 `trackC-0.2.0+65418a1`，第二台机器的数据版本为 `trackC-0.3.0+nogit`。合并与分析使用交付版本 `trackC-0.4.0`。详见[结果摘要及复现步骤](../trackC/RESULTS.md)。

| 数据文件 | 量 | 无序通道 | 质量 $m$ | 边长 $L$ | $W$ 点数 | 样本总数 |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| [C_marker_s0_m-1_E0_L16.npz](C/C_marker_s0_m-1_E0_L16.npz) | 开边界陈标记 | s0 | -1 | 16 | 9 | 900 |
| [C_marker_s0_m-1_E0_L24.npz](C/C_marker_s0_m-1_E0_L24.npz) | 开边界陈标记 | s0 | -1 | 24 | 9 | 900 |
| [C_marker_s0_m-1_E0_L32.npz](C/C_marker_s0_m-1_E0_L32.npz) | 开边界陈标记 | s0 | -1 | 32 | 9 | 900 |
| [C_marker_s0_m-1_E0_L40.npz](C/C_marker_s0_m-1_E0_L40.npz) | 开边界陈标记 | s0 | -1 | 40 | 9 | 450 |
| [C_marker_s0_m2.2_E0_L24.npz](C/C_marker_s0_m2.2_E0_L24.npz) | 开边界陈标记 | s0 | 2.2 | 24 | 29 | 1401 |
| [C_marker_s0_m2.2_E0_L32.npz](C/C_marker_s0_m2.2_E0_L32.npz) | 开边界陈标记 | s0 | 2.2 | 32 | 29 | 1401 |
| [C_marker_s0_m2.2_E0_L40.npz](C/C_marker_s0_m2.2_E0_L40.npz) | 开边界陈标记 | s0 | 2.2 | 40 | 29 | 1401 |
| [C_marker_sx_m2.2_E0_L24.npz](C/C_marker_sx_m2.2_E0_L24.npz) | 开边界陈标记 | sx | 2.2 | 24 | 12 | 551 |
| [C_marker_sx_m2.2_E0_L32.npz](C/C_marker_sx_m2.2_E0_L32.npz) | 开边界陈标记 | sx | 2.2 | 32 | 12 | 551 |
| [C_marker_sx_m2.2_E0_L40.npz](C/C_marker_sx_m2.2_E0_L40.npz) | 开边界陈标记 | sx | 2.2 | 40 | 12 | 551 |
| [C_marker_sy_m2.2_E0_L24.npz](C/C_marker_sy_m2.2_E0_L24.npz) | 开边界陈标记 | sy | 2.2 | 24 | 12 | 551 |
| [C_marker_sz_m2.2_E0_L24.npz](C/C_marker_sz_m2.2_E0_L24.npz) | 开边界陈标记 | sz | 2.2 | 24 | 29 | 1401 |
| [C_marker_sz_m2.2_E0_L32.npz](C/C_marker_sz_m2.2_E0_L32.npz) | 开边界陈标记 | sz | 2.2 | 32 | 29 | 1401 |
| [C_marker_sz_m2.2_E0_L40.npz](C/C_marker_sz_m2.2_E0_L40.npz) | 开边界陈标记 | sz | 2.2 | 40 | 29 | 1401 |
| [C_spec_s0_m2.2_E0_L32pbc.npz](C/C_spec_s0_m2.2_E0_L32pbc.npz) | 周期边界低能谱 | s0 | 2.2 | 32 | 25 | 2500 |
| [C_spec_s0_m2.2_E0_L48pbc.npz](C/C_spec_s0_m2.2_E0_L48pbc.npz) | 周期边界低能谱 | s0 | 2.2 | 48 | 25 | 2500 |
| [C_spec_s0_m2.2_E0_L64pbc.npz](C/C_spec_s0_m2.2_E0_L64pbc.npz) | 周期边界低能谱 | s0 | 2.2 | 64 | 25 | 2500 |
| [C_spec_sz_m2.2_E0_L32pbc.npz](C/C_spec_sz_m2.2_E0_L32pbc.npz) | 周期边界低能谱 | sz | 2.2 | 32 | 25 | 2500 |
| [C_spec_sz_m2.2_E0_L48pbc.npz](C/C_spec_sz_m2.2_E0_L48pbc.npz) | 周期边界低能谱 | sz | 2.2 | 48 | 25 | 2500 |
| [C_spec_sz_m2.2_E0_L64pbc.npz](C/C_spec_sz_m2.2_E0_L64pbc.npz) | 周期边界低能谱 | sz | 2.2 | 64 | 25 | 2500 |

[干净模型质量扫描](C/C_marker_clean_m1.9-3_E0_L24.npz)包含 $L=24$ 的 35 个质量值。[分析结果](C/C_analysis.json)包含标记、标度拟合、玻恩质量比较、谱及态密度统计。
