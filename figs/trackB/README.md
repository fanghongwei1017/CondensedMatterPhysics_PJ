# 修订稿图件索引

下列图号对应[16 页修订稿](../../paper/T04_PRB_矩阵无序_修订稿.pdf)。输运、波场、机制示意和实验模拟图位于本目录。总览、有效介质、局域陈标记和低能谱四幅图位于 [figs/prb_local](../prb_local/)。

| 图 | 图件 | 图中比较 |
| --- | --- | --- |
| 1 | [无序、条带电导与体拓扑](../prb_local/overview.pdf) | 同一无序轴上的条带平均电导、方片中心陈标记和实支质量反转参考线 |
| 2 | [输运几何](B-device-schematic.pdf) | 带半无限引线的开边条带与横向周期圆柱 |
| 3 | [边缘态与接触示意](prb_schem_edge_and_valley.pdf) | 质量畴壁的束缚态、两侧边界的传播方向及引线谷动量 |
| 4 | [洁净条带及引线](prb_B_clean_and_leads.pdf) | 条带能带、边缘态横向分布、引线色散及接触透射 |
| 5 | [SCBA 有效质量与散射率](../prb_local/scba_diagnostics.pdf) | 对角与非对角无序的质量修正、反转参考线及能量分辨展宽 |
| 6 | [无序与平台](prb_B_main_weak.pdf) | 四种纯通道、样品宽度、拓扑侧起点及单轨道无序 |
| 7 | [玻恩近似与能隙示意](prb_schem_feynman_and_matrix.pdf) | 近似保留的散射图、Pauli 矩阵代数、谱隙和迁移率隙 |
| 8 | [展宽、能窗与轨道混合](prb_B_scba_and_mixing.pdf) | 有限宽输运、对角有效介质展宽、单轨道和混合轨道的响应 |
| 9 | [局域陈标记分布](../prb_local/marker_maps.pdf) | 洁净与两个标量无序强度下的空间分布和中心取样区域 |
| 10 | [纵向键流](B-review-current.pdf) | 同一随机质量构型的条带与圆柱，采用同一色标 |
| 11 | [边缘输运与散射拓扑](prb_B_edge_topology.pdf) | 开边与周期电导、注入方向、反射绕数及固定宽度的长度依赖 |
| 12 | [左引线注入态密度](prb_B_wave_imaging.pdf) | 洁净样品、平台及两种强无序通道的单构型波场 |
| 13 | [强无序输运](prb_B_strong_scaling.pdf) | 典型电导的边界条件、尺寸、无序强度及能量依赖 |
| 14 | [电导统计与对称性对照](prb_B_strong_mechanisms.pdf) | 算术及几何平均、对数方差、对称电极和标量跃迁的影响 |
| 15 | [低能体谱与逆参与率](../prb_local/spectra_torus.pdf) | 双周期样品零能附近的态密度、尺寸依赖及构型误差 |
| 16 | [波导与电路模型](prb_B_exp_counterparts.pdf) | 波导边缘权重、准能量投影诊断和均匀损耗对电路模型透射的影响 |
| 17 | [输运数值检验](prb_B_app_benchmarks.pdf) | 文献基准、圆柱奇偶宽度和 D 类模型的尺寸趋势 |

### 重绘

在仓库根目录激活 [trackB/environment.yml](../../trackB/environment.yml) 定义的环境后，运行 `python rebuild_figures.py`。所用输运和平台模拟数据见 [data/trackB](../../data/trackB/)，有效介质、陈标记和体谱数据见 [data/prb_local](../../data/prb_local/)。

旧图 `prb_fig1_merge_B`、`prb_schem_phases_and_classD` 和 `prb_schem_metamaterials` 供查阅[早期合稿](../../paper/T04_PRB_合稿主框架.pdf)。
