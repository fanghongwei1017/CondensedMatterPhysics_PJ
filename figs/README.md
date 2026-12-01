# 合稿图件索引

图号对应[合稿修订稿](../paper/T04_PRB_矩阵无序_修订稿.pdf)。其中 13 幅输运、机制与实验对应图位于 [trackB](trackB/)，总览、SCBA、局域陈标记与体谱四幅图位于 [bulk](bulk/)。[Track A 分稿图](trackA/)另存有效质量曲线和两个参数平面的理论边界。

| 图 | 图件 | 图中比较 |
| --- | --- | --- |
| 1 | [无序、条带电导与体拓扑](bulk/overview.pdf) | 同一无序轴上的条带平均电导、方片中心陈标记和实支质量反转参考线 |
| 2 | [输运几何](trackB/B-device-schematic.pdf) | 带半无限引线的开边条带与横向周期圆柱 |
| 3 | [边缘态与接触示意](trackB/prb_schem_edge_and_valley.pdf) | 质量畴壁的束缚态、两侧边界的传播方向及引线谷动量 |
| 4 | [洁净条带及引线](trackB/prb_B_clean_and_leads.pdf) | 条带能带、边缘态横向分布、引线色散及接触透射 |
| 5 | [SCBA 有效质量与散射率](bulk/scba_diagnostics.pdf) | 对角与非对角无序的质量修正、反转参考线及能量分辨展宽 |
| 6 | [无序与平台](trackB/prb_B_main_weak.pdf) | 四种纯通道、样品宽度、拓扑侧起点及单轨道无序 |
| 7 | [玻恩近似与能隙示意](trackB/prb_schem_feynman_and_matrix.pdf) | 近似保留的散射图、Pauli 矩阵代数、谱隙和迁移率隙 |
| 8 | [展宽、能窗与轨道混合](trackB/prb_B_scba_and_mixing.pdf) | 有限宽输运、对角有效介质展宽、单轨道和混合轨道的响应 |
| 9 | [局域陈标记分布](bulk/marker_maps.pdf) | 洁净与两个标量无序强度下的空间分布和中心取样区域 |
| 10 | [纵向键流](trackB/B-review-current.pdf) | 同一随机质量构型的条带与圆柱，采用同一色标 |
| 11 | [边缘输运与散射拓扑](trackB/prb_B_edge_topology.pdf) | 开边与周期电导、注入方向、反射绕数及固定宽度的长度依赖 |
| 12 | [左引线注入态密度](trackB/prb_B_wave_imaging.pdf) | 洁净样品、平台及两种强无序通道的单构型波场 |
| 13 | [强无序输运](trackB/prb_B_strong_scaling.pdf) | 典型电导的边界条件、尺寸、无序强度及能量依赖 |
| 14 | [电导统计与对称性对照](trackB/prb_B_strong_mechanisms.pdf) | 算术及几何平均、对数方差、对称电极和标量跃迁的影响 |
| 15 | [低能体谱与逆参与率](bulk/spectra_torus.pdf) | 双周期样品零能附近的态密度、尺寸依赖及构型误差 |
| 16 | [波导与电路模型](trackB/prb_B_exp_counterparts.pdf) | 波导边缘权重、准能量投影诊断和均匀损耗对电路模型透射的影响 |
| 17 | [输运数值检验](trackB/prb_B_app_benchmarks.pdf) | 文献基准、圆柱奇偶宽度和 D 类模型的尺寸趋势 |

## 重绘与数据

在仓库根目录运行 `python scripts/rebuild_figures.py` 会按当前合稿重绘这 17 幅图。数值输入见 [B 线输运和模型数据](../data/trackB/README.md)以及[合稿补充计算数据](../data/bulk/)。[统一绘图入口](../scripts/rebuild_figures.py)列出各图使用的函数。[七个教学算例](../examples/README.md)介绍从洁净能带到无序输运的计算步骤。

早期合稿使用的 `prb_fig1_merge_B`、`prb_schem_phases_and_classD` 和 `prb_schem_metamaterials` 保存在 [trackB](trackB/)。对应稿件见[早期合稿](../paper/archive/T04_PRB_合稿主框架.pdf)。
