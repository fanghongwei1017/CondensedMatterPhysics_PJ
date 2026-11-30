# 论文矢量图件与原理图索引（`figs/trackB/`）

本目录存放中文 PRB 双栏论文（[`../../paper/T04_PRB_合稿主框架.pdf`](../../paper/T04_PRB_合稿主框架.pdf)）使用的全部 **16 幅出版级矢量图（`.pdf`）与高清预览图（`.png`）**，以及对应的 4 个可复现绘图脚本。全组统一采用电导记号 $G\ (e^2/h)$、$\langle G\rangle$、$G_{\mathrm{typ}}$ 与固定通道配色（$\sigma_0$ 蓝、`#1766a8`；$\sigma_z$ 橙、`#c46113`；$\sigma_x$ 绿、`#19815e`；$\sigma_y$ 紫、`#8452a3`）。

## 图件与论文章节映射表

| 论文图号 | 文件名 | 类型 | 物理内容简述 | 生成脚本 |
| :--- | :--- | :--- | :--- | :--- |
| 图 1 | `prb_fig1_merge_B.pdf` | 三线合并总览 | $m=2.2$ 下 $\sigma_0,\sigma_z,\sigma_x$ 全区间平均电导、玻恩反转线 $W_*$ 与陈标记槽位 | `build_prb_trackB_figures.py` |
| **图 2** | `prb_schem_edge_and_valley.pdf` | **物理机制原理图** | 两轨道手性晶格、Jackiw–Rebbi 质量畴壁锁死与 $(\pi,\pi)$ 谷引线动量匹配 | `build_prb_physics_schematics.py` |
| 图 3 | `prb_B_clean_and_leads.pdf` | 洁净基准与引线 | 洁净条带能谱、边缘态波函数 $|\psi(y)|^2$、$k_y=\pi$ 引线色散与全区间 $G(m)$ | `build_prb_extended_figures.py` |
| 图 4 | `B-device-schematic.pdf` | 器件流程示意图 | 两端开放散射几何、条带/圆柱横向边界切换与格林函数统计流程 | `B-device-schematic.py` |
| **图 5** | `prb_schem_feynman_and_matrix.pdf` | **物理机制原理图** | SCBA 彩虹图 vs. 交叉干涉图、对易符号律狄拉克锥、TAI-I/II 迁移率隙与 $D_A$ 钉扎 | `build_prb_physics_schematics.py` |
| 图 6 | `prb_B_main_weak.pdf` | 弱中无序主结果 | 四通道 $80\times 240$ 主电导、尺寸收敛与涨落双峰、$m=1.8$ 反向破缺及 $D_A$ 移窗 | `build_prb_trackB_figures.py` |
| 图 7 | `prb_B_scba_and_mixing.pdf` | 精细有效介质检验 | $x=M(2-\bar{m})$ 穿透深度标度、跨越 $W_\Gamma=4.854$ 的 TAI-II、$D_{A,B}$ 全谱扫描与 $D(\theta)$ | `build_prb_extended_figures.py` |
| 图 8 | `B-review-current.pdf` | 二维键电流成像 | $40\times 120$ 单构型开边条带手性边界电流束 vs. 周期圆柱体耗散对照 | `trackB/review_current.py` |
| 图 9 | `prb_B_wave_imaging.pdf` | 二维波束密度成像 | 左端口注入波强 $\log_{10} n_{\mathrm{inj}}(x,y)$ 在洁净平庸、TAI、A 类局域与 D 类逾渗四相成像 | `build_prb_extended_figures.py` |
| 图 10 | `prb_B_edge_topology.pdf` | 边缘拓扑统计 | 配对条带—圆柱系综曲线、左右双向注入边缘翻转、反射绕数 $\langle Q\rangle$ 与 $L=1920$ 标度 | `build_prb_trackB_figures.py` |
| **图 11** | `prb_schem_phases_and_classD.pdf` | **物理机制原理图** | $W\in[0,15]$ 多尺度相图全景、跨边水坑隧穿与 D 类负质量岛 Majorana–Shockley 逾渗 | `build_prb_physics_schematics.py` |
| 图 12 | `prb_B_strong_scaling.pdf` | 强无序分道标度 | $W=8.5$ 条带/圆柱尺寸标度、$6\le W\le 12$ 增长、$11\le W\le 15$ 局域反转与 $E_F$ 微调敏感性 | `build_prb_trackB_figures.py` |
| 图 13 | `prb_B_strong_mechanisms.pdf` | 强无序统计与破缺 | $\langle G\rangle$ vs. $G_{\mathrm{typ}}$ 重尾偏离、$\operatorname{Var}(\ln G)$ 反转、对称 $\sigma_z$ 链引线核验与 $-t_0\sigma_0$ 破缺 | `build_prb_extended_figures.py` |
| **图 14** | `prb_schem_metamaterials.pdf` | **超材料硬件蓝图** | 飞秒激光直写螺旋光子波导阵列与双节点运放 INIC 有源 QWZ 拓扑电路原胞接线 | `build_prb_physics_schematics.py` |
| 图 15 | `prb_B_exp_counterparts.pdf` | 超材料定量模拟 | 螺旋波导手性边缘光强、子晶格选择性准能窗平移与有源电路品质因数 $Q_{\mathrm{eff}}$ 门槛 | `build_prb_extended_figures.py` |
| 图 16 | `prb_B_app_benchmarks.pdf` | 附录文献基准对标 | $m=-1$ 转变峰 $W_c=6.01$、奇偶宽度 $k_y=\pi$ 量子化检验与 D 类 $p+\mathrm{i}p$ 超导热金属复现 | `build_prb_trackB_figures.py` |
