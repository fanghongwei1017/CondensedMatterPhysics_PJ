# 逐样本原始输运数据集与汇总表（`data/trackB/`）

本目录完整归档论文全部数值实验的 **92 个逐样本 `.npz` 压缩数组**与 **25 个 `.csv` / `.json` 统计汇总及校准文件**（总计约 2.24 MB），支持在不重新运行大规模蒙特卡洛扫描的情况下毫秒级复现论文所有图表与统计检验。

## 1. 逐样本 `.npz` 文件结构与命名约定

典型文件名格式：`B_<suite>_g_<kind>_m<mass>_E<energy>_M<width>_L<length>_<bc>.npz`
- `<suite>`：`main`（主无序扫描）、`cylinder`（周期圆柱对照）、`size` / `bulk_size`（固定长宽比尺寸标度）、`strong_tail`（$11\le W\le 15$ 超强无序尾端）、`energy`（费米能微调敏感性）、`topological_side`（$m=1.8$ 反向破缺）、`orbital`（单轨道无序）、`reference` / `wang`（外部文献基准）。
- 内部字段：
  - `g`：每个无序样本的无量纲电导 $G/(e^2/h)$ 数组；
  - `log_g`：逐样本对数电导 $\ln[G/(e^2/h)]$；
  - `w`（或固定参数）：对应的无序全宽 $W$ 网格；
  - `metadata`：JSON 字符串，记录随机种子、样本数、引线参数、展宽虚部 $\eta$ 及 `trackB/strip_transport.py` 源码字节 SHA256 哈希。

## 2. 关键 `.csv` 与 `.json` 汇总索引

| 文件名 | 内容说明 |
| :--- | :--- |
| `B_summary.csv` / `B_scan_additions.csv` | 主扫描、尺寸收敛与局部加密网格的算术平均、标准差、标准误、中位数与典型电导汇总 |
| `B_paired_boundaries.csv` | 同一随机势场下开边条带与横向周期圆柱的成对电导统计 |
| `B_Kwant_check.csv` / `B_added_Kwant_check.csv` / `B_review_cylinder_kwant.csv` | 自编按列 RGF 与独立 `Kwant` 散射矩阵求解器的逐样本机器精度核对表 |
| `B_eta_check.csv` / `B_bulk_eta_check.csv` | 引线与样品无穷小正则化虚部 $\eta_\ell, \eta_s$ 收敛性测试 |
| `B_review_scba_transport.csv` / `B_review_scba_rate.csv` | 反转侧穿透深度标度 $x=M(2-\bar{m})$ 重排数据与零能 SCBA 散射率开启曲线（$W_\Gamma=4.854$） |
| `B_generalized_born.json` | 单轨道 $D_{A,B}$ 全能谱扫描、连续混合角 $D(\theta)$ 扫描及显式晶格 PHS 破缺（$-t_0\sigma_0$）数据 |
| `B_topology_proof.json` / `B_journal_winding_*.csv` | 磁通扭转圆柱反射矩阵绕数 $Q$、扭角网格收敛性、Bootstrap 半高点区间及 $L=40\to 1920$ 超长条带数据 |
| `B_review_strong_*.csv` / `B_review_contacts_summary.csv` | 强无序圆柱矩偏离、对数方差流向、加权 $\ln M$ 线性拟合及严格粒子–空穴对称 $\sigma_z$ 链电极对照 |
| `B_photonic_counterpart.json` | 飞秒激光直写螺旋光子波导傍轴 Floquet 模拟、子晶格准能移窗与双节点有源拓扑电路品质因数 $Q_{\mathrm{eff}}$ 扫描 |
