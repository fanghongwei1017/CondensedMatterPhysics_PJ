# 给 A、B 的同步说明（C 线，2026-12-03）

下面四点需要两位知道；前三点涉及共享文件，按规则走带 `shared` 标签的 PR，等三人批准。补丁在 `trackC/handover/shared_changes.patch`。

1. **种子多了一项。** C 线在约定的四项 `[线编号, 无序类型, W 序号, 样本序号]` 之后追加第五项 `L`（样本边长）；“$W$ 序号”取 `round(4W)`。原因：只有四项时，不同尺寸的样本共用同一段随机数的开头，做尺寸比较不够干净。A、B 的种子不受影响，是否追加自己的条目各线自定，如实写进数据文件即可。
2. **CI 多装一个包。** `requirements-ci.txt` 加一行 `scipy`，C 线的测试要用。
3. **陈标记的符号定标已填进 `CONVENTIONS.md` 第 8 节**：$m=+1$ 时为 $-1$，$m=-1$ 时为 $+1$。所以 $m=2.2$ 的 TAI 平台上 $\bar c\to-1$。合并图里要和电导平台画在一起时，用 $-\bar c$ 或 $|\bar c|$。
4. **两个待定事项有了结论**：论文中英文都需要；课程允许使用 AI，论文里要声明。`AI_USAGE.md` 相应更新，C 线的代码由 AI 编写，已登记。

## 想核对三条线的哈密顿量是否一致

`trackC/reference/H_ref_L4_open.npy` 和 `H_ref_L4_pbc.npy` 是约定第 8 节最后一项要用的 $4\times4$ 参考矩阵：

- $m=2.2$，$\sigma_z$ 无序，$W=3$
- `V = numpy.random.default_rng(12345).uniform(-1.5, 1.5, 16)`，格点顺序 $i=4x+y$（这里故意不用各线自己的种子）
- 行列指标 $2i+\alpha$，$H_{\mathbf r+\hat x,\mathbf r}=T_x$

用自己的代码生成同一个矩阵，和 `numpy.load` 读出的逐元素比较即可。

## C 线数据

- 正式数据 12 月 4 日进 `data/C/`。
- 文件名：`C_marker_<无序>_m<m>_E0_L<L>.npz`（开边界的局域陈标记），`C_spec_<无序>_m2.2_E0_L<L>pbc.npz`（周期边界下 $E_F$ 附近的能级与逆参与率）。
- 读取：`from tc import collecting; params, arr = collecting.load(path)`（先把 `trackC/` 加进 `sys.path`），或直接 `numpy.load`，其中 `params` 是 JSON 字符串。
- 合并图最常用的量：`arr["W"]` 和 `arr["cbar"]`（形状为 $W$ 点数 × 样本数，未完成的样本是 NaN）。
