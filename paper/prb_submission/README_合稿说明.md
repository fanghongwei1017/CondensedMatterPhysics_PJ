# T04 合稿编译与数据说明

合稿入口是 `main_prb.tex`。使用 XeLaTeX、BibTeX 和 TeX Live 中的 REVTeX 4.2、ctex。正文与附录共用 `refs_t04.bib`。正式输出位于上一级的 `T04_PRB_矩阵无序_修订稿.pdf`。

## 编译

在本目录运行以下命令。更新参考文献后可执行同一组命令。

```powershell
xelatex -interaction=nonstopmode -halt-on-error main_prb.tex
bibtex main_prb
xelatex -interaction=nonstopmode -halt-on-error main_prb.tex
xelatex -interaction=nonstopmode -halt-on-error main_prb.tex
Copy-Item -LiteralPath main_prb.pdf -Destination ..\T04_PRB_矩阵无序_修订稿.pdf
```

## 正文和图表

| 论文内容 | 编辑入口 | 数据与绘图 |
|---|---|---|
| 引言、模型、洁净边缘态、对称性 | `AC_interfaces.tex` | 总览图用 `prb_calculations/overview.py` 联合电导、质量反转参考值及中心区陈标记 |
| 自洽玻恩近似、选支和单轨道能窗 | `A_born.tex`、`A_appendix.tex` | `prb_calculations/scba_maps.py`、`data/prb_local/scba_*` |
| 局域陈标记 | `C_marker_method.tex`、`C_marker_results.tex`、`C_marker_appendix.tex` | `prb_calculations/marker_scan.py` 和 `marker_figure.py`，四种通道按相同随机场比较 |
| 周期体谱和逆参与率 | `C_spectra_method.tex`、`C_spectra_results.tex` | `prb_calculations/spectra_torus.py` 和 `spectra_plot.py`，各尺寸和通道的能级、逆参与率及残差在 `data/prb_local/spectra_*.csv` |
| 输运、实验对应和结论 | `B_sec2_method.tex` 至 `B_sec6_exp_conclusion.tex`、`B_appendix.tex` | 输运和平台模拟见 `trackB/`、`from_scratch/`、`data/trackB/` 与 `figs/trackB/` |

表中数据、绘图路径相对于项目根目录。新绘的总览图、质量修正与展宽图、陈标记分布图和低能体谱图位于 `figs/prb_local/`。洁净标定、构型数、能窗选择及误差定义均随相关结果写入正文或附录。
