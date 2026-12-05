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

B 线独立版的编译入口为同目录的 `trackB_standalone.tex`。按相同顺序使用作业名 `trackB_standalone` 运行 XeLaTeX 和 BibTeX。B 线目录保留了此前交付的 16 页 PDF 和配套读图说明；从当前入口重编得到采用修订后共享章节的 12 页版本。20 页合稿框架保存在归档目录。

[归档合稿](../archive/T04_PRB_合稿主框架.pdf) · [B 线独立交付稿](../trackB/TrackB_PRB_独立交付版.pdf) · [B 线读图说明](../trackB/读图与应用.md) · [现行仓库复算说明](../修订稿复现说明.md)

## 正文和图表

| 论文内容 | 编辑入口 | 数据与绘图 |
|---|---|---|
| 引言、模型、洁净边缘态、对称性 | `AC_interfaces.tex` | 总览图用 `src/bulk/overview.py` 联合 B 线 $80\times240$ 电导、SCBA 质量反转参考值及 C 线 $L=40$ 50 样本中心区陈标记 |
| 自洽玻恩近似、选支和弱无序坍缩 | `A_born.tex`、`A_appendix.tex` | `src/bulk/scba_maps.py`、`data/bulk/scba_*` 及 C 线 `figs/C/marker_born_mass.pdf` |
| 局域陈标记与文献基准 | `C_marker_method.tex`、`C_marker_results.tex`、`C_marker_appendix.tex` | `trackC/analyze.py` 与 `figs/C/marker_{vs_W,maps,benchmark}.py`，数据在 `data/C/C_marker_*.npz`（每点 50--100 构型，种子 `[3, kind, round(4*W), sample, L]`） |
| 周期体谱、能级统计与零能态密度 | `C_spectra_method.tex`、`C_spectra_results.tex` | `trackC/analyze.py` 与 `figs/C/{spectral_strong,dos_zero_energy}.py`，数据在 `data/C/C_spectra_*.npz`（$L=32,48,64$，每点 100 构型） |
| 输运、实验对应和结论 | `B_sec2_method.tex` 至 `B_sec6_exp_conclusion.tex`、`B_appendix.tex` | 输运和平台模拟见 `src/trackB/`、`examples/`、`data/trackB/` 与 `figs/trackB/` |

表中数据、绘图路径相对于项目根目录。合稿插图位于 `figs/bulk/`（总览图、SCBA 诊断图）、`figs/C/`（局域陈标记、弱无序坍缩、文献基准、周期体谱与零能态密度共 6 幅）及 `figs/trackB/`（输运与实验对应图）。洁净标定、构型数、能窗选择及误差定义均随相关结果写入正文或附录。
