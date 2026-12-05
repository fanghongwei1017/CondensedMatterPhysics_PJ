# C 线 AI 使用记录

- [x] 按 2026-12-03 C 线交接记录，课程允许使用 AI，论文中需要声明。
- [x] 已在合稿正文结论后加入“人工智能工具使用声明”节（终稿前由 A、B、C 核对定稿文字）。

各组员按实际使用情况登记，交稿时据此撰写声明。每个人应能解释自己负责的每一步，并对结果的正确性负责。

| 日期 | 使用方 | 工具 | 工作内容 | 涉及文件 |
| --- | --- | --- | --- | --- |
| 2026-12-03 | C | Claude | 按云端交接记录，编写计算代码、测试、运行与汇总脚本、作图脚本及交接文档，在云端完成小规模试算（$L\leq 32$，每点 10–20 个样本），供流程验证和逐样本验收。 | `trackC/`、`figs/C/*.py` |
| 2026-12-04 | C 线本地执行 | Codex | 检查交接包与本地环境，运行测试及 quick 预演，核对主仓现有代码与随机种子约定，准备 C 线代码及共享变更。 | `trackC/tests/`、`trackC/run_all.py`、`trackC/verify_quick.py`、`CONVENTIONS.md`、`requirements-ci.txt`、本记录 |
| 2026-12-05 | B / 合稿 | Antigravity | 绘制 PRB 风格图 1 全文物理总览矢量示意图（TikZ 方案 C），审阅 Track A 合并提交与 Track C PR，补充双语摘要、一阶相界显式表达、AI 使用声明及文献/图号核对。 | `paper/prb_submission/physical_picture.tex`、`main_prb.tex`、`A_born.tex`、`B_sec6_exp_conclusion.tex`、`refs_t04.bib`、`docs/TrackA核查.md`、本记录 |
| 2026-12-05 | C | Claude | 按正式结果包记录，合并、核验两台本地机器的无序数据，编写统计分析脚本，生成六幅定稿图及图注和结果摘要。云端另完成干净模型的质量扫描。 | `trackC/`、`figs/C/`、`data/C/` |
| 2026-12-05 | C 线本地执行 | Codex | 从断点完成并验收第一轮；接收合并后的正式包，核对首轮样本、试算、测试和图件，登记数据并向 A、B 发送对表数字。 | `data/MANIFEST.md`、`data/C/`、`figs/C/`、`trackC/` |
| 2026-12-05 | B / 合稿 | Antigravity | 协助执行 C 线第二轮本地并行计算并验收（75 项单元测试与 7 项试算比对通过）；审阅合并 PR #6；将 C 线 50 样本陈标记与 100 样本周期体谱数据及 6 幅正式图接入主稿与图 2，更新参考文献与复现文档并核验成稿排版。 | `src/bulk/overview.py`、`figs/bulk/overview.pdf`、`paper/prb_submission/`、`paper/T04_PRB_矩阵无序_修订稿.pdf`、`paper/修订稿复现说明.md`、本记录 |
| 2026-12-05 | 合稿终稿（登记人待组员确认） | Claude（Sonnet 5.5） | 按《收尾交付与审校说明》对合稿做终稿审校：重放 C 线单元测试与试算比对并重跑统计脚本，从 B 线原始数据复算正文数字（未发现需改动的数值）；收紧正文中超出数据的措辞（中英摘要、第 III A、IV A、V C 节、结论、附录 C、图 1 文字），并按 Mildenberger 2006/2007、Slevin 2009 原文重写态密度与临界指数的相关表述；经 Crossref 补全 10 条参考文献 DOI、新增 Mildenberger2006，并在引言补引 8 条已核对的奠基文献；重新编译（XeLaTeX + BibTeX）并逐页检查 PDF。未改动 `data/C/`、`data/trackB/` 冻结数据；未填写作者姓名、单位或学号；未代写 Track A 的使用记录。改动处需组员复核，据此方可确认声明中“均由 T04 小组成员独立审查核实”。 | `paper/prb_submission/` 下 `main_prb.tex`、`AC_interfaces.tex`、`A_born.tex`、`B_sec2_method.tex`、`B_sec3_weak.tex`、`B_sec6_exp_conclusion.tex`、`C_marker_results.tex`、`C_marker_appendix.tex`、`C_spectra_results.tex`、`physical_picture.tex`、`refs_t04.bib`、终稿 PDF、本记录 |
