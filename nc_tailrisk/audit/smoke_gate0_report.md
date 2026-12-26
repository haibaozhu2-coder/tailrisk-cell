# Gate 0 冒烟复现报告（2026-12-26）

**执行环境**：GPU westE port 43253，conda env vcell（Python 3.10.22 / anndata 0.11.4 / numpy 2.2.6 / scipy 1.15.3 / pandas 2.3.3）。
**方法**：不改动 s61–s71 源码逻辑，仅替换硬编码 Windows 路径并注入隔离输出目录（smoke_out/），与已发布 results/ 逐行精确 diff。脚本：`nc_tailrisk/tests/smoke_gate0.py`、`smoke_s61.py`、`smoke_s71.py`；产物快照在 `nc_tailrisk/results/module_00/smoke_*.csv`。

## 一、复现结果总表

| 环节 | 方式 | 结果 |
|---|---|---|
| s61 评分（阶段 A） | 全对照细胞重算阈值 + 2,000 抽样细胞比对 npz | ✅ **逐位一致**（P/maxz/ndam/sev max\|diff\| = 0.0；阈值 9.434/14.125 精确重现） |
| s62 尾部刻画+隐藏风险（阶段 B/C） | 全量重跑 + diff | ✅ tail_table.csv（1,300 行）、hidden_risk_genes.csv（71）**逐行精确一致**；对照超阈率 5.00%/1.00%、剂量-反应 Spearman −0.204（n=1,160）复现 |
| s63 富集+图谱+剂量反应（阶段 D） | 全量重跑 + diff | ✅ tail_atlas.csv、enrichment_hidden.csv、dose_response.csv、report_data.json **逐行精确一致**；HALLMARK_MITOTIC_SPINDLE p=4.22e-06 OR=8.6 复现 |
| s64 严重状态签名（H2） | 全量重跑 + diff | ✅ 内容一致；61 行中 2 行为并列 \|d\| 的排序置换（见 K27，数值完全相同）；严重细胞 11,812（3.81%）复现 |
| s71 周期校正 | 全量重跑 + diff | ✅ hidden_risk_after_cycle_adjust.csv（57）**逐行精确一致**；调整阈值 3.128/7.226、调整签名 r=0.842 复现 |
| s65/s67/s68 | 推迟到 Module 04/05/06 正式复验（计划内） | ⏳ |

## 二、数字冲突裁决（K01/K02/K28）

1. **K01（49 vs 57）RESOLVED**：s71 自身打印"周期调整后隐藏风险基因 **57**；与原始 71 清单重叠 **49**（幸存率 69%）"——两个数字是两个口径，不存在矛盾。手稿只写了幸存率（"49 of 71 (69%) remain"），应补写调整后新清单为 57 个（49 幸存 + 8 新晋）。
2. **K02（1,300 vs 1,299）RESOLVED**：tail_table 第 882 行 = **non-targeting 对照行**（10,691 细胞，rate95=0.05，n_DEG=0）。s62 只跳过字面 "ctrl"，而 h5ad 对照标签是 "non-targeting"。真正扰动条件 = **1,299**。手稿"Of 1,300 perturbations with ≥100 cells"应改为 1,299；富集背景同理（p 值需以 1,299 重算，Module 03 执行）。
3. **K28（230 vs 305）NEW**：npz P 矩阵形状 (310,385 × **305**)，path_names=305（49 Hallmark + 256 KEGG-medicus，≥10 数据基因过滤后）。手稿 Methods "230 Hallmark/KEGG modules" 与报告 01"230 集合"均为误记，应改为 305（49+256）。

## 三、环境级发现

- 平台差异仅一处：s64 输出中并列 |d| 值的行序在 Windows/Linux 间可能互换（K27）——建议 s64 排序加 pathway 名二级键，保证跨平台字节级确定。
- GPU tailrisk_src 缺 s71（已从本地补传）；其余依赖（GMT、refdb、signatures.npz、category_analysis.csv）齐备。
- 环境锁定已落盘：`nc_tailrisk/config/env_gpu_vcell_pip_freeze.txt`（99 行）、`env_local_win_pip_freeze.txt`（293 行）。

## 四、判定

**Gate 0 通过（全部收尾项完成）**。核心链路（评分→尾部→隐藏风险→富集→签名→周期校正）在 GPU 现环境**精确复现**已发布结果；三处手稿数字（49/57、1,300/1,299、230/305）已裁决，修订待 Module 09 定稿时写入。s65/s67/s68 的复验纳入 Module 04/05/06 正式实验（其旧数字仅为待复核参考值）。
