# 分阶段任务清单（Phased Task List）

**基线**：2026-12-26 审计完成。**执行规则**：AUTO 模式 = 先审计 → 小规模测试 → 再全量；全部重计算走 GPU（vcell env / 5090）；长时计算逐模块经用户明示启动；每个模块先跑 1–3 个基因/100–1,000 细胞的 smoke 子集，断言通过再全量。

**优先级**：P0 = 关键科学问题（必须）；P1 = 扩展与收尾（可延后）。计划按 Master Prompt §16 的 12 周模板，实际以真实计算为准。

---

## 第 1 周：Module 00 审计与复现收尾（Gate 0）【进行中 → 本会话已完成 80%】

| # | 任务 | 状态 | 位置 |
|---|---|---|---|
| 0.1 | 目录/数据/代码/环境/投稿状态全面审计 | ✅ 本会话完成 | nc_tailrisk/audit/ |
| 0.2 | 两份 MD5 实测 + 五 h5ad 元数据核实 | ✅ 完成 | audit_report.md §2 |
| 0.3 | 生成 analysis_plan.yaml + 依赖图 + 任务清单 | ✅ 完成 | nc_tailrisk/config/ + audit/ |
| 0.4 | 裁决 K01（49 vs 57）与 K02（1300 vs 1299） | ⏳ 待 | 复现 s71/s62 口径 |
| 0.5 | s61–s68 冒烟复现（小规模抽样断言） | ⏳ 待 | GPU smoke |
| 0.6 | github_repo 补推 s79–s95 + v1.1 表 | ⏳ 待用户 git 凭证确认 | K05 |
| 0.7 | 环境锁定（pip freeze + conda env export → nc_tailrisk/config/） | ⏳ 待 | K22 |
| 0.8 | 清理花括号空目录与 .aria2 残件 | ⏳ 待 | K19 |

## 第 1–3 周：Module 01 尾部风险评分【P0】

| # | 任务 | 对应旧资产 | 产出 |
|---|---|---|---|
| 1.1 | 五评分方法矩阵：max\|z\| / Top-K deviation / robust MV distance / control-calibrated latent distance / adverse-state score | s61（仅 max\|z\|） | scoring_method_comparison.tsv |
| 1.2 | Tail95/97.5/99 阈值 + 尾部频率 T / 超额风险 / 相对风险 / ES / 负担 B=T×ES | s62 | tailrisk_atlas.tsv |
| 1.3 | beta-binomial 95%CI + guide/重复层 bootstrap + 经验零分布（阴性伪扰动 1,000 次）+ BH-FDR | 无 | tailrisk_uncertainty.tsv |
| 1.4 | 对照校准交叉拟合 + 阈值敏感性 | 无 | control_calibration.tsv / threshold_sensitivity.tsv |
| 1.5 | QC 混杂：library size/检测基因数/线粒体比例/guide UMI/batch/doublet/周期/敲低效率；逐批次标准化稳健性（K08）；总响应/技术校正/周期条件化三轨 | report 01 自列缺口 | qc_confounding_report.md |
| 1.6 | 样本量匹配下采样 + 效力分析（MDE 表） | 无 | tailrisk_uncertainty.tsv 附录 |

**Gate 1 标准**：五方法矩阵齐；阴性伪扰动下 FDR 受控；对照阈值自洽。

## 第 2–4 周：Module 02 均值与尾部解耦【P0】

| # | 任务 | 对应旧资产 | 产出 |
|---|---|---|---|
| 2.1 | 六种均值维度平行比较（n_DEG/mean abs LFC/pseudobulk L2/mean pathway perturbation/latent centroid distance/mean adverse-state） | s62 仅 n_DEG | mean_tail_association.tsv |
| 2.2 | Spearman + 非线性关联 + 条件尾部残差 | 无 | 同上 |
| 2.3 | 均值匹配基因对（n_DEG×n_cells 双匹配 caliper 0.1SD）+ 敲低效率匹配 | 无 | matched_gene_pairs.tsv |
| 2.4 | 隐藏风险稳定性（bootstrap Jaccard、阈值扫描、判据敏感性）+ MDE | 无 | hidden_risk_stability.tsv |
| 2.5 | 隐藏风险最终清单（不强行保留 71；含 FDR/CI/MDE；低比例高强度/双峰/广泛异常三类分别标记） | hidden_risk_genes.csv | hidden_risk_genes.tsv + mean_tail_report.md |

**Gate 2**：匹配对与残差结论稳定；清单重出且与旧 71 的差异可解释。

## 第 3–7 周：Module 03 独立生物学验证 + Module 04 跨数据集复现【P0】

| # | 任务 | 对应旧资产 | 产出 |
|---|---|---|---|
| 3.1 | 不良状态七类（凋亡/DDR/纺锤体动粒/蛋白稳态/线粒体/增殖停滞/ISR）独立基因集验证 | s64 严重签名 | adverse_state_atlas.tsv |
| 3.2 | leave-one-pathway-family-out + 发现/验证基因集拆分（2:1, seed 42, 100 次）+ TF 活性（DoRothEA）+ FDR 富集（替换原始 p，K10） | s63/s64 | pathway_enrichment.tsv / independent_validation.tsv |
| 3.3 | SAC/核糖体发生/翻译关闭/MYC/周期程序的复核（FDR 后是否存活）+ 外部不良状态参考映射 + 可用独立蛋白表型 | s87 PPRC1 深度 | mechanism_report.md |
| 3.4 | RNA 异常 ≠ 功能损伤、死亡细胞未捕获的边界声明 | 手稿 Limitations | mechanism_report.md |
| 4.1 | 七数据集统一预处理文档 + 校验值补录（K21；Papalexi 映射质量报告） | s65/69/69b/70/79/82/85 | dataset_summary.tsv |
| 4.2 | 现象/基因/通路/状态四层复现表 + 共同可检测基因限定 | s83/s84 | replication_gene_level.tsv / replication_pathway_level.tsv |
| 4.3 | 效应量 meta-analysis（random-effects）+ I² + leave-one-dataset-out + 低效力标不可判定 | 无 | cross_dataset_effect_sizes.tsv / heterogeneity_report.md |

**Gate 3/4**：SAC 富集经 FDR 存活；四层复现表完整；异质性来源可解释。

## 第 2–6 周：Module 05 虚拟细胞公平评价【P0】

| # | 任务 | 对应旧资产 | 产出 |
|---|---|---|---|
| 5.1 | 任务 A–D 四象限实验矩阵（禁跨任务比较） | s67a/b、s68a/b、s72、s73 | model_comparison.tsv |
| 5.2 | 公平基线补齐：global mean / random embedding / 基础基因表达 / GO features / Ridge / MLP / kNN / GNN | 旧仅 global mean + kNN | 同上 |
| 5.3 | 5.1 仅基因先验 / 5.2 仅实测 LFC / 5.3 LFC+嵌入 vs LFC alone / 5.4 实测→预测签名替换（固定检索库/KNN/标签） | 部分已有 | input_information_audit.tsv / signature_substitution.tsv |
| 5.4 | 5.5 分布输出模型尾部计算（限定可用者）/ 5.6 嵌入阳性对照 / 5.7 学习曲线 / 5.8 预训练重叠与泄漏审计（K12：scGPT 语料是否含 Replogle 2022） | 无 | distribution_evaluation.tsv / embedding_positive_controls.tsv / negative_result_statistics.tsv |
| 5.5 | CellOT 缺口裁决：重实现 tail-weighted CellOT 或从手稿撤除（K04） | 手稿 Methods | virtual_cell_model_report.md |
| 5.6 | 等效性检验（最小有意义效应 Spearman 0.1 / ΔAUROC 0.03）；"P>0.05 != 无信息"报告 | 无 | negative_result_statistics.tsv |

**Gate 5**：四象限矩阵可复算；旧 AUROC 数字（K24）统一口径重出；泄漏审计有结论。

## 第 4–7 周：Module 06 实测图谱检索验证【P0】

| # | 任务 | 对应旧资产 | 产出 |
|---|---|---|---|
| 6.1 | Level 1 独立细胞拆分（标签与特征来自不同细胞） | 无 | retrieval_validation.tsv |
| 6.2 | Level 2 独立 guide（用 guide 分组而非基因）/ Level 3 独立批次或实验室 | 无 | cross_guide_prediction.tsv / cross_dataset_prediction.tsv |
| 6.3 | Level 4 跨细胞背景（K562→RPE1 衰减重测） | s80 p0_crossline | cross_dataset_prediction.tsv |
| 6.4 | 消融：GO / 检索 / 实测 LFC / 预训练嵌入 / 功能近邻 / 随机近邻 / 特征数与检索距离敏感性；近邻功能一致性与误差-距离关系 | 部分 | ablation_results.tsv |
| 6.5 | 预测不确定性与适用域 + 校准（目标标签不入检索库；场景 B/C 边界） | 无 | prediction_uncertainty.tsv + retrieval_report.md |

**Gate 6**：四层验证 + 校准曲线；kNN vs GNN 的增量在公平条件下可复算。

## 第 5–8 周：Module 07 Guide 层面风险【P0】

| # | 任务 | 对应旧资产 | 产出 |
|---|---|---|---|
| 7.1 | guide_manifest（K562 2,273 guide；多 guide 基因子集可行域统计） | h5ad obs（已核） | guide_manifest.tsv |
| 7.2 | guide 层均值/尾部率/强度 + 同基因不同 guide 比较 + guide-level variance 分解 | 无 | guide_tailrisk.tsv / within_gene_guide_comparison.tsv |
| 7.3 | 协变量控制（敲低效率/细胞数/批次/guide UMI）+ 与现有潜在脱靶负担证据的关联 | 无 | guide_risk_association.tsv |
| 7.4 | on-target/potential off-target/technical 三源归因边界；无法恢复时降级 gene-level functional reference | Master Prompt §11 | guide_level_report.md |

**Gate 7**：guide 证据或明确限制（两者必须居其一）。

## 第 7–10 周：Module 08 独立增量价值【P0】

| # | 任务 | 对应旧资产 | 产出 |
|---|---|---|---|
| 8.1 | M1–M4 模型阶梯（序列 → +均值 → +尾部 → +全部），统一划分/复杂度/流程；主要比较 M4 vs M2 | s81 panel15 | incremental_value.tsv |
| 8.2 | 独立公共表型标签接入（DepMap Chronos fitness/增殖/凋亡；独立蛋白表型；已发表功能脱靶证据）；严格区分基因功能后果/guide 功能后果/真实脱靶后果 | 无 | external_validation_manifest.tsv |
| 8.3 | ΔAUROC/ΔAUPRC 配对 bootstrap、precision/recall@K、NRI 风险重分类、校准 | 无 | risk_reclassification.tsv |
| 8.4 | 无实际 sgRNA 安全性标签时的主张降级声明 | 手稿 Limitations | external_validation_report.md |

**Gate 8**：ΔAUROC 95%CI 下限 >0（或如实阴性）。

## 第 9–10 周：Module 09 证据分级风险报告【P1】

| # | 任务 | 对应旧资产 | 产出 |
|---|---|---|---|
| 9.1 | E1–E4/E0 五级证据体系（复用 warning report + 新增列：序列/均值/尾部率/强度/不良状态/CI/背景/方式/来源/适用边界） | s74/s75（L1–L4） | risk_atlas.tsv + risk_report_schema.json |
| 9.2 | 示例风险报告（VEGFA site3/BCL11A/PPRC1 等 3–5 份）+ E0 != 安全声明 + 多潜在位点联合效应限制 | 无 | example_risk_reports/ |
| 9.3 | 证据分级汇总 | 无 | evidence_grading_report.md |

**Gate 9**：schema 可机器校验；示例报告含全部边界声明。

## 第 10–12 周：图件、论文重构与收尾【P1】

| # | 任务 | 产出 |
|---|---|---|
| F1 | 8 主图重组重绘（Fig1 框架校准 / Fig2 解耦图谱 / Fig3 生物学 / Fig4 跨数据集 / Fig5 模型比较 / Fig6 检索验证 / Fig7 guide 异质性 / Fig8 增量价值+分级），全部 PDF/SVG + 300dpi PNG + 逐 panel source data + 统计单位/CI/检验方法 | figures/main+supplementary+source_data |
| F2 | 手稿重构：Abstract/Introduction/Results/Discussion/Methods/Data-Code availability/References/Figure legends/Supplementary；主线=平均响应掩盖尾部→独立功能支持→背景依赖→模型适用边界→实测图谱推断→功能风险增量价值；暂定标题按实际结果调整 | manuscript/ |
| F3 | 文献查新与全量核验（22 条 + 新增全部 DOI/PMID 实时 WebSearch 核实） | manuscript/references |
| F4 | 十份交付报告（01_project_audit … 10_nc_submission_readiness）+ 环境锁定 + workflow 运行说明 + 数据代码可用性声明 | reports/ |
| F5 | 内部审稿（academic-paper-reviewer 模拟 NC 审稿人）+ 修订 | reports/ |

---

## 资源与风险备注

- **GPU**：5090 现役；数据盘 18GB 空闲（K23）——Module 04 gwps 重算（s85）与 Module 05 若需 Lingshu 微调前先评估磁盘。
- **长时计算**：s85（gwps 1.99M 细胞）、Module 05 全量训练、Module 01 全量伪扰动（1,000×1,300）属长时任务，逐项经用户明示启动。
- **已锁定的不可逾越线**：不预设模型必然阴性或基线必然阳性；弱预测 ≠ 统计学阴性；阴性结果保留；原始数据只读。
