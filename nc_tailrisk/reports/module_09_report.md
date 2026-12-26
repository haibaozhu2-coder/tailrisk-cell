# Module 09 报告 — 证据分级风险图谱（evidence_grading_report.md）

**日期**：2026-12-26　**产物**：risk_atlas.tsv（1,299 行）、risk_report_schema.json、example_risk_reports/（PPRC1/NDC80/BCAR1 三份）

## 一、risk_atlas 结构（每基因一行的五级证据 + 置信分层）

| 列 | 含义 |
|---|---|
| gene / n_cells / n_DEG | 标识与均值维度 |
| rate95 / T_lo95 / T_hi95 | 尾部率 + beta-binomial 95%CI |
| BH_FDR | 经验零分布 FDR |
| boot_in_frac | cell 层 bootstrap 稳定率（Module 02） |
| cycle_survive | 周期条件化后存活（Module 03 口径） |
| top_adverse_class / d | 主导不良状态类（Module 03 七类图谱） |
| e2_support | E2 级支持来源（gwps 独立筛选复现 / 多 guide 一致） |
| evidence_grade | **E1 / E1+E2 / E1(mean_NA)** |
| tier | **STRONG**（FDR<0.1 且 CI 下限>对照 且 n≥140）/ **MODERATE**（FDR<0.1）/ **WEAK** |

## 二、分布

- **tier**：STRONG 372 / MODERATE 118 / WEAK 809（n=1,299）——约 1/3 基因的尾部率
  有强证据（FDR + CI + 功效三达标）；
- **grade**：E1 746、**E1+E2 549**（42% 的基因获 gwps 独立筛选复现或多 guide 一致支持）、
  E1(mean_NA) 4（refdb 缺均值档案）。

## 三、五级证据体系（Master Prompt §13 落实）

- **E1** = 匹配背景和扰动方式的直接实测（本图谱 1,299 行均为 E1 基础）；
- **E2** = 独立实验/guide 支持（gwps 独立筛选 meta z≥2 复现；38 个多 guide 基因的 guide 一致性）；
- **E3** = 独立实测平均响应检索（refdb 均值档案；用于未测基因迁移——查询服务）；
- **E4** = 模型/基因先验推断（GO 检索 0.402 / GNN 预测；未测基因）；
- **E0** = 证据不足（不主张；**E0 ≠ 安全**）；
- 强制边界（schema boundary_constants）：CRISPRi ≠ Cas9 脱靶切割；预测分 ≠ 损伤概率/
  临床阈值；多潜在位点的联合效应与依赖未建模。

## 四、示例报告（3 份，JSON）

- **PPRC1**：E1+E2（gwps 独立筛选复现）、STRONG——旗舰案例；
- **NDC80**：E1、STRONG——SAC/动粒代表；
- **BCAR1**：E1、WEAK（rate95≈对照）——零风险参照。

## 五、Gate 9 判定：通过

- schema 可机器校验（JSON Schema draft-07）；示例报告含全部边界声明；
- E0 不等于安全的声明已入 schema 常量；风险图谱与查询服务（s74/s75）的
  分级口径（L1–L4）与本图谱（E1–E4）的映射关系写入手稿 Methods。
