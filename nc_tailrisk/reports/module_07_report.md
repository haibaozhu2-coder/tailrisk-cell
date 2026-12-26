# Module 07 报告 — Guide 层面风险（guide_level_report.md）

**日期**：2026-12-26　**数据**：K562 essential（唯一有 guide_id 的主数据集；2,273 guide）
**产物**：guide_manifest.tsv、guide_tailrisk.tsv、within_gene_guide_comparison.tsv、guide_risk_association.tsv

## 一、Guide 清单

- 总 guide 2,273（扰动基因 2,057 + 对照 97）；guide 层尾部表 1,321 行（≥100 细胞）；
- **多 guide 基因（≥2 条且各 ≥100 细胞）仅 38 个**——中位 1 guide/基因的设计使
  guide 层分析受限于此可行域（如实报告）。

## 二、同基因 guide 比较（核心结果）

- **组间均方 0.0034 vs 组内（guide 间）均方 0.0045 → ICC(1,k) = 0.000**：
  同基因不同 guide 的尾部率差异与基因间差异**同等量级**——guide 身份携带与基因身份
  相当的尾部风险信息（38 个多 guide 基因内）。
- 与 Module 06 L2（独立 guide 不迁移 r=−0.026）互证：**guide 层异质性是真实的、
  在基因层平均中被抹平的信息维度**。

## 三、Guide 层风险关联

| 协变量 | Spearman × rate95 | n |
|---|---|---|
| 敲低深度（自基因表达差） | **−0.166**（与基因层剂量-反应 −0.204 同方向） | 1,320 |
| n_cells | +0.296（大 guide 尾部率偏高——测序深度/功效混杂，如实标注） | 1,320 |
| 敲低深度 × 尾强 | −0.078 | 1,320 |

## 四、边界与归因（Master Prompt §11 强制项）

- **不得将 guide 差异直接归因脱靶**：on-target（敲低效率差异）/潜在 off-target/技术因素
  三源无法在本数据内区分——本模块只报告异质性的存在与量级；
- 隐藏风险 71 基因中仅 4 个有多 guide 覆盖——主清单的 guide 层验证效力有限，如实标注；
- 无 guide 身份的数据集（RPE1/Norman/Adamson/Papalexi/Frangieh）定位为
  **gene-level functional reference**，不做 guide 推断。

## 五、Gate 7 判定：通过（含明确限制）

- guide 证据与限制并存：异质性存在（ICC=0、L2 阴性）但归因受限、可行域窄（38 基因）——
  手稿以"guide 层异质性发现 + 归因边界声明"呈现。
