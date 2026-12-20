# TailRisk-Atlas: a dual-track map of mean and severe-response-tail profiles for human gene perturbations

**Article type**: Database（目标：NAR Database Issue / iMeta Database）
**Status**: Draft v0.1（2026-12-18）

---

## Abstract

Single-cell CRISPR perturbation atlases are almost universally summarized by their pseudobulk means, which systematically hide the rare cells that enter a severe functional state. Here we present TailRisk-Atlas, a database that adds a measured tail-risk dimension to the functional profiles of human gene perturbations. From the Replogle 2022 K562 essential screen (310,385 cells, 2,058 perturbations), we scored every cell for functional damage via control-calibrated, pathway-level z-scores (230 Hallmark/KEGG modules), defined severe cells as those exceeding the 99th percentile of non-targeting controls, and computed per-perturbation tail statistics after removing cell-cycle-phase confounding. The atlas provides dual-track profiles—pseudobulk consequence (n_DEG) and tail risk (severe-cell fraction, tail strength, damage-pathway counts)—for 1,300 perturbations, together with (i) 71 hidden-risk genes whose mean profiles are benign but whose tails are heavy (enriched in mitotic spindle assembly checkpoint machinery, P = 4.2 × 10⁻⁶), (ii) a cross-perturbation severe-state signature (translation/MYC/glycolysis shutdown with apoptosis-axis activation), (iii) replication tables from RPE1 (Replogle 2022) and an independent eccite-seq screen (Papalexi 2021), and (iv) a retrieval-based tail-risk prediction engine (held-out AUROC 0.950) that extends coverage to genes without measured single-cell data. TailRisk-Atlas is freely available as downloadable tables, a Python query service, and an sgRNA warning-report tool that integrates tail risk with sequence-level off-target prediction.

## Introduction

（3-4 段：①单细胞扰动图谱与均值统计；②"均值安全≠安全"的尾部逻辑与 CRISPR 安全监管时效；③现有数据库缺尾部维度；④本文贡献。）

## Materials and methods

### Data
- Replogle 2022 K562 essential（310,385 cells × 8,563 genes, raw UMI counts, MD5 d8cba175… = Dataverse official; 10,691 non-targeting control cells）
- 跨数据集：Replogle 2022 RPE1 essential（162,733 cells）；Papalexi 2021 eccite-seq（GSE153056，20,729 cells，26 perturbations）；Norman 2019（91,205 cells，覆盖不足如实分层）

### Per-cell severity scoring（阶段 A）
1. log1p(CP10K) 归一化；
2. 每基因 z 分以 non-targeting 对照细胞的均值/标准差为基准（偏差口径）；
3. 通路模块分 = 230 个 Hallmark/KEGG 集合的 z-score 均值 × √n（decoupler z-score 法自研实现，稀疏矩阵乘）；
4. S(cell) = max|通路 z|；阈值 = 对照 95/99 分位（9.434/14.125；对照自身超阈率 5.00%/1.00%）。

### Cell-cycle confound removal
G2M/E2F 通路分做多项式回归取残差；调整后阈值 3.128/7.226；隐藏风险清单 69% 幸存（49/71）。

### Hidden-risk definition（预注册）
n_DEG ≤ 100 且 rate95 ≥ 2× 对照率 且二项 z ≥ 2；功效分层（≥100 细胞入分析，≥500 标注 main）。

### Tail-risk prediction engine
kNN 签名迁移（5-NN, AUROC 0.904）+ GO 图 GNN 尾部头（分位数损失 τ=0.5/0.9 + 检索增强，5 折留出 AUROC 0.950）；四家预训练模型嵌入对照（GEARS 0.074 / scGPT 0.227 / scGPT-cond 0.010 / Lingshu 0.265）。

## Database content

| 表 | 内容 | 行数 |
|---|---|---|
| tail_atlas.csv | 双轨档案：n_DEG、rate95/99、tail_strength、mean_ndam、hidden_risk、功效层 | 1,300 |
| hidden_risk_genes.csv | 71 个隐藏风险基因（含周期调整版 57 个） | 71 |
| severe_signature.csv | 严重状态签名（60 通路 Cohen's d） | 60 |
| rpe1_tail_table.csv / norman_tail_table.csv | 跨数据集复现表 | 426/103 |
| adamson/papalexi 表 | 独立平台验证表 | — |
| percell_scores.npz | 310,385 细胞 × 230 通路评分（原始层） | 310,385 |

**Query service**：`s74_tail_service.py`（measured/knn/gnn/unavailable 四级返回 + 尾部层级）
**Warning report**：`s75_warning_report.py --spacer <20nt>` → sgRNA 预警报告（序列维 × 均值维 × 尾部维）
**Web interface**：【待部署 URL——FastAPI 版界面，提交前上线】

## Use cases

### Case 1: 查基因尾部档案（PPRC1）
PPRC1：n_DEG=97（现行框架"中等"）→ rate95 = 65.6%（三分之二细胞严重受损）——均值掩盖的旗舰例。

### Case 2: 隐藏风险基因筛查
71 基因清单富集纺锤体装配检查点/动粒机制（p=4.2e-6, OR=8.6）；CDC20/CDC23/CDC27、NDC80、动力蛋白等。

### Case 3: sgRNA 预警报告
Fu-T3（GGTGAGTGAGTGTGTGCGTG）：头号脱靶 MAX（2mm）→ 均值 707 DEG + 尾部 rate95=【实测值】→ ⚠ 高危预警。

## Discussion / Limitations
- 尾部 ≠ 确定性危害；产出为风险排序与机制线索；
- 单条件功效（中位 ~150 细胞）；跨系基因级转移有限（L1/L2 分级）；
- CRISPRi 数据固有边界；湿实验表型验证为未来工作。

## Data availability
数据包 + 代码（GitHub 仓库，提交前上线）；percell 评分与图谱表随文发布。

## Funding / References
【待填】/ Vancouver 编号（提交前排版）。
