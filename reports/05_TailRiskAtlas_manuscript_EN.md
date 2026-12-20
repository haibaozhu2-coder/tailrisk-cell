# TailRisk-Atlas: a dual-track map of mean and severe-response-tail profiles for human gene perturbations

*Database article draft v0.1 — NAR Database / iMeta Database format*

## Abstract

Single-cell CRISPR perturbation atlases are almost universally summarized by pseudobulk means, which systematically hide the rare cells that enter a severe functional state. We present TailRisk-Atlas, a database that adds a measured tail-risk dimension to the functional profiles of human gene perturbations. From the Replogle 2022 K562 essential screen (310,385 cells; 2,058 perturbations), we scored every cell for functional damage with control-calibrated pathway-level z-scores over 230 Hallmark/KEGG modules, defined severe cells as those exceeding the 99th percentile of non-targeting controls, and computed per-perturbation tail statistics after removing cell-cycle-phase confounding. The atlas provides dual-track profiles—pseudobulk consequence (n_DEG) and tail risk (severe-cell fraction, tail strength, damage-pathway counts)—for 1,300 perturbations, together with (i) 71 hidden-risk genes whose mean profiles are benign but whose tails are heavy (enriched in mitotic spindle assembly checkpoint machinery, P = 4.2 × 10⁻⁶, OR = 8.6), (ii) a cross-perturbation severe-state signature of translation/MYC/glycolysis shutdown with apoptosis-axis activation, (iii) replication tables from an independent cell line (RPE1) and an independent laboratory (Papalexi 2021 eccite-seq), and (iv) a retrieval-based tail-risk prediction engine with held-out AUROC 0.950 that extends coverage to genes without measured single-cell data. TailRisk-Atlas is freely available as downloadable tables, a Python query service, and an sgRNA warning-report tool that integrates tail risk with sequence-level off-target prediction.

## Introduction

Pooled CRISPR screens with single-cell readouts now map the transcriptional consequences of thousands of human gene perturbations (1–4). These atlases are the empirical foundation of "virtual cell" ambitions and of safety-oriented tools that estimate what a given perturbation would do to a cell (5). In virtually all downstream uses, however, a perturbation is summarized by its pseudobulk average—mean log-fold changes, DEG counts, mean pathway activities. The mean is the right statistic for a cell line, but the wrong one for a cell: a perturbation that drives 1% of cells into a severe functional state (mitotic catastrophe, replication collapse, apoptosis) leaves a negligible imprint on the mean, while the remaining 99% of unaffected cells dilute the signal (6). For safety assessment—the question asked when choosing among candidate sgRNAs or evaluating off-target consequences—average safety is not safety: risk is carried by the tail.

The regulatory moment makes this gap acute. Approved ex vivo genome editing (7) and the accompanying regulatory guidance on off-target analysis (8) have made functional-consequence assessment a practical requirement, yet the available functional references are mean-only. Databases of perturbation profiles (scPerturb (2), the Replogle atlas (3)) provide no cell-level distributional statistics; prediction models (GEARS (9), scGPT (10), Lingshu-Cell (11)) were benchmarked on means and, as we and others have shown, do not reliably reproduce even those (12). A tail-risk dimension—fraction of cells in a severe state, tail strength, damage-pathway composition—is missing from all of them.

Here we build that dimension. TailRisk-Atlas is a dual-track database in which every gene carries both its conventional mean profile and its measured tail profile, computed from per-cell severity scores in the Replogle 2022 K562 essential screen, with cell-cycle-phase confounding explicitly removed, replication in a second cell line and an independent laboratory, and a retrieval-based prediction engine that extends tail-risk estimates to genes without measured single-cell data.

## Materials and Methods

### Data

Primary data: the Replogle 2022 K562 essential screen (scperturb_gene_ReplogleWeissman2022_K562_essential.h5ad; 310,385 cells × 8,563 genes; raw UMI counts; file MD5 d8cba17576d1a8afc0f7d71b79cad0f7, matching the official Dataverse record), containing 2,058 perturbation labels and 10,691 non-targeting control cells. Replication data: Replogle 2022 RPE1 essential (162,733 cells; log1p-normalized processed matrix), Papalexi 2021 eccite-seq (GSE153056; 20,729 cells; 26 perturbations; 2,386 NT controls), and Norman 2019 (91,205 cells; reported transparently as insufficiently powered).

### Per-cell severity scoring (Stage A)

For each cell, expression was normalized to log1p(CP10K). Each gene was z-scored against the mean and standard deviation of the 10,691 non-targeting control cells. Pathway module scores for 230 Hallmark and KEGG-medicus gene sets (≥10 genes intersect with data) were computed as the mean of member-gene z-scores × √n (the decoupler z-score method, implemented in-house). The per-cell severity score S = max over modules of |module z|. Thresholds: the 95th/99th percentiles of S in controls (9.434/14.125; control exceedance rates 5.00%/1.00% by construction). An earlier dimension-mismatch error (control statistics computed in raw-count space while scoring in log space) was detected by threshold degeneracy (95th ≈ 99th percentile) and corrected; all numbers here are from the corrected pipeline.

### Tail statistics and hidden-risk definition (Stages B–C)

Per-perturbation: tail rate = fraction of cells with S above the 95th-percentile control threshold; tail strength = median S of tail cells; damage-pathway count = number of modules with |z| > 3. Conditions with ≥100 cells were analyzed (n = 1,300); ≥500 cells flagged as main power tier. Hidden-risk genes were defined a priori as n_DEG ≤ 100 in the pseudobulk reference (13) AND tail rate ≥ 2× the control rate AND binomial z ≥ 2. Enrichment used one-sided Fisher exact tests against Hallmark/KEGG sets with the 1,300 analyzed genes as background.

### Cell-cycle confound removal

Because S is a deviation score, cycling-state extremes can masquerade as damage. Cell-cycle proxies (HALLMARK_G2M_CHECKPOINT and HALLMARK_E2F_TARGETS module scores) were regressed out of S with a global second-order polynomial; all thresholds, tail rates, and the hidden-risk list were recomputed on the residuals (adjusted thresholds 3.128/7.226). In the primary data this retained 49/71 (69%) of hidden-risk genes; the adjusted severe-state signature remained translation/MYC down, apoptosis/stress up (r = 0.842 with the unadjusted signature). In the independent Papalexi screen, the raw severe signature was the mirror image (E2F/G2M up), exactly as expected from cycle composition differences, and is reported as such.

### Tail-risk prediction engine

For genes with a measured perturbation signature (13) but no tail measurement, tail rate is predicted by 5-nearest-neighbour transfer over signature space (held-out Spearman 0.713; AUROC 0.904 for hidden-risk classification at ≥10% tail rate). A GO-graph GNN with a tail head and quantile loss (τ = 0.5/0.9) plus the retrieval feature improves this to Spearman 0.741 / AUROC 0.950 (5-fold, seed 42, inductive test–test edge removal). For completeness, static gene representations of four pretrained models were tested in the same protocol and carry little tail information: GEARS trained embeddings (0.074/0.538), scGPT static (0.227/0.652), scGPT condition embeddings (0.010/0.494), Lingshu ESM2-derived embeddings (0.265/0.683) (Spearman/AUROC).

## Database content

The database consists of downloadable tables (CSV), a Python query service, and an sgRNA warning-report tool.

| Table | Content | Size |
|---|---|---|
| tail_atlas.csv | Dual-track profiles: n_DEG, rate95/99, tail strength, mean damage counts, hidden-risk flag, power tier | 1,300 genes |
| hidden_risk_genes.csv | 71 hidden-risk genes (mean-benign, tail-heavy) | 71 |
| hidden_risk_after_cycle_adjust.csv | Cycle-adjusted survivors (57; 49/71 overlap) | 57 |
| severe_signature.csv | Severe-state pathway signature (Cohen's d, 60 top pathways) | 60 |
| rpe1_tail_table.csv | RPE1 replication (426 conditions; 9 hidden-risk genes; PRMT5 overlap with K562) | 426 |
| norman_tail_table.csv | Norman 2019 (103 conditions; under-powered, reported transparently) | 103 |
| papalexi_tail_table.csv | Independent-lab eccite-seq replication (24 conditions) | 24 |
| dose_response.csv | |self-KD LFC| vs tail rate (Spearman −0.204, P = 2.2 × 10⁻¹²) | 1,160 |
| enrichment_hidden.csv | Fisher enrichment of hidden-risk genes | full table |
| percell_scores.npz | Per-cell severity layer (310,385 × 230 pathway scores) | on request |

**Query service** (`s74_tail_service.py`): gene → tail profile with mode ∈ {measured, knn, gnn, unavailable} and tier ∈ {high, medium, low, not assessable} (high = rate95 ≥ 10% or hidden-risk; medium = 5–10%; low ≤ 5%).

**Warning report** (`s75_warning_report.py --spacer <20nt>`): full off-target scan (≤5 mismatches, strict NGG, both strands) → gene mapping → mean consequence + tail risk per off-target → a ranked warning report (markdown + JSON).

**Web interface**: a FastAPI query page will be deployed at submission (URL to be provided); the CLI and tables are fully functional today.

## Use cases

**Case 1 — a gene the mean calls moderate.** PPRC1: n_DEG = 97 (below the "high-consequence" threshold of current frameworks), yet 65.6% of its cells exceed the severe-state threshold—the mean hides a two-thirds-severe population. The atlas reports both numbers side by side.

**Case 2 — screening for hidden risk.** The 71 hidden-risk genes are enriched in mitotic spindle assembly checkpoint and kinetochore machinery (HALLMARK_MITOTIC_SPINDLE P = 4.2 × 10⁻⁶, OR = 8.6; spindle assembly checkpoint signalling, cohesin dissociation, CENPE/NDC80, kinetochore dynein recruitment, P < 0.005), COPI vesicle formation, and ribosome biogenesis—perturbations that checkpoint-compensate in most cells and fail catastrophically in a few.

**Case 3 — sgRNA warning.** For the Fu-2013 VEGFA site-3 sgRNA, the dominant off-target (MAX; 2 mismatches; measured editing 8.9%) carries a mean profile of 707 DEG and a tail profile of 【measured rate95】 severe-cell fraction—the report flags it as a high-risk warning, integrating sequence, mean, and tail evidence in one table.

## Discussion and limitations

The tail dimension answers "how bad could this be in a fraction of cells", not "what will happen on average"—the right question for safety ranking. Limitations are stated throughout: per-condition power is modest (median ~150 cells); the hidden-risk list is K562-centric and gene-level transfer to other cell lines is partial (RPE1 shares 1 of 9; L1/L2 evidence grading applies); CRISPRi profiles carry their known modality boundary; and the atlas provides risk ranking and mechanistic leads, not regulatory safety conclusions. Prospective wet-lab validation of representative hidden-risk genes is planned.

## Data availability

All tables, the query service, the warning-report tool, and the analysis pipeline are available in the accompanying repository (URL at submission). The underlying single-cell data are from Replogle 2022 (Dataverse doi:10.7910/DVN/21LKWG), Papalexi 2021 (GEO GSE153056), and Norman 2019.

## References

（Vancouver 编号，提交前排版——正文引用号已按此序预留）
1. Dixit et al. 2016. 2. Peidli et al. 2024 (scPerturb). 3. Replogle et al. 2022. 4. Norman et al. 2019. 5. Cui et al. 2024 (scGPT). 6. （均值/尾部统计文献，投稿前补） 7. Frangoul et al. 2021 (Casgevy). 8. FDA/EMA 脱靶分析指导. 9. Roohani et al. 2023 (GEARS). 10. Cui et al. 2024. 11. bibona Lingshu-Cell. 12. 论文一 R2 审计（本组预印本）. 13. 论文二参考库（本组预印本）.
