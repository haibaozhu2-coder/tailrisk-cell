# Cover Letters（投稿用）

## A. bioRxiv 预印本 Cover Letter

Dear bioRxiv Editors,

We are pleased to submit our manuscript, "Hidden severe-response tails in single-cell perturbation atlases: a measured tail-risk dimension for perturbation consequence and CRISPR safety", for consideration as a preprint on bioRxiv.

In this study we show that single-cell CRISPR perturbation atlases, which are almost universally summarized by pseudobulk means, hide a measurable layer of rare severe cellular responses. Scoring all 310,385 cells of the Replogle 2022 K562 essential screen, we identified 71 "hidden-risk" genes whose mean profiles are benign while a substantial fraction of their cells enter a severe state (flagship example PPRC1: 97 DEG by the mean, 65.6% severe-cell fraction). The severe-state signature survives explicit cell-cycle confound removal and replicates across cell lines and independent laboratories. We further show that tail risk is predictable by retrieval from measured atlases (AUROC 0.90–0.95), whereas the gene representations of four pretrained models (GEARS, scGPT, Lingshu-Cell) carry little tail information. We release the dual-track atlas, a query service, and an sgRNA warning-report tool.

This work is computational; no new experimental data are reported. All underlying data are public. The manuscript has not been submitted elsewhere. We declare no competing interests.

Sincerely,
Wenjie Cai (First Hospital of Quanzhou Affiliated to Fujian Medical University); Lu Zeng, Wenjing Yang, Bing Xiao, Yumei Huang, Tingting Huang, Xinyue Yu (Shantou University); Guangbiao Zhou (Shantou Customs Technology Center); Li Chen (Shantou International Travel Health Center); Haibao Zhu (corresponding, Shantou University; zhuhaibao@stu.edu.cn)

---

## B. Nature Communications Cover Letter

Dear Editor,

We submit "Hidden severe-response tails in single-cell perturbation atlases: a measured tail-risk dimension for perturbation consequence and CRISPR safety" for consideration at Nature Communications.

**The problem.** Functional-consequence assessment for CRISPR applications—now a regulatory reality in the Casgevy era—relies on perturbation references that are mean-only. A perturbation that drives a small fraction of cells into a severe state leaves no trace in the mean. Average safety is not safety.

**What we did.** We scored all 310,385 cells of the Replogle 2022 K562 essential screen for functional damage (control-calibrated, 230 pathway modules), defined severe cells against the non-targeting control distribution, and computed per-perturbation tail statistics with cell-cycle confounding explicitly removed (pre-registered pipeline).

**Key findings.**
1. 71 hidden-risk genes—mean-benign (n_DEG ≤ 100) yet tail-heavy (≥2× control severe-cell fraction)—strongly enriched in spindle assembly checkpoint machinery (P = 4.2 × 10⁻⁶, OR 8.6); flagship PPRC1: 97 DEG by mean, 65.6% severe-cell fraction.
2. The severe-state signature (translation/MYC shutdown, apoptosis activation) survives cycle adjustment and replicates in an independent cell line (RPE1) and an independent laboratory/platform (Papalexi 2021).
3. Tail risk is highly predictable by retrieval from measured atlases (held-out AUROC 0.90–0.95), while four pretrained model families (GEARS, scGPT static/condition, Lingshu) carry little or no tail information—adding to the evidence that generative perturbation models do not yet encode perturbation outcomes.

**Fit with Nature Communications.** The work adds a distributional dimension to single-cell perturbation biology with direct application to CRISPR safety assessment, is fully computational (no wet lab required for the claims made), and provides the atlas, query service and sgRNA warning-report tool as community resources. All results are reproducible from public data with the released pipeline.

We confirm the manuscript is original, not under consideration elsewhere, and all authors approve the submission.

Sincerely,
Wenjie Cai (First Hospital of Quanzhou Affiliated to Fujian Medical University); Lu Zeng, Wenjing Yang, Bing Xiao, Yumei Huang, Tingting Huang, Xinyue Yu (Shantou University); Guangbiao Zhou (Shantou Customs Technology Center); Li Chen (Shantou International Travel Health Center); Haibao Zhu (corresponding, Shantou University; zhuhaibao@stu.edu.cn)
