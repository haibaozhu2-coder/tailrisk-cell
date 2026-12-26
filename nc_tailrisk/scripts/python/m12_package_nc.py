# -*- coding: utf-8 -*-
"""m12_package_nc.py — NC v1.0 最终投稿包组装（本地）。

结构（D:\\虚拟细胞\\尾部风险项目\\投稿包\\02_NC投稿_v1.0\\）：
  manuscript/  main_manuscript_v1.0.pdf（正文无内嵌图，Edge 无头打印）+
               main_manuscript_v1.0_含图.docx + cover_letter_v1.0.txt
  figures/     Fig1-8.png（300dpi）+ FigS1-S3.png（旧补图沿用）
  supplementary/ S1-S8 表 + Atlas_schema_README_v1.0.md
  source_data/ 27 个逐 panel CSV
  compliance/  Reporting_Summary_v1.0.md
输出同时写 14_NC提交清单_v1.0.md。
"""
import csv
import html
import os
import shutil
import subprocess

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
NCR = os.path.join(ROOT, "nc_tailrisk", "results")
FIG = os.path.join(ROOT, "nc_tailrisk", "figures")
MAN = os.path.join(ROOT, "nc_tailrisk", "manuscript")
REP = os.path.join(ROOT, "nc_tailrisk", "reports")
RES = os.path.join(ROOT, "results")
PKG = r"D:\虚拟细胞\尾部风险项目\投稿包\02_NC投稿_v1.0"
DOI_PREPRINT = "10.64898/2026.12.20.775628"

D = {"manuscript": os.path.join(PKG, "manuscript"),
     "figures": os.path.join(PKG, "figures"),
     "supplementary": os.path.join(PKG, "supplementary"),
     "source_data": os.path.join(PKG, "source_data"),
     "compliance": os.path.join(PKG, "compliance")}


def md2html(text):
    out = []
    for line in text.splitlines():
        s = line.rstrip()
        if not s.strip():
            continue
        if s.startswith("### "):
            out.append("<h3>%s</h3>" % html.escape(s[4:]))
        elif s.startswith("## "):
            out.append("<h2>%s</h2>" % html.escape(s[3:]))
        elif s.startswith("# "):
            out.append("<h1>%s</h1>" % html.escape(s[2:]))
        elif s.startswith("|"):
            cells = [c.strip() for c in s.strip("|").split("|")]
            if all(c.strip().startswith("---") for c in cells):
                continue
            out.append("<tr>" + "".join("<td>%s</td>" % html.escape(c)
                                        for c in cells) + "</tr>")
        elif s.startswith("> "):
            out.append("<blockquote>%s</blockquote>" % html.escape(s[2:]))
        elif s.startswith("- "):
            out.append("<li>%s</li>" % html.escape(s[2:]))
        elif s[0].isdigit() and ". " in s[:4]:
            out.append("<li>%s</li>" % html.escape(s))
        elif s == "---":
            out.append("<hr>")
        else:
            out.append("<p>%s</p>" % html.escape(s))
    return ("<!DOCTYPE html><html><head><meta charset='utf-8'>"
            "<style>body{font-family:Georgia,serif;font-size:10.5pt;"
            "line-height:1.5;margin:40px} table{border-collapse:collapse;"
            "font-size:9pt} td{padding:3px 6px}</style></head><body>"
            + "\n".join(out) + "</body></html>")


def to_pdf(md_path, pdf_path):
    text = open(md_path, encoding="utf-8").read()
    html_path = pdf_path.replace(".pdf", ".html")
    open(html_path, "w", encoding="utf-8").write(md2html(text))
    r = subprocess.run([r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
                        "--headless", "--disable-gpu",
                        "--print-to-pdf=" + pdf_path,
                        "file:///" + html_path.replace("\\", "/")],
                       capture_output=True, timeout=300)
    ok = os.path.exists(pdf_path)
    print("PDF %s -> %s" % ("OK" if ok else "FAIL (" + r.stderr[-120:].decode(
        "utf-8", "replace") + ")", os.path.basename(pdf_path)))
    return ok


def cp(src, dst, name=None):
    shutil.copy2(src, dst)
    if name:
        print("  +", name)


def main():
    for d in D.values():
        os.makedirs(d, exist_ok=True)
    m = lambda p: os.path.join(NCR, "module_0" + p) if False else None

    # ---- manuscript ----
    print("[m12] manuscript")
    to_pdf(os.path.join(MAN, "main_manuscript_v1.0.md"),
           os.path.join(D["manuscript"], "main_manuscript_v1.0.pdf"))
    cp(os.path.join(MAN, "main_manuscript_v1.0.docx"),
       os.path.join(D["manuscript"], "main_manuscript_v1.0_含图.docx"),
       "含图 docx")
    with open(os.path.join(D["manuscript"], "cover_letter_v1.0.txt"), "w",
              encoding="utf-8") as f:
        f.write(COVER_LETTER)
    print("  + cover_letter_v1.0.txt")

    # ---- figures ----
    print("[m12] figures")
    for i in range(1, 9):
        cp(os.path.join(FIG, "main", "Fig%d.png" % i),
           os.path.join(D["figures"], "Fig%d.png" % i), "Fig%d" % i)
    for s in ("figS1_external_transfer.png", "figS2_rpe1_tail.png",
              "figS3_norman_tail.png"):
        cp(os.path.join(ROOT, "figures", s),
           os.path.join(D["figures"], s), s)

    # ---- supplementary（S1-S8） ----
    print("[m12] supplementary")
    S = D["supplementary"]
    m01 = os.path.join(NCR, "module_01")
    m02 = os.path.join(NCR, "module_02")
    m03 = os.path.join(NCR, "module_03")
    m04 = os.path.join(NCR, "module_04")
    m05 = os.path.join(NCR, "module_05")
    m06 = os.path.join(NCR, "module_06")
    m07 = os.path.join(NCR, "module_07")
    m08 = os.path.join(NCR, "module_08")
    m09 = os.path.join(NCR, "module_09")
    for srcf, dst in [
        (os.path.join(m01, "tailrisk_atlas_long.csv"), "S1_tailrisk_atlas_long.csv"),
        (os.path.join(m09, "risk_atlas.tsv"), "S1_risk_atlas_graded.tsv"),
        (os.path.join(RES, "gwps_tail_table_with_ndeg.csv"), "S1_gwps_tail_table.csv"),
        (os.path.join(m01, "tailrisk_uncertainty.tsv"), "S2_uncertainty.tsv"),
        (os.path.join(m01, "m01_power.tsv"), "S2_power.tsv"),
        (os.path.join(m01, "m01_batch_bootstrap.tsv"), "S2_batch_bootstrap.tsv"),
        (os.path.join(m01, "control_calibration.tsv"), "S2_calibration.tsv"),
        (os.path.join(m01, "threshold_sensitivity.tsv"), "S2_threshold_sensitivity.tsv"),
        (os.path.join(m01, "scoring_method_comparison.tsv"), "S2_method_comparison.tsv"),
        (os.path.join(m02, "hidden_risk_stability.tsv"), "S2_stability.tsv"),
        (os.path.join(m02, "matched_gene_pairs.tsv"), "S2_matched_pairs.tsv"),
        (os.path.join(m01, "m01_qc_covariates.tsv"), "S3_qc_covariates.tsv"),
        (os.path.join(m01, "m01_confound_corr.tsv"), "S3_confound_corr.tsv"),
        (os.path.join(m01, "m01_tech_adjusted.tsv"), "S3_tech_adjusted.tsv"),
        (os.path.join(m01, "m01_batch_summary.tsv"), "S3_batch_summary.tsv"),
        (os.path.join(RES, "hidden_risk_after_cycle_adjust.csv"), "S3_cycle_adjusted.csv"),
        (os.path.join(RES, "hidden_risk_genes.csv"), "S3_hidden_risk_71.csv"),
        (os.path.join(RES, "severe_signature.csv"), "S3_severe_signature.csv"),
        (os.path.join(m04, "dataset_summary.tsv"), "S4_dataset_summary.tsv"),
        (os.path.join(m04, "replication_gene_level.tsv"), "S4_replication_gene.tsv"),
        (os.path.join(m04, "cross_dataset_effect_sizes.tsv"), "S4_meta.tsv"),
        (os.path.join(m04, "m04_lodo.tsv"), "S4_lodo.tsv"),
        (os.path.join(RES, "rpe1_tail_table.csv"), "S4_rpe1_tail_table.csv"),
        (os.path.join(RES, "norman_tail_table.csv"), "S4_norman_tail_table.csv"),
        (os.path.join(RES, "papalexi_tail_table.csv"), "S4_papalexi_tail_table.csv"),
        (os.path.join(RES, "adamson_growth_tail_table.csv"), "S4_adamson_tail_table.csv"),
        (os.path.join(RES, "dixit2016_tail_table.csv"), "S4_dixit_tail_table.csv"),
        (os.path.join(RES, "frangieh_mosaic.csv"), "S4_frangieh_mosaic.csv"),
        (os.path.join(m05, "model_comparison.tsv"), "S5_model_comparison.tsv"),
        (os.path.join(m05, "input_information_audit.tsv"), "S5_input_audit.tsv"),
        (os.path.join(m05, "signature_substitution.tsv"), "S5_substitution.tsv"),
        (os.path.join(m06, "retrieval_validation.tsv"), "S6_retrieval_validation.tsv"),
        (os.path.join(m06, "ablation_results.tsv"), "S6_ablation.tsv"),
        (os.path.join(m06, "prediction_uncertainty.tsv"), "S6_calibration.tsv"),
        (os.path.join(m07, "guide_manifest.tsv"), "S7_guide_manifest.tsv"),
        (os.path.join(m07, "guide_tailrisk.tsv"), "S7_guide_tailrisk.tsv"),
        (os.path.join(m07, "within_gene_guide_comparison.tsv"), "S7_within_gene_guides.tsv"),
        (os.path.join(m07, "guide_risk_association.tsv"), "S7_guide_association.tsv"),
        (os.path.join(m08, "incremental_value.tsv"), "S8_incremental_value.tsv"),
        (os.path.join(m08, "m08_nri.tsv"), "S8_nri.tsv"),
        (os.path.join(m03, "pathway_enrichment.tsv"), "S8_enrichment_fdr.tsv"),
        (os.path.join(m03, "m03_lofo.tsv"), "S8_lofo.tsv"),
        (os.path.join(m03, "m03_split_enrichment.tsv"), "S8_split_enrichment.tsv"),
        (os.path.join(m03, "independent_validation.tsv"), "S8_tf_validation.tsv"),
        (os.path.join(m03, "adverse_state_atlas.tsv"), "S8_adverse_atlas.tsv"),
        (os.path.join(m02, "mean_tail_association.tsv"), "S8_mean_tail_assoc.tsv"),
        (os.path.join(m02, "mean_tail_residuals.tsv"), "S8_residuals.tsv"),
        (os.path.join(m09, "risk_report_schema.json"), "S8_risk_schema.json"),
        (os.path.join(m09, "example_PPRC1_flagship.json"), "S8_example_PPRC1.json"),
        (os.path.join(m09, "example_NDC80_sac.json"), "S8_example_NDC80.json"),
        (os.path.join(m09, "example_BCAR1_null.json"), "S8_example_BCAR1.json"),
    ]:
        cp(srcf, os.path.join(S, dst), dst)
    with open(os.path.join(S, "Atlas_schema_README_v1.0.md"), "w",
              encoding="utf-8") as f:
        f.write(SCHEMA_README)

    # ---- source_data ----
    print("[m12] source_data")
    for fn in os.listdir(os.path.join(FIG, "source_data")):
        cp(os.path.join(FIG, "source_data", fn),
           os.path.join(D["source_data"], fn), fn)

    # ---- compliance ----
    print("[m12] compliance")
    with open(os.path.join(D["compliance"],
                           "Reporting_Summary_v1.0.md"), "w",
              encoding="utf-8") as f:
        f.write(REPORTING_SUMMARY)

    # ---- 提交清单 v1.0 ----
    with open(os.path.join(REP, "14_NC提交清单_v1.0.md"), "w",
              encoding="utf-8") as f:
        f.write(CHECKLIST)
    print("[m12] 14_NC提交清单_v1.0.md 已写")
    print("M12_DONE")


COVER_LETTER = """# Nature Communications Cover Letter (v1.0)

Dear Editor,

We submit "Hidden tails of single-cell perturbation responses reveal an overlooked dimension of CRISPR functional risk" for consideration at Nature Communications. A preprint is available at bioRxiv, DOI __DOI__.

**The problem.** Functional-consequence assessment for CRISPR applications — now a regulatory reality in the Casgevy era — relies on perturbation references that are mean-only. A perturbation that drives a small fraction of cells into a severe state leaves no trace in the mean. Average safety is not safety.

**What we did.** We scored all 310,385 cells of the Replogle 2022 K562 essential screen for functional damage (control-calibrated, 305 pathway modules), defined severe cells against the non-targeting control distribution, and computed per-perturbation tail statistics under a pre-registered pipeline with an explicit uncertainty layer (beta-binomial CIs, a 1,000-sample empirical null, power analysis).

**Key findings.**
1. 71 hidden-risk genes — mean-benign (n_DEG <= 100) yet tail-heavy (>=2x control severe-cell fraction) — all survive FDR < 0.1; the list is stable under cell-cycle adjustment (49/71 survive), per-batch standardization (67/71) and bootstrap (Jaccard 0.97), and survives mean-matching (paired excess +0.087, P = 3.5e-12). Enrichment concentrates in spindle-assembly-checkpoint and kinetochore machinery (six sets at FDR < 0.1; flagship PPRC1: 97 DEG by mean, 65.6% severe-cell fraction).
2. The severe-state signature (growth-program shutdown, apoptosis/stress activation) is validated by an independent TF-activity source (top hit MXI1), replicates across cell lines, laboratories and a genome-wide screen (K562 x gwps r = 0.66), and its top meta-analytic gene (SPC25, NDC80 complex) is consistent across three datasets at I2 = 0.
3. Tail risk is predictable by retrieval over measured signatures (held-out AUROC 0.90-0.95) across cell splits and batches, while four pretrained model families (GEARS, scGPT static/condition, Lingshu) carry less tail information than plain GO-term structure and add no increment over regression — adding to the evidence that generative perturbation models do not yet encode perturbation outcomes (Ahlmann-Eltze et al., Nat Methods 2025). A new guide-level analysis shows between-guide tail variance equals between-gene variance (ICC = 0): the choice of guide is a first-class dimension of the readout.
4. Tail features add significant incremental predictive value beyond sequence and mean features for an apoptosis-linked phenotype (delta-AUROC 0.081-0.215). All profiles are released as a 1,299-gene dual-track atlas with E1-E4 evidence grades, a query service and an sgRNA warning-report tool.

**Fit with Nature Communications.** The work adds a distributional dimension to single-cell perturbation biology with direct application to CRISPR functional-risk assessment, is fully computational, and provides the atlas, query service and warning tool as community resources. All results are reproducible from public data with the released pipeline (analysis plan locked in the repository).

We confirm the manuscript is original, not under consideration elsewhere, and all authors approve the submission.

Sincerely,
Wenjie Cai (First Hospital of Quanzhou Affiliated to Fujian Medical University); Lu Zeng, Wenjing Yang, Bing Xiao, Yumei Huang, Tingting Huang, Xinyue Yu (Shantou University); Guangbiao Zhou (Shantou Customs Technology Center); Li Chen (Shantou International Travel Health Center); Haibao Zhu (corresponding, Shantou University; zhuhaibao@stu.edu.cn)
""".replace("__DOI__", DOI_PREPRINT)


SCHEMA_README = """# TailRisk-Atlas v1.0-nc — schema README

Companion tables of "Hidden tails of single-cell perturbation responses reveal an overlooked dimension of CRISPR functional risk" (nc_tailrisk v1.0).

## File map
- S1: dual-track atlas (long format: condition x method x threshold; T/excess/RR/ES/B/n_DEG) + graded risk atlas (1,299 rows, E1-E4, STRONG/MODERATE/WEAK) + genome-wide extension (7,991 conditions).
- S2: uncertainty: beta-binomial 95% CIs, empirical-null p and BH-FDR, binomial z, bootstrap CIs; power/MDE; batch bootstrap; cross-fit calibration; threshold sensitivity; five-method comparison; bootstrap stability; matched pairs.
- S3: confound tracks: QC covariates, confound correlations, technical-adjusted residuals, batch-standardized summary, cycle-adjusted list (57 genes; 49/71 survival), the 71 hidden-risk list, severe-state signature.
- S4: cross-dataset: dataset summary, gene-level replication, random-effects meta (I2), leave-one-dataset-out, per-dataset tail tables (RPE1/Norman/Papalexi/Adamson/Dixit/Frangieh mosaic).
- S5: model comparison: 20 arms, unified metrics and 95% CIs; input-information audit; signature substitution.
- S6: retrieval validation: L0-L4 levels; ablations; calibration bins.
- S7: guide level: manifest (2,273 guides), per-guide tail metrics, within-gene comparisons, associations.
- S8: incremental value (M1-M4 ladder, delta-AUROC CIs, NRI), FDR enrichment, LOFO, gene-set split, TF validation, adverse-state atlas, mean-tail associations/residuals, evidence schema and example reports.

## Field conventions
- rate95/99: fraction of cells beyond the control 95th/99th-percentile severity threshold (9.434/14.125 in the primary screen).
- ES: mean excess of tail cells beyond the 95th threshold (not estimable with no tail cells; burden B = T x ES, 0 then).
- n_DEG: pseudobulk DEG count from the reference library (refdb conditions_meta).
- BH_FDR: Benjamini-Hochberg over the empirical null (1,000 sample-size-matched pseudo-perturbations).
- Evidence grades: E1 direct measured; E2 independent experiment/guide support; E3 measured-mean retrieval; E4 model/gene-prior inference; E0 insufficient (does not imply safety).

## Boundaries
CRISPRi is not Cas9 off-target cleavage; predicted scores are not damage probabilities or clinical thresholds; joint effects of multiple potential sites are not modeled; tail risk is a ranking and mechanism lead, not a regulatory safety conclusion.
"""


REPORTING_SUMMARY = """# Reporting Summary (v1.0) — draft for online form

## Statistics and reproducibility
- Sample sizes: 310,385 cells (Replogle 2022 K562 essential; 2,057 perturbed genes, 10,691 non-targeting controls); replication: gwps 1,989,578 cells, RPE1 162,733, Norman 91,205, Papalexi 20,729, Adamson growth 65,337 / UPR 15,006, Dixit 51,898, Frangieh 218,331. Analyzable perturbations (>=100 cells): 1,299 (primary); 7,991 (gwps).
- Statistical tests: binomial z; 1,000-sample sample-size-matched pseudo-perturbation empirical null with Benjamini-Hochberg FDR (0.1); beta-binomial 95% CIs (Jeffreys); Wilcoxon signed-rank (matched pairs); one-sided Fisher exact with BH-FDR (enrichment); DerSimonian-Laird random-effects meta-analysis with I2; paired bootstrap (2,000x) 95% CIs for model comparisons and delta-AUROC. Software: Python 3.10.22 (GPU: numpy 2.2.6, scipy 1.15.3, scikit-learn 1.7.2, anndata 0.11.4, torch 2.7.1+cu128); Python 3.11.9 (local, numpy 2.4.6).
- Randomization/blinding: 5-fold gene splits with fixed seed 42; discovery/validation gene-set split seed 42; bootstrap seeds fixed; all analyses are computational re-analyses of public data — no experimental blinding applicable.
- Pre-registration: analysis plan locked 2026-12-26 before the formal verification run (config/analysis_plan.yaml; predecessor design document 2026-12-17).
- Data exclusions: conditions with <100 cells from primary analysis (<30 cells for external panels); non-targeting row excluded from perturbation counts; conditions missing reference n_DEG handled explicitly (n=4).
- Replication: primary list re-derived on an independent machine/environment with exact table diffs (Gate 0 report); cross-dataset replication as in S4.

## Data availability
Atlas tables (Zenodo DOI 10.5281/zenodo.25455801, v1.1), GitHub (haibaozhu2-coder/tailrisk-cell), Supplementary S1-S8. Raw data: Replogle 2022 (Dataverse doi:10.7910/DVN/21LKWG), Papalexi 2021 (GSE153056), Norman 2019, scPerturb (Zenodo 7041849), Frangieh 2021 (SCP1064).

## Code availability
github.com/haibaozhu2-coder/tailrisk-cell (Modules 01-09; locked analysis plan; environment pin files).

## Ethics
Computational re-analysis of public data; no new human or animal data.

## Figures
8 main figures + 3 supplementary figures; per-panel source data provided (27 CSVs); 300 dpi PNG + vector PDF/SVG.
"""


CHECKLIST = """# Nature Communications 投稿清单 v1.0（2026-12-26，逐项备查）

> 投稿入口：https://mts-ncomms.nature.com/
> 投稿包：`D:\\虚拟细胞\\尾部风险项目\\投稿包\\02_NC投稿_v1.0\\`

## 一、投稿系统逐字段

| 字段 | 内容 |
|---|---|
| Manuscript title | Hidden tails of single-cell perturbation responses reveal an overlooked dimension of CRISPR functional risk |
| Article type | Article |
| Abstract | v1.0 摘要（main_manuscript_v1.0.pdf 内，直接粘贴） |
| Authors | 10 人（同 bioRxiv；共同一作 3 位、通讯 zhuhaibao@stu.edu.cn） |
| Keywords | CRISPR off-target; sgRNA safety; single-cell perturbation; severe-response tail; hidden-risk genes; phenotypic readout |
| Suggested reviewers | 【待您提供 5-8 位领域专家】 |
| Cover letter | `manuscript/cover_letter_v1.0.txt`（含预印本 DOI 10.64898/2026.12.20.775628） |
| Manuscript file | `manuscript/main_manuscript_v1.0.pdf`（正文无内嵌图，图单独传） |
| 含图备用 | `manuscript/main_manuscript_v1.0_含图.docx`（审稿版） |
| Figure files | `figures/` Fig1-8 PNG（300dpi）+ FigS1-S3 |
| Supplementary Information | `supplementary/` S1-S8（49 个表/JSON）+ Atlas_schema_README_v1.0.md |
| Reporting Summary | `compliance/Reporting_Summary_v1.0.md`（在线填时照抄） |
| Source data | `source_data/` 27 个逐 panel CSV |

## 二、强制声明（v1.0 稿已含）

- Competing interests: The authors declare no competing interests. ✅
- Data availability: Zenodo DOI 10.5281/zenodo.25455801 + Dataverse/GEO/scPerturb/SCP1064 ✅
- Code availability: GitHub URL ✅
- Acknowledgements: 两条基金（Quanzhou 2025QZC02DW；GACC 2025HK012/2025HK040）✅
- Author contributions（CRediT）✅

## 三、投稿前必办顺序

1. 预印本 DOI 已回填（10.64898/2026.12.20.775628，cover letter 与 Data availability 均已含）✅
2. 检查 PDF 渲染（Edge 无头打印产物）无误后提交
3. 【待您】审稿人名单

## 四、与 v0.8 的差异（已在稿内）
1,299 扰动（修正）/305 通路（修正）/57-49 周期口径显式化；FDR 富集；20 臂统一模型评估；四层检索验证；guide 层 ICC=0 新发现；M1-M4 增量价值；E0-E4 证据分级；CellOT 声明已删（K04）。
"""


if __name__ == "__main__":
    main()
