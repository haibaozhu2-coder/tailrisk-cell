# -*- coding: utf-8 -*-
"""s89_mirror_edits.py — 把 06 的新修改镜像到 07/08（幂等：已改则跳过）。"""
import os

REP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "reports")
REP = os.path.normpath(REP)

PAIRS = [
    # 摘要
    ("we built and released an sgRNA warning tool, demonstrated on four published sgRNAs.",
     "we built and released an sgRNA warning tool, benchmarked on fifteen published sgRNAs against experimental labels fixed from the literature."),
    # 摘要 PPRC1 句
    ("enriched in spindle assembly checkpoint machinery (P = 4.2 × 10⁻⁶); the flagship PPRC1 is graded moderate by its mean (97 DEG) while 65.6% of its cells are severely disrupted. The severe-cell signature",
     "enriched in spindle assembly checkpoint machinery (P = 4.2 × 10⁻⁶); the flagship PPRC1 is graded moderate by its mean (97 DEG) while 65.6% of its cells are severely disrupted, and its severe cells execute a reproducible damage program—cytosolic translation collapse (Cohen's d = −2.67, P = 2.2 × 10⁻¹⁹), G2/M-arrest-like cell-cycle activation and induced mitochondrial RNA machinery—that re-emerges in an independent genome-wide screen (Spearman 0.43 across 294 module effects). The severe-cell signature"),
    # 摘要跨实验室表述
    ("and replicates in an independent cell line and an independent laboratory.",
     "and replicates in an independent cell line and independent laboratories."),
    # R1 gwps
    ("(Fig. 2; Table S1). We then asked",
     "(Fig. 2; Table S1). We repeated the identical pipeline on the companion genome-wide screen of the same laboratory (Replogle 2022 gwps; 1,989,578 cells; 7,991 conditions with ≥100 cells): 142 perturbations met the hidden-risk definition, 31 of the 64 measurable essential-screen hidden-risk genes reproduced (48%), and the kinetochore/SAC enrichment intensified (outer kinetochore OR 227.5, P = 4.7 × 10⁻⁷; dynein recruitment to the kinetochore OR 16.8, P = 3.4 × 10⁻⁵; Table S1)—the mean-weak/tail-heavy structure is not a property of one screen but a genome-wide, reproducible architecture. We then asked"),
    # PPRC1 旗舰段
    ("The flagship case is PPRC1: its mean profile records 97 DEG, placing it in the \"moderate\" tier of existing frameworks; its tail profile records that 65.6% of its cells exceed the severe-state threshold (tail strength 15.9)—the mean hides a two-thirds-severe population. Hidden-risk genes",
     "The flagship case is PPRC1: its mean profile records 97 DEG, placing it in the \"moderate\" tier of existing frameworks; its tail profile records that 65.6% of its cells exceed the severe-state threshold (tail strength 15.9)—the mean hides a two-thirds-severe population. Dissecting PPRC1-internal contrasts (severe vs non-severe cells of the same perturbation, n = 80 vs 42), the severe cells show a coherent damage program: cytosolic translation initiation collapses (module Cohen's d = −2.67, P = 2.2 × 10⁻¹⁹), with ribosomal-protein transcripts uniformly down (RPL10/11/12, RPS8/19/27, EEF1A1) and RNA-binding proteins plus the mitochondrial RNA machinery up (HNRNPA2B1, SFPQ, LRPPRC—PPRC1's functional partner—and the mitochondrial transcript MT-ND5); cell-cycle modules rise in the severe cells (G2M d = +0.47, P = 0.034; E2F d = +0.63, P = 0.009), a G2/M-arrest-like state opposite to the global low-cycle association of severity; GSEA over the gene-level effect ranks enriches translation initiation, MYC targets, p53 pathway, G2M and mitotic spindle, and DNA repair sets (Fig. 1c; Supplementary S9). In the independent genome-wide screen (gwps), PPRC1 again reached 56.1% severe cells (n = 262), and its module-level severe-vs-non-severe effect profile correlated across screens at Spearman 0.43 over 294 shared modules (P = 1.7 × 10⁻¹⁴; Fig. 1d)—the flagship damage program is a reproducible molecular entity, not a sampling artefact. Hidden-risk genes"),
    # R5 面板
    ("Across four published sgRNAs the report behaves as expected: the Casgevy BCL11A enhancer spacer raises 2 warnings among 1,370 mapped rows, VEGFA site 1 raises 7 among 2,666, EMX1 raises 8 among 2,680, and VEGFA site 3 raises 31 among 20,372, dominated by MAX (Fig. 6).",
     "To benchmark the tool against independent experimental ground truth, we assembled a panel of fifteen published sgRNAs spanning four evidence classes—(i) clinically deployed guides with deep off-target profiling (the Casgevy BCL11A erythroid-enhancer spacer: no off-target editing detected among 223 candidate sites sequenced to 15,188-fold coverage in CD34+ HSPCs [8]); (ii) guides with well-characterized off-target sites (VEGFA sites 1–3, EMX1, HEK site 4, HEK293_sgRNA1–3; GUIDE-seq site counts from [7] Table S4); (iii) guides with measured off-target consequences (VEGFA site 1 with validated off-target mutation rates of 25.7%/9.2%/17.1% [13]; the allele-specific EYS exon-34 guide whose on-target cleavage produced microhomology-mediated end joining, unrepaired breaks and loss of chromosome 6 arms or the entire chromosome in human embryos [21]); and (iv) truncated 18-nt guides whose off-target cleavage is reduced up to 5,000-fold [20]. Experimental labels were fixed from the literature before any prediction was computed. The tool's sequence dimension ranked VEGFA site 3 (412 sites ≤3 mismatches) and HEK site 4 (104) highest, and its functional dimensions (mean and tail hits among ≤3-mismatch sites) flagged VEGFA site 3 and HEK site 4 as moderate-to-high while the clinically safe BCL11A, RNF2 and FANCF spacers received no mean or tail warnings—consistent with the fact that the highest-frequency VEGFA-T1/T2 off-target mutations fall in non-genic sequence (cutting without functional consequence), and with the known boundary that sequence similarity over-predicts for truncated guides, matching their experimentally reduced cleavage (Table S4; Fig. 6)."),
    # Frangieh 引用
    ("(SCP1064; 218,331 cells; 248 targeted genes; 15,621 no-site control-guide cells)—we asked whether cutting itself produces severe states.",
     "(SCP1064; 218,331 cells; 248 targeted genes; 15,621 no-site control-guide cells) [19]—we asked whether cutting itself produces severe states."),
    # Adamson 引用
    ("In the Adamson 2016 CRISPRi screen, processed from the harmonized scPerturb matrices (10X010 growth panel; 65,337 cells; 98 gene conditions with n ≥ 30)",
     "In the Adamson 2016 CRISPRi screen [15], processed from the harmonized scPerturb matrices [2] (10X010 growth panel; 65,337 cells; 98 gene conditions with n ≥ 30)"),
    # Dixit 引用
    ("and the Dixit 2016 Perturb-Seq transcription-factor panel (10 conditions, 51,898 cells) showed no condition above 1.5× control",
     "and the Dixit 2016 Perturb-Seq transcription-factor panel [1] (10 conditions, 51,898 cells) showed no condition above 1.5× control"),
    # Fig1 caption
    ("**Fig. 1** | The tail-risk paradigm. a, severity-score distribution of controls (thresholds) vs perturbations; b, PPRC1: mean position vs cell-level distribution (65.6% beyond threshold).",
     "**Fig. 1** | The tail-risk paradigm. a, severity-score distribution of controls (thresholds) vs perturbations; b, PPRC1: mean position vs cell-level distribution (65.6% beyond threshold); c, PPRC1-internal severe-vs-non-severe program: cell-cycle modules, damage-group scores, gene-level volcano, GSEA top sets; d, cross-screen reproduction of the PPRC1 module-effect profile (essential vs gwps, Spearman 0.43, n = 294)."),
    # Fig6 caption
    ("**Fig. 6** | sgRNA warning report. a, warning entries per published sgRNA (BCL11A/Casgevy, VEGFA site 1, EMX1, VEGFA site 3; ≤5 mismatches, NGG); b, top warning rows per sgRNA with mean and tail profiles.",
     "**Fig. 6** | Fifteen-sgRNA benchmark. a, predicted off-target sites per published sgRNA (≤3 vs 4–5 mismatches, log scale; colours = literature-fixed experimental classes: low-risk green, mid orange, severe red); b, mean-risk (max n_DEG) vs tail-risk (tail-heavy gene count) among ≤3-mismatch sites, dot size = GUIDE-seq off-target count."),
    # Methods Data
    ("**Data.** Primary: scperturb_gene_ReplogleWeissman2022_K562_essential.h5ad (310,385 cells × 8,563 genes; raw UMI counts; MD5 d8cba17576d1a8afc0f7d71b79cad0f7, matching the official record [2]). Replication: Replogle 2022 RPE1 essential (162,733 cells; processed log1p matrix); Papalexi 2021 eccite-seq (GSE153056; 20,729 cells; perturbation assignment by dominant guide count; NT controls n = 2,386); Norman 2019 (91,205 cells).",
     "**Data.** Primary: scperturb_gene_ReplogleWeissman2022_K562_essential.h5ad (310,385 cells × 8,563 genes; raw UMI counts; MD5 d8cba17576d1a8afc0f7d71b79cad0f7, matching the official record [2]). Genome-wide replication: ReplogleWeissman2022_K562_gwps.h5ad (1,989,578 cells × 8,248 genes; MD5 13db594f8f1d2ccb88fec44a13e414dc, matching the official record; controls: 75,328 non-targeting cells; conditions with ≥100 cells: 7,991). Further replication: Replogle 2022 RPE1 essential (162,733 cells; processed log1p matrix); Papalexi 2021 eccite-seq (GSE153056; 20,729 cells; perturbation assignment by dominant guide count; NT controls n = 2,386); Norman 2019 (91,205 cells); Adamson 2016 harmonized h5ads [2] (10X010 growth 65,337 cells, 10X005 UPR 15,006 cells; controls: negative-control guides 62(mod)/63(mod)/Gal4-4(mod)); Dixit 2016 harmonized h5ad [2] (51,898 cells; controls: INTERGENIC single-guide cells; double-guide and unassigned cells excluded); conditions with <30 cells excluded from interpretation."),
    # Methods 面板基准
    ("**Warning report.** Off-target scan: s42 pipeline (≤5 mismatches, strict NGG, both strands, hg38 no-alt). Gene mapping: GENCODE v47 basic GTF (coding/exon/UTR/promoter±2 kb/intronic/intergenic). Tail service: measured > GNN > kNN > unavailable, with tier thresholds (high: rate95 ≥ 10% or hidden-risk; medium 5–10%; low ≤5%). Report: markdown + JSON.",
     "**Warning report.** Off-target scan: s42 pipeline (≤5 mismatches, strict NGG, both strands, hg38 no-alt). Gene mapping: GENCODE v47 basic GTF (coding/exon/UTR/promoter±2 kb/intronic/intergenic). Tail service: measured > GNN > kNN > unavailable, with tier thresholds (high: rate95 ≥ 10% or hidden-risk; medium 5–10%; low ≤5%). Report: markdown + JSON.\n\n**Fifteen-sgRNA benchmark.** Panel spacers were taken verbatim from the publications (Fu 2013 [13], Fu 2014 [20], Tsai 2015 Table S4 [7], Frangoul 2021 [8], Zuccaro 2020 [21]); experimental labels (low-risk / identified off-targets / measured consequences) were fixed from the literature before running the tool, and GUIDE-seq site counts were computed from Tsai 2015 Table S4 rows re-mapped to hg38. Prediction columns: sequence = sites ≤3 mismatches; mean-risk = ≤3-mismatch sites whose mapped gene has n_DEG ≥ 100; tail-risk = ≤3-mismatch sites whose mapped gene carries a tail-high tier. Known boundaries are reported: truncated 18-nt guides are scored under full-length energetics (sequence similarity over-predicts relative to their measured cleavage reduction [20]); the EYS guide is allele-specific, and its on-target site is absent from the WT reference by design."),
    # 文献 19-21
    ("18. Lee C, Ryu JY. Toward immune virtual cells: an immune-aware benchmark of perturbation-prediction generalization. Brief Bioinform. 2026. PMID 43115049.",
     "18. Lee C, Ryu JY. Toward immune virtual cells: an immune-aware benchmark of perturbation-prediction generalization. Brief Bioinform. 2026. PMID 43115049.\n19. Frangieh CJ, Melms JC, Thakore PI, et al. Multimodal pooled Perturb-CITE-seq screens in patient models define mechanisms of cancer immune evasion. Nat Genet. 2021;53(3):332-341. PMID 33649592.\n20. Fu Y, Sander JD, Reyon D, Cascio VM, Joung JK. Improving CRISPR-Cas nuclease specificity using truncated guide RNAs. Nat Biotechnol. 2014;32(3):279-284. PMID 24463574.\n21. Zuccaro MV, Xu J, Mitchell C, et al. Allele-Specific Chromosome Removal after Cas9 Cleavage in Human Embryos. Cell. 2020;183(6):1650-1664. PMID 33125898."),
]


def main():
    for fn in ["07_NC_manuscript_EN.md", "08_bioRxiv_preprint.md"]:
        p = os.path.join(REP, fn)
        t = open(p, encoding="utf-8").read()
        miss = 0
        for old, new in PAIRS:
            if old in t:
                t = t.replace(old, new)
            elif new in t:
                pass  # 已改
            else:
                miss += 1
                print("[%s] MISS: %s" % (fn, old[:60]))
        open(p, "w", encoding="utf-8").write(t)
        print("[%s] done, misses=%d" % (fn, miss))


if __name__ == "__main__":
    main()
