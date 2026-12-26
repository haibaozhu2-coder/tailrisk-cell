# -*- coding: utf-8 -*-
"""m11_md2docx.py — nc_tailrisk 手稿 v1.0 → docx（内嵌 8 新主图）。

复用 s79 的 md 转换逻辑；图清单与图注改用 v1.0 的 8 主图。
用法: python -X utf8 m11_md2docx.py <md> <docx> <图目录>
"""
import os
import re
import sys

from docx import Document
from docx.shared import Inches, Pt

INLINE = re.compile(r"(\*\*.+?\*\*|`[^`]+`)")
FIG_DIR = None


def add_rich(par, text):
    for part in INLINE.split(text):
        if not part:
            continue
        if part.startswith("**") and part.endswith("**"):
            r = par.add_run(part[2:-2])
            r.bold = True
        elif part.startswith("`") and part.endswith("`"):
            r = par.add_run(part[1:-1])
            r.font.name = "Consolas"
            r.font.size = Pt(9.5)
        else:
            par.add_run(part)


def convert_md(doc, md_path):
    lines = open(md_path, encoding="utf-8").read().splitlines()
    i = 0
    in_table = False
    table_rows = []
    while i < len(lines):
        line = lines[i].rstrip()
        if not line.strip():
            in_table = False
            i += 1
            continue
        if line.startswith("# "):
            doc.add_heading(line[2:], level=1)
        elif line.startswith("## "):
            doc.add_heading(line[3:], level=2)
        elif line.startswith("### "):
            doc.add_heading(line[4:], level=3)
        elif line.startswith("|"):
            row = [c.strip() for c in line.strip("|").split("|")]
            if all(re.fullmatch(r":?-{3,}:?", c) for c in row if c.strip()):
                i += 1
                continue
            if not in_table:
                in_table = True
                table_rows = []
            table_rows.append(row)
            if i + 1 >= len(lines) or not lines[i + 1].lstrip().startswith("|"):
                ncol = max(len(r) for r in table_rows)
                t = doc.add_table(rows=len(table_rows), cols=ncol)
                t.style = "Table Grid"
                for ri, row in enumerate(table_rows):
                    for ci in range(ncol):
                        cell = t.cell(ri, ci)
                        cell.text = row[ci] if ci < len(row) else ""
                table_rows = []
                in_table = False
        elif line.startswith("> "):
            p = doc.add_paragraph(line[2:])
            p.style = doc.styles["Intense Quote"] if \
                "Intense Quote" in [s.name for s in doc.styles] else p.style
        elif line.startswith("- "):
            doc.add_paragraph(line[2:], style="List Bullet")
        elif re.match(r"^\d+\.\s", line):
            doc.add_paragraph(line, style="List Number")
        else:
            add_rich(doc.add_paragraph(), line)
        i += 1


def main():
    md_path, out_path = sys.argv[1], sys.argv[2]
    fig_dir = sys.argv[3]
    doc = Document()
    style = doc.styles["Normal"]
    style.font.name = "Calibri"
    style.font.size = Pt(10.5)
    convert_md(doc, md_path)

    fig_order = [
        ("Fig1.png", "Fig. 1 | Tail-risk framework and calibration. a, severity-score distribution of controls vs perturbed cells (95th/99th percentiles 9.43/14.13); b, cross-fit control calibration, five scoring methods (nominal 5/2.5/1%); c, PPRC1 per-cell distribution (65.6% beyond threshold); d, minimal detectable tail excess vs cell count (2.25x at n=100, 80% power)."),
        ("Fig2.png", "Fig. 2 | Mean-tail decoupling and the hidden-risk atlas. a, n_DEG vs tail rate95 for 1,299 perturbations (hidden quadrant); b, n_DEG/cell-matched pairs (64/71; paired excess +0.087, Wilcoxon P=3.5e-12); c, top-12 hidden-risk genes with beta-binomial 95% CIs; d, FDR-corrected enrichment (six sets, all SAC/kinetochore/COPI)."),
        ("Fig3.png", "Fig. 3 | Independent biological validation. a, severe-state signature (top-10 pathway Cohen's d); b, cycle adjustment (r=0.84; 49/71 survive; 57-gene adjusted list); c, TF-activity differences, independent reference-library source (top-12 FDR-significant TFs, MXI1 leading); d, adverse-state profiles (seven damage classes) for top-20 hidden-risk genes."),
        ("Fig4.png", "Fig. 4 | Cross-dataset replication and context dependence. a, tail-heavy condition counts across seven datasets; b, K562 essential x K562 gwps (r=0.66, n=1,297); c, K562 x RPE1 (r=0.38; 0.47 at n>=140); d, random-effects meta-analysis: top-8 cross-dataset consistent genes (SPC25, NDC80 complex, I2=0)."),
        ("Fig5.png", "Fig. 5 | Virtual-cell fair comparison and the LFC bridge. a, unified 20-arm comparison (held-out Spearman, 95% CIs); b, delta-Spearman vs kNN retrieval for LFC-based arms (pretrained hybrids add no increment); c, signature substitution (measured vs GEARS-predicted vs trivial signatures, n=82); d, gene-prior arms: GO structure (0.40) vs pretrained embeddings (<=0.26) vs random (-0.03)."),
        ("Fig6.png", "Fig. 6 | Retrieval validation. a, four-level independent validation (L0 0.73; L1 split cells 0.60; L3 batches 0.70; L4 K562->RPE1 0.43); b, ablations; c, calibration (predicted vs observed bins); d, transfer boundary: cross-line transfer works, independent-guide transfer does not (L2 r=-0.03, n=102)."),
        ("Fig7.png", "Fig. 7 | Guide-level heterogeneity. a, guide coverage (2,273 guides); b, variance decomposition: between-guide mean square equals between-gene (ICC=0, 38 multi-guide genes); c, within-gene guide-pair tail-rate differences (top-12); d, guide knockdown depth vs tail rate (r=-0.17)."),
        ("Fig8.png", "Fig. 8 | Incremental functional risk value and evidence grading. a, M1-M4 feature-ladder AUROCs, three independent phenotypes; b, delta-AUROC (M4 vs M2) 95% CIs - significant for the apoptosis/stress phenotype; c, evidence tiers in the 1,299-gene risk atlas (STRONG 372 / MODERATE 118 / WEAK 809); d, example graded reports (PPRC1 E1+E2; NDC80 E1; BCAR1 E1)."),
    ]
    doc.add_page_break()
    doc.add_heading("Figures", level=1)
    n = 0
    for fn, cap in fig_order:
        p = os.path.join(fig_dir, fn)
        if not os.path.exists(p):
            continue
        par = doc.add_paragraph()
        par.alignment = 1
        par.add_run().add_picture(p, width=Inches(6.4))
        cap_par = doc.add_paragraph()
        cap_par.alignment = 1
        r = cap_par.add_run(cap)
        r.bold = True
        r.font.size = Pt(8.5)
        doc.add_page_break()
        n += 1
    doc.save(out_path)
    print("saved:", out_path, "| 图数:", n)


if __name__ == "__main__":
    main()
