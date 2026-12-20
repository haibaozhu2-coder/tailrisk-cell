# -*- coding: utf-8 -*-
"""s79_md2docx_with_figs.py — 稿件转 Word 并内嵌全部图片。

用法：python -X utf8 s79_md2docx_with_figs.py <输入.md> <输出.docx> <图目录> <图注文件.md>
图片按固定顺序内嵌于文末 Figures 节（每图一页）。
"""
import re
import sys

from docx import Document
from docx.shared import Inches, Pt

INLINE = re.compile(r"(\*\*.+?\*\*|`[^`]+`)")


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
    while i < len(lines):
        line = lines[i].rstrip()
        if not line.strip():
            i += 1
            continue
        if line.startswith("# "):
            doc.add_heading(line[2:], level=1)
        elif line.startswith("## "):
            doc.add_heading(line[3:], level=2)
        elif line.startswith("### "):
            doc.add_heading(line[4:], level=3)
        elif line.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                t = lines[i].strip()
                if not re.match(r"^\|[\s:\-|]+\|$", t):
                    rows.append([c.strip() for c in t.strip("|").split("|")])
                i += 1
            ncol = max(len(r) for r in rows)
            t = doc.add_table(rows=len(rows), cols=ncol)
            t.style = "Table Grid"
            for ri, row in enumerate(rows):
                for ci, cell in enumerate(row):
                    c = t.cell(ri, ci)
                    c.text = ""
                    p = c.paragraphs[0]
                    add_rich(p, cell)
                    for r in p.runs:
                        r.font.size = Pt(8.5)
        elif line.startswith(">"):
            p = doc.add_paragraph()
            add_rich(p, line.lstrip("> ").strip())
            for r in p.runs:
                r.font.size = Pt(9.5)
        elif re.match(r"^\s*[-*] ", line):
            p = doc.add_paragraph(style="List Bullet")
            add_rich(p, re.sub(r"^\s*[-*] ", "", line))
        elif re.match(r"^\s*\d+\. ", line):
            p = doc.add_paragraph(style="List Number")
            add_rich(p, re.sub(r"^\s*\d+\. ", "", line))
        else:
            p = doc.add_paragraph()
            add_rich(p, line.strip())
        i += 1


def main():
    md_path = sys.argv[1]
    out_path = sys.argv[2]
    fig_dir = sys.argv[3]
    doc = Document()
    style = doc.styles["Normal"]
    style.font.name = "Calibri"
    style.font.size = Pt(10.5)
    convert_md(doc, md_path)

    fig_order = [
        ("fig1a_tail_summary.png", "Fig. 1a | Tail-risk paradigm and hidden-risk atlas overview (severity distributions, tail-fraction histogram, mean x tail scatter)"),
        ("fig1b_pprc1.png", "Fig. 1b | PPRC1: 65.6% of cells beyond the severe-state threshold"),
        ("fig1c_pprc1_deep.png", "Fig. 1c | PPRC1-internal severe-vs-non-severe program (cycle modules, damage groups, volcano, GSEA)"),
        ("fig1d_pprc1_crossscreen.png", "Fig. 1d | Cross-screen reproduction of the PPRC1 module-effect profile (Spearman 0.43)"),
        ("fig2.png", "Fig. 2 | Hidden-risk atlas. a, mean x tail scatter for 1,300 perturbations (hidden quadrant); b, tail-fraction histogram; c, top hidden-risk genes with tail rates; d, enrichment (mitotic spindle/SAC, OR 8.6)."),
        ("fig3.png", "Fig. 3 | Confound defense. a, control max|z| versus G2M/E2F; b, severe-cell cycle-phase positions; c, adjusted versus unadjusted hidden-risk overlap (49/71); d, Papalexi mirror signature and its cycle-composition explanation."),
        ("fig4_severe_signature.png", "Fig. 4 | Severe-state pathway signature (translation/MYC shutdown, apoptosis/stress up) and co-occurrence"),
        ("fig5_prediction.png", "Fig. 5 | Tail-risk prediction: retrieval vs baselines vs four pretrained representations"),
        ("fig6_warning_panel.png", "Fig. 6 | Fifteen-sgRNA benchmark (literature-fixed experimental classes)"),
        ("fig7_atlas_structure.png", "Fig. 7 | The TailRisk-Atlas: four layers from raw data to query services"),
        ("figS1_external_transfer.png", "Fig. S1 | External transfer: K562xAdamson / K562xRPE1 / K562xFrangieh"),
        ("figS2_rpe1_tail.png", "Fig. S2 | RPE1 replication (426 conditions; 9 hidden-risk genes)"),
        ("figS3_norman_tail.png", "Fig. S3 | Norman 2019 (under-powered, reported transparently)"),
    ]
    doc.add_page_break()
    doc.add_heading("Figures", level=1)
    import os
    for fn, cap in fig_order:
        p = os.path.join(fig_dir, fn)
        if not os.path.exists(p):
            continue
        par = doc.add_paragraph()
        par.alignment = 1  # center
        run = par.add_run()
        run.add_picture(p, width=Inches(6.2))
        cap_par = doc.add_paragraph()
        cap_par.alignment = 1
        r = cap_par.add_run(cap)
        r.bold = True
        r.font.size = Pt(9)
        doc.add_page_break()
    doc.save(out_path)
    print("saved with figures:", out_path, "| 图数:", sum(
        1 for fn, _ in fig_order if os.path.exists(os.path.join(fig_dir, fn))))


if __name__ == "__main__":
    main()
