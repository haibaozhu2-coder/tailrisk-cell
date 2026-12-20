# -*- coding: utf-8 -*-
"""s78_package_submission.py — 投稿包打包：md→HTML→PDF + D 盘组装。

产出（D:\虚拟细胞\尾部风险项目\投稿包\）：
  01_bioRxiv预印本\manuscript\preprint_main.pdf + supplementary\
  02_NC投稿\manuscript\main.pdf、figures\（9 图）、supplementary\、source_data\、
              compliance\（Reporting Summary 占位 + 自查清单）
"""
import html
import os
import re
import shutil
import subprocess

ROOT = r"C:\Users\祝海宝\Desktop\vscode\虚拟细胞\尾部风险项目"
REPORTS = os.path.join(ROOT, "reports")
FIG = os.path.join(ROOT, "figures")
RES = os.path.join(ROOT, "results")
PRODUCT = os.path.join(ROOT, "product")
DST = r"D:\虚拟细胞\尾部风险项目\投稿包"
BIO = os.path.join(DST, "01_bioRxiv预印本")
NC = os.path.join(DST, "02_NC投稿")


def md2html(text):
    out = []
    in_table = False
    for line in text.splitlines():
        s = line.rstrip()
        if s.startswith("|") and s.endswith("|"):
            cells = [c.strip() for c in s.strip("|").split("|")]
            if all(re.fullmatch(r":?-{2,}:?", c) for c in cells):
                continue
            row = "".join("<td>%s</td>" % html.escape(c) for c in cells)
            if not in_table:
                out.append("<table border='1' cellspacing='0' cellpadding='3'>")
                in_table = True
            out.append("<tr>%s</tr>" % row)
            continue
        if in_table:
            out.append("</table>")
            in_table = False
        if s.startswith("# "):
            out.append("<h1>%s</h1>" % html.escape(s[2:]))
        elif s.startswith("## "):
            out.append("<h2>%s</h2>" % html.escape(s[3:]))
        elif s.startswith("### "):
            out.append("<h3>%s</h3>" % html.escape(s[4:]))
        elif s.startswith("> "):
            out.append("<blockquote>%s</blockquote>" % html.escape(s[2:]))
        elif s.startswith("- "):
            out.append("<li>%s</li>" % html.escape(s[2:]))
        elif re.match(r"^\d+\. ", s):
            out.append("<li>%s</li>" % html.escape(s))
        elif s.strip():
            out.append("<p>%s</p>" % html.escape(s))
    if in_table:
        out.append("</table>")
    body = "\n".join(out)
    return ("<!DOCTYPE html><html><head><meta charset='utf-8'>"
            "<style>body{font-family:Georgia,serif;font-size:10.5pt;"
            "line-height:1.5;margin:40px} table{border-collapse:collapse;"
            "font-size:9pt} td{padding:3px 6px}</style></head><body>"
            + body + "</body></html>")


def to_pdf(md_path, pdf_path):
    text = open(md_path, encoding="utf-8").read()
    html_path = pdf_path.replace(".pdf", ".html")
    open(html_path, "w", encoding="utf-8").write(md2html(text))
    subprocess.run([r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe", "--headless", "--disable-gpu",
                    "--print-to-pdf=" + pdf_path,
                    "file:///" + html_path.replace("\\", "/")],
                   capture_output=True, timeout=300)
    ok = os.path.exists(pdf_path)
    print("PDF %s -> %s (%s)" % (os.path.basename(md_path), pdf_path,
                                 "OK" if ok else "FAIL"))
    return ok


def main():
    os.makedirs(os.path.join(BIO, "manuscript"), exist_ok=True)
    os.makedirs(os.path.join(BIO, "supplementary"), exist_ok=True)
    os.makedirs(os.path.join(BIO, "figures"), exist_ok=True)
    os.makedirs(os.path.join(NC, "manuscript"), exist_ok=True)
    os.makedirs(os.path.join(NC, "figures"), exist_ok=True)
    os.makedirs(os.path.join(NC, "supplementary"), exist_ok=True)
    os.makedirs(os.path.join(NC, "source_data"), exist_ok=True)
    os.makedirs(os.path.join(NC, "compliance"), exist_ok=True)

    # bioRxiv 版（06 稿 + 预印本抬头）
    src = open(os.path.join(REPORTS, "06_研究文章_manuscript_EN.md"),
               encoding="utf-8").read()
    AUTHORS = (
        "**Wenjie Cai**\u00b9*, **Lu Zeng**\u00b2*, **Wenjing Yang**\u00b2*, "
        "**Bing Xiao**\u00b2, **Yumei Huang**\u00b2, **Tingting Huang**\u00b2, "
        "**Xinyue Yu**\u00b2, **Guangbiao Zhou**\u00b3, **Li Chen**\u2074, "
        "**Haibao Zhu**\u00b2,\u2075,\u2076#\n\n"
        "\u00b9Department of Radiation Oncology, First Hospital of Quanzhou "
        "Affiliated to Fujian Medical University, Quanzhou, Fujian, China.\n"
        "\u00b2Department of Biology, College of Science, Shantou University, "
        "Shantou, Guangdong, China.\n"
        "\u00b3Shantou Customs Technology Center, Shantou, Guangdong, China.\n"
        "\u2074Shantou International Travel Health Center, Shantou, Guangdong, "
        "China.\n"
        "\u2075Guangdong Provincial Key Laboratory of Marine Biotechnology, "
        "Shantou University, Shantou, Guangdong, China.\n"
        "\u2076Shantou Key Laboratory of Marine Microbial Resources and "
        "Interactions with Environment, Shantou University, Shantou, "
        "Guangdong, China.\n\n"
        "*Co-first author. #Corresponding author: Prof. Haibao Zhu "
        "(zhuhaibao@stu.edu.cn)")
    preprint = ("# Hidden severe-response tails in single-cell perturbation atlases: "
                "a measured tail-risk dimension for perturbation consequence and CRISPR safety\n\n"
                "**bioRxiv preprint** \u2014 " + AUTHORS + "\n\n"
                "Preprint DOI: 【待分配】\n\n---\n\n") + src.split("## Abstract")[1]
    bio_md = os.path.join(REPORTS, "08_bioRxiv_preprint.md")
    open(bio_md, "w", encoding="utf-8").write(preprint)
    # 内嵌全部图（图注与稿件图注节对应）
    fig_order = [
        ("fig1a_tail_summary.png", "Fig. 1a | Tail-risk paradigm and hidden-risk atlas overview"),
        ("fig1b_pprc1.png", "Fig. 1b | PPRC1 cell-level severity distribution"),
        ("fig1c_pprc1_deep.png", "Fig. 1c | PPRC1-internal severe-vs-non-severe program (cycle modules, damage groups, volcano, GSEA)"),
        ("fig1d_pprc1_crossscreen.png", "Fig. 1d | Cross-screen reproduction of the PPRC1 module-effect profile (Spearman 0.43)"),
        ("fig2_enrichment.png", "Fig. 2 | Hidden-risk genes: functional enrichment (top 12)"),
        ("fig3a-b_cycle.png", "Fig. 3a-b | Cell-cycle confound analysis"),
        ("fig4_severe_signature.png", "Fig. 4 | Severe-state pathway signature and co-occurrence"),
        ("fig5_prediction.png", "Fig. 5 | Tail-risk prediction: retrieval vs baselines vs pretrained representations"),
        ("fig6_warning_panel.png", "Fig. 6 | Fifteen-sgRNA benchmark (literature-fixed experimental classes)"),
        ("fig7_atlas_structure.png", "Fig. 7 | The TailRisk-Atlas: four layers from raw data to query services"),
        ("figS1_external_transfer.png", "Fig. S1 | External transfer: K562xAdamson / K562xRPE1 / K562xFrangieh"),
        ("figS2_rpe1_tail.png", "Fig. S2 | RPE1 replication"),
        ("figS3_norman_tail.png", "Fig. S3 | Norman 2019 (under-powered, reported transparently)"),
    ]
    html_src = md2html(preprint)  # 全文重新渲染（避免旧 HTML 中残留旧图）
    figs_html = "<h2>Figures</h2>\n"
    for fn, cap in fig_order:
        fp = os.path.join(FIG, fn)
        if os.path.exists(fp):
            figs_html += ('<p style="page-break-before:always"><b>%s</b><br>'
                          '<img src="file:///%s" width="95%%"/></p>\n'
                          % (cap, fp.replace("\\", "/")))
    html_src = html_src.replace("</body>", figs_html + "</body>")
    open(os.path.join(BIO, "manuscript", "preprint_main.html"), "w",
         encoding="utf-8").write(html_src)
    subprocess.run([r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
                    "--headless", "--disable-gpu",
                    "--print-to-pdf=" + os.path.join(BIO, "manuscript", "preprint_main.pdf"),
                    "file:///" + os.path.join(BIO, "manuscript", "preprint_main.html").replace("\\", "/")],
                   capture_output=True, timeout=300)
    print("bioRxiv PDF（内嵌图）:", os.path.exists(
        os.path.join(BIO, "manuscript", "preprint_main.pdf")))

    # 图也单独拷贝到 bioRxiv figures/
    for f in sorted(os.listdir(FIG)):
        if f.endswith(".png"):
            shutil.copy(os.path.join(FIG, f), os.path.join(BIO, "figures", f))

    # NC 版
    to_pdf(os.path.join(REPORTS, "07_NC_manuscript_EN.md"),
           os.path.join(NC, "manuscript", "main_manuscript.pdf"))

    # 图
    for f in sorted(os.listdir(FIG)):
        if f.endswith(".png"):
            shutil.copy(os.path.join(FIG, f), os.path.join(NC, "figures", f))

    # 补充材料（图谱表 + 跨数据集表 + 剂量反应 + 富集 + 面板/外部验证/PPRC1/gwps）
    supp_tables = ["tail_atlas.csv", "hidden_risk_genes.csv",
                   "hidden_risk_after_cycle_adjust.csv", "severe_signature.csv",
                   "dose_response.csv", "enrichment_hidden.csv",
                   "rpe1_tail_table.csv", "rpe1_hidden_risk_genes.csv",
                   "norman_tail_table.csv", "papalexi_tail_table.csv",
                   "panel15_validation_table.csv",
                   "external_gene_matrix.csv", "external_datasets_summary.csv",
                   "frangieh_mosaic.csv", "p0_crossline.csv",
                   "adamson_growth_tail_table.csv",
                   "adamson_upr_tail_table.csv", "dixit2016_tail_table.csv",
                   "gwps_tail_table_with_ndeg.csv", "gwps_hidden_risk.csv",
                   "pprc1_deep_summary.csv", "pprc1_module_d.csv",
                   "pprc1_severe_vs_norm_genes.csv", "pprc1_gsea.csv",
                   "pprc1_gwps_module_d.csv", "pprc1_gwps_validation.csv"]
    for f in supp_tables:
        src_p = os.path.join(RES, f)
        if os.path.exists(src_p):
            shutil.copy(src_p, os.path.join(NC, "supplementary", "Table_" + f))
            shutil.copy(src_p, os.path.join(BIO, "supplementary", f))

    # Source Data（Fig 1/2/5/6/S1 底层数据）
    for fig, files in {"Fig1": ["percell_scores.npz", "pprc1_module_d.csv",
                                "pprc1_gwps_module_d.csv"],
                       "Fig2": ["tail_atlas.csv"],
                       "Fig5": ["s67a_baselines.npz", "s67b_gnn_preds.npz",
                                "s68a_scgpt_preds.npz", "s72_gears_preds.npz",
                                "s73_lingshu_preds.npz"],
                       "Fig6": ["panel15_validation_table.csv"],
                       "FigS1": ["external_gene_matrix.csv",
                                 "adamson_growth_tail_table.csv",
                                 "rpe1_tail_table.csv",
                                 "frangieh_mosaic.csv"]}.items():
        for f in files:
            p = os.path.join(RES, f)
            if os.path.exists(p):
                shutil.copy(p, os.path.join(NC, "source_data", fig + "_" + f))

    # 合规文件（Reporting Summary 与自查清单占位）
    comp = os.path.join(NC, "compliance", "Reporting_Summary_draft.md")
    open(comp, "w", encoding="utf-8").write(
        "# NC Reporting Summary（草稿，投稿系统内在线填写）\n\n"
        "- 数据：全部为已公开数据集（Replogle 2022 essential/gwps/RPE1、"
        "Adamson 2016、Dixit 2016、Papalexi 2021、Norman 2019、Frangieh 2021，"
        "harmonized 版经 zenodo 7041849 MD5 校验），无新实验数据；\n"
        "- 统计：Fisher 精确检验（单侧）、Spearman、Mann-Whitney、二项 z、"
        "5 折留出、BH 校正；阈值与多重校正详见 Methods；\n"
        "- 代码：随文发布（GitHub 仓库待建，URL 投稿前填）；随机种子 42 全程固定；\n"
        "- 图：7 主图（Fig 1 含 4 面板）+ 3 补充图 + 补充表 S1–S9；"
        "Source Data 见 source_data/ 目录。\n")

    # 图谱产品说明（两包都放）
    shutil.copy(os.path.join(PRODUCT, "atlas", "README.md"),
                os.path.join(NC, "supplementary", "Atlas_schema_README.md"))
    shutil.copy(os.path.join(PRODUCT, "atlas", "README.md"),
                os.path.join(BIO, "supplementary", "Atlas_schema_README.md"))

    # Cover letters
    cl = open(os.path.join(REPORTS, "08_cover_letters.md"), encoding="utf-8")
    cltxt = cl.read()
    open(os.path.join(BIO, "manuscript", "cover_letter.txt"), "w",
         encoding="utf-8").write(cltxt.split("## B.")[0])
    open(os.path.join(NC, "manuscript", "cover_letter.txt"), "w",
         encoding="utf-8").write("# " + cltxt.split("## B.")[1])
    print("打包完成。")
    for root, dirs, files in os.walk(DST):
        level = root.replace(DST, "").count(os.sep)
        print("  " * level + os.path.basename(root) + "/")
        for f in files:
            print("  " * (level + 1) + f)


if __name__ == "__main__":
    main()
