# -*- coding: utf-8 -*-
"""s93_build_demo_bundle.py — 构建 Colab 演示数据包（轻量、自包含）。

内容：
  panel15_validation_table.csv（15 条已发表 sgRNA 独立验证表）
  top_warnings.csv（每条 sgRNA 顶层预警位点 ≤30 行，从 15 份报告 JSON 抽取）
  tail_atlas.csv / gwps_tail_table_with_ndeg.csv（双轨图谱，基因查询用）
  hidden_risk_genes.csv / gwps_hidden_risk.csv
  README.txt
输出：product/demo_bundle.zip
"""
import csv
import json
import os
import shutil
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
REPORTS = os.path.join(ROOT, "product", "reports")
PRODUCT = os.path.join(ROOT, "product")
OUT = os.path.join(PRODUCT, "demo_bundle")

PANEL = [
    ("BCL11A enhancer", "CTAACAGTTGCTTTTATCAC"),
    ("VEGFA site 1", "GGGTGGGGGGAGTTTGCTCC"),
    ("VEGFA site 2 (21nt)", "GACCCCCTCCACCCCGCCTCC"),
    ("VEGFA site 3", "GGTGAGTGAGTGTGTGCGTG"),
    ("EMX1", "GAGTCCGAGCAGAAGAAGAA"),
    ("FANCF", "GGAATCCCTTCTGCAGCACC"),
    ("RNF2", "GTCATCTTAGTCATTACCTG"),
    ("HEK site 4", "GGCACTGCGGCTGGAGGTGG"),
    ("EYS ex34 等位特异", "GTGTGTCTTTCTTCTGTACTG"),
    ("HEK293_sgRNA1", "GGGAAAGACCCAGCATCCGT"),
    ("HEK293_sgRNA2", "GAACACAAAGCATAGACTGC"),
    ("HEK293_sgRNA3", "GGCCCAGACTGAGCACGTGA"),
    ("tru_EMX1 (18nt)", "GTCCGAGCAGAAGAAGAA"),
    ("tru_VEGFA_site1 (18nt)", "GTGGGGGGAGTTTGCTCC"),
    ("tru_VEGFA_site3 (18nt)", "GAGTGAGTGTGTGCGTG"),
]


def main():
    if os.path.exists(OUT):
        shutil.rmtree(OUT)
    os.makedirs(OUT)

    # 独立验证表
    shutil.copy(os.path.join(RES, "panel15_validation_table.csv"), OUT)

    # 顶层预警抽取
    name_of = {sp: nm for nm, sp in PANEL}
    rows = []
    for nm, sp in PANEL:
        js = os.path.join(REPORTS, "warning_%s.json" % sp)
        if not os.path.exists(js):
            continue
        d = json.load(open(js, encoding="utf-8"))
        sites = d["sites"]
        # 打分：有 warning 最优先，其次 tail_rate95，其次 n_DEG
        def key(s):
            w = 0 if s.get("warning") else 1
            r = s.get("tail_rate95")
            r = r if isinstance(r, (int, float)) else -1
            nd = s.get("n_DEG")
            nd = int(nd) if isinstance(nd, (int, float)) or (
                isinstance(nd, str) and nd.isdigit()) else 0
            return (w, -r, -nd)
        top = sorted(sites, key=key)[:30]
        for s in top:
            rows.append(dict(sgRNA=nm, spacer=sp, site=s["site"], mm=s["mm"],
                             gene=s["gene"], region=s["region"],
                             n_DEG=s.get("n_DEG", ""),
                             tail_rate95=s.get("tail_rate95", ""),
                             tail_tier=s.get("tail_tier", ""),
                             warning=s.get("warning", "")))
    with open(os.path.join(OUT, "top_warnings.csv"), "w", newline="",
              encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # 图谱表
    for fn in ["tail_atlas.csv", "gwps_tail_table_with_ndeg.csv",
               "hidden_risk_genes.csv", "gwps_hidden_risk.csv"]:
        p = os.path.join(RES, fn)
        if os.path.exists(p):
            shutil.copy(p, OUT)

    with open(os.path.join(OUT, "README.txt"), "w", encoding="utf-8") as f:
        f.write(
            "TailRisk-Cell demo bundle\n"
            "panel15_validation_table.csv: 15 published sgRNAs, literature-fixed"
            " experimental labels vs predicted sequence/mean/tail columns\n"
            "top_warnings.csv: top warning sites per sgRNA (from full reports)\n"
            "tail_atlas.csv: dual-track profiles, K562 essential (1,300 genes)\n"
            "gwps_tail_table_with_ndeg.csv: genome-wide screen (7,991 conditions)\n"
            "hidden_risk_genes.csv / gwps_hidden_risk.csv: hidden-risk lists\n")

    zip_path = os.path.join(PRODUCT, "demo_bundle.zip")
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as z:
        for root, _, files in os.walk(OUT):
            for fn in files:
                p = os.path.join(root, fn)
                z.write(p, os.path.join("demo_bundle", fn))
    print("[s93] ->", zip_path)


if __name__ == "__main__":
    main()
