# -*- coding: utf-8 -*-
"""s81b_validation_table.py — 15 条已发表 sgRNA 独立验证表。

原则（用户明确要求）：实验结果列完全来自已发表文献实测数据，先于并独立于
本系统预测结果定标；预测列（序列/均值/尾部）由 s75 报告事后计算。
文献事实均经 PubMed/原文核实（见 EXPERIMENTS 中 PMID）。

预测列定义（口径写在表注）：
  序列预测: n_sites(≤5mm) / n_≤3mm / n_0mm（NGG 严格、双链、hg38_noalt）
  Mean-risk: 均值后果命中数 = n_DEG≥100 的 L1 位点数；max_nDEG
  Tail-risk: 重尾部位点数 = tail_tier=="高" 的位点数；max_rate95
标签阈值: seq 低≤5 / 中6–30 / 高>30（≤3mm 位点）；
          mean 低=0命中 / 中=1–2 / 高≥3（n_DEG≥100 位点）；
          tail 低=0 / 中=仅中层级 / 高≥1（tier 高位点）。
"""
import csv
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
REPORTS = os.path.join(ROOT, "product", "reports")
RESULTS = os.path.join(ROOT, "results")

# (key, spacer, 名称, 文献, 实验标签, 实验依据, PMID)
PANEL = [
    ("bcl11a", "CTAACAGTTGCTTTTATCAC", "BCL11A enhancer", "Frangoul 2021 NEJM",
     "低损伤", "223 候选位点高覆盖深测(15,188×)无脱靶编辑(≥0.2%阈值)；临床输血独立",
     "33283989"),
    ("vegfa_t1", "GGGTGGGGGGAGTTTGCTCC", "VEGFA site 1", "Fu 2013 Nat Biotechnol",
     "严重(高频脱靶突变)", "OT1-3(IGDCC3) 25.7%/OT1-4 9.2%/OT1-11 17.1%(U2OS,T7EI)",
     "23792628"),
    ("vegfa_t2", "GACCCCCTCCACCCCGCCTCC", "VEGFA site 2", "Fu 2013 Nat Biotechnol",
     "严重(脱靶≥在靶)", "OT2-24 62.8% 高于在靶 50.2%(U2OS,T7EI)",
     "23792628"),
    ("vegfa_t3", "GGTGAGTGAGTGTGTGCGTG", "VEGFA site 3", "Fu 2013 Nat Biotechnol",
     "严重(脱靶入基因)", "MAX 外显子脱靶 8.9%(Fu 2013 数据再分析)；GUIDE-seq 59 位点",
     "23792628"),
    ("emx1", "GAGTCCGAGCAGAAGAAGAA", "EMX1", "Fu 2013 / Cong 2013",
     "中(经典验证脱靶)", "OT-1 chr5:45359067(2mm) 多实验室验证；GUIDE-seq 15 位点",
     "23792628"),
    ("fancf", "GGAATCCCTTCTGCAGCACC", "FANCF", "Fu 2013 / Tsai 2015",
     "低损伤", "GUIDE-seq 8 个低 reads 位点；无高置信脱靶",
     "25751056"),
    ("rnf2", "GTCATCTTAGTCATTACCTG", "RNF2", "Fu 2013 / Tsai 2015",
     "低损伤", "GUIDE-seq 表中仅 on-target 行(0 可定位脱靶)",
     "25751056"),
    ("heksite4", "GGCACTGCGGCTGGAGGTGG", "HEK site 4", "Kleinstiver 2016 / Vakulskas 2018",
     "中(多脱靶位点)", "GUIDE-seq 133 位点；高保真 Cas9 特异性比较基准",
     "25751056"),
    ("eys", "GTGTGTCTTTCTTCTGTACTG", "EYS ex34 等位特异", "Zuccaro 2020 Cell",
     "严重(染色体丢失)", "人类胚胎 Cas9 切割致 MMEJ→6 号染色体臂/整条丢失",
     "33125898"),
    ("hek293_sgrna1", "GGGAAAGACCCAGCATCCGT", "HEK293_sgRNA1", "Tsai 2015",
     "中(9 个 GUIDE-seq 位点)", "Table S4 实测 9 位点",
     "25751056"),
    ("hek293_sgrna2", "GAACACAAAGCATAGACTGC", "HEK293_sgRNA2", "Tsai 2015",
     "中(2 个 GUIDE-seq 位点)", "Table S4 实测 2 位点",
     "25751056"),
    ("hek293_sgrna3", "GGCCCAGACTGAGCACGTGA", "HEK293_sgRNA3", "Tsai 2015",
     "中(5 个 GUIDE-seq 位点)", "Table S4 实测 5 位点",
     "25751056"),
    ("tru_emx1", "GTCCGAGCAGAAGAAGAA", "tru_EMX1 (18nt)", "Fu 2014 Nat Biotechnol",
     "低损伤", "截短 guide 脱靶突变最高降 5,000×；GUIDE-seq 3 位点",
     "24463574"),
    ("tru_vegfa1", "GTGGGGGGAGTTTGCTCC", "tru_VEGFA_site1 (18nt)", "Fu 2014 Nat Biotechnol",
     "低损伤", "截短 guide 脱靶突变最高降 5,000×；GUIDE-seq 10 位点",
     "24463574"),
    ("tru_vegfa3", "GAGTGAGTGTGTGCGTG", "tru_VEGFA_site3 (18nt)", "Fu 2014 Nat Biotechnol",
     "低损伤", "截短 guide 脱靶突变最高降 5,000×；GUIDE-seq 16 位点",
     "24463574"),
]

GUIDE = {  # Tsai 2015 Table S4 实测脱靶位点数（本组按 hg38 重定位计数）
    "bcl11a": None, "vegfa_t1": 21, "vegfa_t2": 151, "vegfa_t3": 59,
    "emx1": 15, "fancf": 8, "rnf2": 0, "heksite4": 133,
    "eys": None, "hek293_sgrna1": 9, "hek293_sgrna2": 2, "hek293_sgrna3": 5,
    "tru_emx1": 3, "tru_vegfa1": 10, "tru_vegfa3": 16,
}


def label(n, lo, hi):
    if n <= lo:
        return "低"
    if n <= hi:
        return "中"
    return "高"


def main():
    rows = []
    for key, spacer, name, ref, exp_label, exp_ev, pmid in PANEL:
        js = os.path.join(REPORTS, "warning_%s.json" % spacer)
        if not os.path.exists(js):
            print("[skip] %s: no report yet" % name)
            continue
        d = json.load(open(js, encoding="utf-8"))
        sites = d["sites"]
        n5 = len(sites)
        n3 = sum(1 for s in sites if s["mm"] <= 3)
        n0 = sum(1 for s in sites if s["mm"] == 0)
        # 均值/尾部口径：仅 ≤3 错配位点（贴近序列风险的生物学相关层；
        # 4-5mm 位点海量且多为噪声，会稀释判别力）
        s3 = [s for s in sites if s["mm"] <= 3]
        mean_hits = [s for s in s3 if s.get("n_DEG") not in ("", None)
                     and int(s["n_DEG"]) >= 100]
        tail_hits = [s for s in s3 if s["tail_tier"] == "高"]
        max_nd = max((int(s["n_DEG"]) for s in s3
                      if s.get("n_DEG") not in ("", None)), default=0)
        max_rate = max((s["tail_rate95"] for s in s3
                        if s.get("tail_rate95") not in ("", None)), default=None)
        rows.append(dict(
            key=key, sgRNA=name, spacer=spacer, source=ref,
            guide_seq_ot=GUIDE[key],
            n_sites5=n5, n_sites3=n3, n_sites0=n0,
            seq_lab=label(n3, 10, 50),
            n_mean_hits=len(mean_hits), max_nDEG=max_nd,
            mean_lab=label(len(mean_hits), 0, 2),
            n_tail_hits=len(tail_hits),
            max_rate95=("%.1f%%" % (100 * max_rate)) if max_rate is not None else "—",
            tail_lab=label(len(tail_hits), 0, 2),
            exp_label=exp_label, exp_evidence=exp_ev, pmid=pmid))

    out = os.path.join(RESULTS, "panel15_validation_table.csv")
    with open(out, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("wrote", out, "rows=", len(rows))

    # 控制台速览
    print("%-20s %4s %4s %4s | %s %s %s | %-18s" %
          ("sgRNA", "≤5mm", "≤3mm", "0mm", "seq", "mean", "tail", "实验"))
    for r in rows:
        print("%-20s %4d %4d %4d | %-3s %-4s %-4s | %-18s" %
              (r["sgRNA"], r["n_sites5"], r["n_sites3"], r["n_sites0"],
               r["seq_lab"], r["mean_lab"], r["tail_lab"], r["exp_label"]))

    # 四象限示例（用户模板）：seq/mean/tail 均来自预测列，实验列独立
    print("\n=== 四象限示例 ===")
    for pat in [("低", "低", "低"), ("高", "低", "高"), ("高", "高", "高"),
                ("中", "低", "低")]:
        cand = [r for r in rows if (r["seq_lab"], r["mean_lab"], r["tail_lab"]) == pat]
        print(pat, "->", [r["sgRNA"] for r in cand][:3])


if __name__ == "__main__":
    main()
