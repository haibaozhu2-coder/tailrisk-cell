# -*- coding: utf-8 -*-
"""s81d_panel_report.py — 15 条已发表 sgRNA 独立验证报告（report 10）。

原则（用户要求）：实验结果列完全来自已发表文献（PMID 逐一标注），先于并独立于
本系统预测结果定标；预测列（序列/Mean/Tail）由 s75 报告事后计算。
"""
import csv
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
REP = os.path.join(ROOT, "reports")

INTRO = """# sgRNA 面板独立验证报告：15 条已发表 sgRNA（2026-12-19 收口）

> 把工具演示从 4 条扩展到 15 条已发表 sgRNA，并构建**独立验证表**。
> **口径原则**：表中的"实验结果"列完全来自已发表文献的实测数据
> （GUIDE-seq 位点计数、T7E1 突变频率、临床深测、胚胎编辑后果），
> 先于并独立于本系统预测结果定标；"序列预测/Mean-risk/Tail-risk"三列
> 由 s75 流水线事后计算，不得反向定义实验标签。

## 一、面板设计与文献定标（实验结果列来源）

四类覆盖（用户要求）：

1. **已知低脱靶风险的 sgRNA**：
   - BCL11A 增强子（Casgevy）：223 候选位点（171 计算 + 52 GUIDE-seq）在 4 名供体
     CD34+ HSPC 中 15,188× 深测，**无一检出 ≥0.2% 脱靶编辑**；临床输血独立
     （Frangoul 2021 NEJM, PMID 33283989）。
   - RNF2：GUIDE-seq 表中仅 on-target 行（0 可定位脱靶，Tsai 2015 Table S4）。
   - FANCF：8 个低 reads 位点，无高置信脱靶（Tsai 2015）。
   - tru_EMX1 / tru_VEGFA_site1 / tru_VEGFA_site3（18nt 截短 guide）：
     脱靶突变**最高降 5,000 倍**（Fu 2014 Nat Biotechnol, PMID 24463574）；
     GUIDE-seq 3/10/16 位点。
2. **有明确脱靶位点的 sgRNA**：
   - VEGFA T1/T2/T3（Fu 2013）：GUIDE-seq 21/151/59 位点（Tsai 2015 Table S4
     按 hg38 重定位计数）。
   - EMX1（Fu 2013/Cong 2013）：15 位点，经典 OT-1 chr5:45,359,067（2mm，3123 reads）。
   - HEK site 4（≡ Tsai 2015 HEK293_sgRNA4）：133 位点。
   - HEK293_sgRNA1/2/3：9/2/5 位点。
3. **已有实验报告显示脱靶后果的 sgRNA**：
   - VEGFA T1：U2OS 实测 OT1-3(IGDCC3) 25.7%、OT1-4 9.2%、OT1-11 17.1%
     （T7E1，Fu 2013, PMID 23792628）。
   - VEGFA T2：OT2-24 **62.8% 高于在靶 50.2%**（5 错配位点，Fu 2013）。
   - VEGFA T3：MAX 外显子脱靶 8.9%（Fu 2013 数据再分析）+ GUIDE-seq 3125 reads 再确认。
   - **EYS 外显子34 等位特异 guide（Zuccaro 2020 Cell, PMID 33125898）**：
     人类胚胎 Cas9 切割 → MMEJ → **6 号染色体臂/整条染色体丢失**——
     文献中单条 sgRNA 最严重的实测后果。注：该 guide 以突变等位基因 AGG PAM
     设计，WT 参考基因组无此 PAM，故本系统扫描按 WT 口径（表中注明）。
4. **平均功能影响较低、但潜在尾部风险较高的 sgRNA**：由本系统预测列识别
   （mean 低 + tail 高），见第三节四象限示例。

## 二、预测列口径（表注）

- 序列预测：全基因组 ≤5 错配扫描（NGG 严格、双链、hg38_noalt）；
  n_sites3 = ≤3 错配位点数；n_sites0 = 0 错配位点数。
- Mean-risk：≤3 错配位点中映射基因 n_DEG≥100 的位点数（L1 实测均值后果）；max_nDEG。
- Tail-risk：≤3 错配位点中 tail_tier="高"（rate95≥10% 或隐藏风险基因）的位点数；
  max_rate95。均值/尾部口径限定 ≤3mm 的理由：4–5mm 位点海量且多为噪声。
- 标签阈值：seq 低≤10 / 中11–50 / 高>50（≤3mm 位点）；
  mean 低=0 / 中=1–2 / 高≥3（≤3mm 位点中 n_DEG≥100 者）；tail 低=0 / 中=仅中层 / 高≥1（≤3mm 位点）。
- 口径说明：均值/尾部命中仅统计 ≤3 错配位点（生物学相关层）；4–5mm 位点海量且多为噪声。
- 已知边界：①18nt 截短 guide（tru_ 系列）的结合动力学与 20nt 全长度不同
  （Fu 2014：切割效率最高降 5,000×），本系统扫描按 20nt 全长度口径，序列维对
  tru_ 系列系统性高估——恰与文献实测一致（序列相似≠切割）；②EYS 等位特异
  guide 的 on-target 在 WT 参考基因组无对应 NGG PAM（设计如此），表中 0mm=0。

"""


def main():
    df = pd.read_csv(os.path.join(RES, "panel15_validation_table.csv"),
                     encoding="utf-8-sig")
    md = [INTRO]
    md.append("## 三、独立验证表（15 条，实验结果列=文献实测）\n")
    md.append("| sgRNA | spacer | GUIDE-seq 实测脱靶 | 序列预测 ≤3mm/≤5mm | "
              "Mean-risk 命中/max_nDEG | Tail-risk 命中/max_rate | "
              "实验结果（文献） | PMID |")
    md.append("|---|---|---|---|---|---|---|")
    for _, r in df.iterrows():
        g = "—" if pd.isna(r["guide_seq_ot"]) else int(r["guide_seq_ot"])
        md.append("| %s | `%s` | %s | %d/%d | %d/%d | %d/%s | %s | %s |" % (
            r["sgRNA"], r["spacer"], g, r["n_sites3"], r["n_sites5"],
            r["n_mean_hits"], r["max_nDEG"], r["n_tail_hits"],
            r["max_rate95"], r["exp_label"], r["pmid"]))
    md.append("")
    md.append("实验依据明细：" + "\n".join(
        "- %s: %s（%s）" % (r["sgRNA"], r["exp_evidence"], r["source"])
        for _, r in df.iterrows()))
    quad_rows = []
    for pat in [("低", "低", "低"), ("高", "低", "高"), ("高", "高", "高"),
                ("中", "低", "低")]:
        cand = df[(df["seq_lab"] == pat[0]) & (df["mean_lab"] == pat[1]) &
                  (df["tail_lab"] == pat[2])]
        if len(cand):
            rep = "、".join(cand["sgRNA"].tolist())
            expl = "；".join(sorted(set(cand["exp_label"].tolist())))
        else:
            rep = "（面板内无此行）"
            expl = "—"
        quad_rows.append("| %s | %s | %s | %s | %s |" %
                         (pat[0], pat[1], pat[2], rep, expl))
    md.append("""
## 四、四象限示例（预测列组合 vs 实验列独立定标）

| 序列预测 | Mean-risk | Tail-risk | 面板内代表 | 实验标签 |
|---|---|---|---|---|
%s

（代表行按预测列实测值选取，列出全部命中；实验标签来自文献保持不变，绝不按预测反推。）

注：\"高序列/低均值/高尾部\"象限在已发表面板中为空——该组合对应\"脱靶位点落在
隐藏风险基因上\"的情景；面板内最接近者为 VEGFA site 3（高/中/中，MAX 案例）。
该象限空位本身如实保留，不强行填充。
""" % "\n".join(quad_rows))
    with open(os.path.join(REP, "10_sgRNA面板独立验证报告.md"), "w",
              encoding="utf-8") as f:
        f.write("".join(md))
    print("[s81d] ->", os.path.join(REP, "10_sgRNA面板独立验证报告.md"))


if __name__ == "__main__":
    main()
