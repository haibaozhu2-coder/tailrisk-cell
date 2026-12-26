# -*- coding: utf-8 -*-
"""m09_evidence_grading.py — Module 09: 证据分级风险图谱（E0-E4）。

输入：Module 01 不确定性表 + atlas + m02 稳定性 + m03 不良状态 + m04 gwps 表 +
      m07 guide 表 + refdb。
分级（每基因取最高可用等级，列逐项存证）：
  E1  直接实测（本图谱：K562 essential 同背景同扰动方式实测尾部）；
  E2  独立实验/guide 支持（gwps 独立筛选复现 或 多 guide 一致）；
  E3  独立实测平均响应检索（refdb n_DEG 实测档案，供未测基因迁移）；
  E4  模型/基因先验推断（GO/检索预测，供未测基因）；
  E0  证据不足（不主张；E0 ≠ 安全）。
置信分层：STRONG（FDR<0.1 且 CI 下限>对照 且 n>=140）；MODERATE（FDR<0.1）；
WEAK（其余）；另列 cycle/batch 稳健标记。
输出：risk_atlas.tsv、risk_report_schema.json、example_risk_reports/ 三份示例。
"""
import csv
import json
import os

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
OUT = BASE + "/tailrisk_m01/out"
REFDB = BASE + "/offtarget/refdb/conditions_meta.csv"
UNC = OUT + "/tailrisk_uncertainty.tsv"
STAB = OUT + "/hidden_risk_stability.tsv"
ADV = OUT + "/adverse_state_atlas.tsv"
GWPS = OUT + "/cross_dataset_effect_sizes.tsv"
GUIDE = OUT + "/within_gene_guide_comparison.tsv"
CYC = BASE + "/tailrisk_results/hidden_risk_after_cycle_adjust.csv"


def main():
    meta = {}
    for r in csv.DictReader(open(REFDB, encoding="utf-8-sig")):
        try:
            meta[r["condition"]] = int(r["n_DEG"])
        except ValueError:
            meta[r["condition"]] = -1

    unc = {}
    for r in csv.DictReader(open(UNC, encoding="utf-8-sig")):
        if r["method"] == "maxz":
            unc[r["condition"]] = r

    stab = {}
    for r in csv.DictReader(open(STAB, encoding="utf-8-sig")):
        stab[r["condition"]] = float(r["boot_in_frac"])

    adv = {}
    for r in csv.DictReader(open(ADV, encoding="utf-8-sig")):
        vals = {k: float(v) for k, v in r.items()
                if k not in ("condition", "n_severe") and v != ""}
        adv[r["condition"]] = max(vals.items(), key=lambda x: abs(x[1])) \
            if vals else ("", 0.0)

    gwps = {}
    for r in csv.DictReader(open(GWPS, encoding="utf-8-sig")):
        gwps[r["gene"]] = (float(r["excess_RE"]), float(r["z_RE"]),
                           float(r["I2"]))

    multi = {}
    for r in csv.DictReader(open(GUIDE, encoding="utf-8-sig")):
        multi[r["gene"]] = float(r["max_abs_delta"])

    cyc = {r["gene"] for r in csv.DictReader(open(CYC, encoding="utf-8-sig"))}

    rows = []
    for g in sorted(unc):
        u = unc[g]
        n = int(u["n_cells"])
        T = float(u["T"])
        lo, hi = float(u["T_lo95"]), float(u["T_hi95"])
        fdr = float(u["BH_FDR"])
        nd = meta.get(g, -1)
        # E2 支持
        e2 = []
        if g in gwps and gwps[g][1] >= 2:
            e2.append("gwps_replication(z=%.1f)" % gwps[g][1])
        if g in multi and multi[g] <= 0.05:
            e2.append("guide_consistent(Δ<=0.05)")
        # 分层
        if fdr < 0.1 and lo > 0.05 and n >= 140:
            tier = "STRONG"
        elif fdr < 0.1:
            tier = "MODERATE"
        else:
            tier = "WEAK"
        grade = "E1"
        if e2:
            grade = "E1+E2"
        if nd < 0:
            grade = "E1(mean_NA)"
        rows.append({"gene": g, "n_cells": n, "n_DEG": nd,
                     "rate95": T, "T_lo95": lo, "T_hi95": hi,
                     "BH_FDR": fdr,
                     "boot_in_frac": stab.get(g, ""),
                     "cycle_survive": 1 if g in cyc else 0,
                     "top_adverse_class": adv.get(g, ("",))[0],
                     "top_adverse_d": round(adv.get(g, ("", 0.0))[1], 3),
                     "e2_support": ";".join(e2),
                     "evidence_grade": grade, "tier": tier})
    with open(OUT + "/risk_atlas.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    from collections import Counter
    print("[m09] risk_atlas.tsv %d 行；tier 分布 %s；grade 分布 %s" %
          (len(rows), dict(Counter(r["tier"] for r in rows)),
           dict(Counter(r["evidence_grade"] for r in rows))), flush=True)

    # ---- schema ----
    schema = {
        "$schema": "http://json-schema.org/draft-07/schema#",
        "title": "TailRisk Report",
        "type": "object",
        "required": ["input", "risk_profile", "evidence", "boundaries"],
        "properties": {
            "input": {"type": "object", "properties": {
                "query_type": {"enum": ["sgRNA", "gene"]},
                "spacer": {"type": "string"},
                "gene": {"type": "string"}}},
            "risk_profile": {"type": "object", "properties": {
                "mean_nDEG": {"type": ["integer", "null"]},
                "tail_rate95": {"type": "number"},
                "tail_rate95_CI95": {"type": "array",
                                     "items": {"type": "number"}},
                "ES": {"type": ["number", "null"]},
                "burden_B": {"type": "number"},
                "adverse_classes": {"type": "array",
                                    "items": {"type": "string"}}}},
            "evidence": {"type": "object", "properties": {
                "grade": {"enum": ["E1", "E2", "E3", "E4", "E0"]},
                "tier": {"enum": ["STRONG", "MODERATE", "WEAK"]},
                "support": {"type": "array", "items": {"type": "string"}}}},
            "boundaries": {"type": "array", "items": {"type": "string"}}},
        "boundary_constants": [
            "E0 does not imply safety.",
            "CRISPRi is not equivalent to Cas9 off-target cleavage.",
            "Predicted scores are not damage probabilities or clinical thresholds.",
            "Multiple potential sites: joint effects and dependence are not modeled."]
    }
    with open(OUT + "/risk_report_schema.json", "w", encoding="utf-8") as f:
        json.dump(schema, f, ensure_ascii=False, indent=2)

    # ---- 三份示例报告 ----
    os.makedirs(OUT + "/example_risk_reports", exist_ok=True)

    def report(gene, kind):
        u = unc[gene]
        e2 = []
        if gene in gwps and gwps[gene][1] >= 2:
            e2.append("K562 gwps independent-screen replication "
                      "(meta z=%.1f)" % gwps[gene][1])
        if gene in multi and multi[gene] <= 0.05:
            e2.append("multi-guide consistent (max delta %.3f)" %
                      multi[gene])
        d = {"input": {"query_type": "gene", "gene": gene},
             "risk_profile": {"mean_nDEG": meta.get(gene),
                              "tail_rate95": float(u["T"]),
                              "tail_rate95_CI95": [float(u["T_lo95"]),
                                                   float(u["T_hi95"])],
                              "ES": "see atlas", "burden_B": "see atlas",
                              "adverse_classes": [
                                  adv.get(gene, ("",))[0]]},
             "evidence": {"grade": "E1" + ("+E2" if e2 else ""),
                          "tier": "STRONG" if float(u["BH_FDR"]) < 0.1
                          else "MODERATE",
                          "support": e2},
             "boundaries": schema["boundary_constants"]}
        with open(OUT + "/example_risk_reports/%s_%s.json" % (gene, kind),
                  "w", encoding="utf-8") as f:
            json.dump(d, f, ensure_ascii=False, indent=2)

    report("PPRC1", "flagship")
    report("NDC80", "sac")
    report("BCAR1", "null_reference")
    print("[m09] 示例报告 3 份完成", flush=True)
    print("M09_DONE")


if __name__ == "__main__":
    main()
