# -*- coding: utf-8 -*-
"""s63_tail_stageD.py — 尾部风险项目 阶段 D：功能富集 + 双轨图谱 + 剂量-反应汇总。

- 隐藏风险基因（n_DEG≤100 且尾部占比 ≥2×对照）的功能类别富集
  （Fisher 精确检验；类别 = 稿件 14 模块 + KEGG-medicus + Hallmark）；
- 《尾部风险图谱》：每基因 均值档案（n_DEG） × 尾部档案（rate95/99、强度、损伤通路数）；
- 剂量-反应：尾部占比 vs |self-KD log2FC|（Spearman + 分层表）；
- 输出 results/tail_atlas.csv、enrichment_hidden.csv、dose_response.csv + 报告数据 JSON。
"""
import csv
import gzip
import json
import os

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
REFDB = r"D:\虚拟细胞\offtarget\refdb\conditions_meta.csv"
SIGN = r"D:\虚拟细胞\offtarget\refdb\signatures.npz"
CAT_CSV = r"D:\虚拟细胞\offtarget\category_analysis.csv"
GMT_DIR = r"D:\虚拟细胞\offtarget\data\reference"


def load_gmts():
    sets = {}
    for fname in ("h.all.v2023.2.Hs.symbols.gmt",
                  "c2.cp.kegg_medicus.v2023.2.Hs.symbols.gmt"):
        p = os.path.join(GMT_DIR, fname)
        opener = gzip.open if fname.endswith(".gz") else open
        with opener(p, "rt", encoding="utf-8") as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if parts[0] not in sets:
                    sets[parts[0]] = set(parts[2:])
    return sets


def fisher(setA, setB, universe):
    a = len(setA & setB)
    b = len(setA) - a
    c = len(setB) - a
    d = universe - a - b - c
    odds, p = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
    return p, odds


def main():
    rows = list(csv.DictReader(open(os.path.join(RES, "tail_table.csv"),
                                    encoding="utf-8-sig")))
    hidden = list(csv.DictReader(open(os.path.join(RES, "hidden_risk_genes.csv"),
                                     encoding="utf-8-sig")))
    hset = set(r["condition"] for r in hidden)
    print("[s63] 条件数 %d；隐藏风险基因 %d" % (len(rows), len(hset)),
          flush=True)

    # ---- 双轨图谱 ----
    atlas = []
    for r in rows:
        atlas.append({
            "gene": r["condition"], "n_cells": r["n_cells"],
            "mean_dim_nDEG": r["n_DEG"], "tail_rate95": r["rate95"],
            "tail_rate99": r["rate99"], "tail_strength95": r["tail_strength95"],
            "mean_maxz": r["mean_maxz"], "mean_ndam": r["mean_ndam"],
            "power_tier": "main" if int(r["n_cells"]) >= 500 else "low",
            "hidden_risk": "YES" if r["condition"] in hset else "",
        })
    with open(os.path.join(RES, "tail_atlas.csv"), "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(atlas[0].keys()))
        w.writeheader()
        w.writerows(sorted(atlas, key=lambda x: -float(x["tail_rate95"])))

    # ---- 富集（背景 = 图谱内全部基因） ----
    bg = set(r["condition"] for r in rows)
    sets = load_gmts()
    out = []
    for name, gset in sets.items():
        s = gset & bg
        if len(s) < 5 or not (s & hset):
            continue
        p, odds = fisher(hset, s, len(bg))
        out.append({"set": name, "n_set": len(s),
                    "n_hidden_in_set": len(s & hset),
                    "p": p, "odds_ratio": round(odds, 2)})
    out.sort(key=lambda x: x["p"])
    for o in out[:15]:
        print("[s63] 富集: %-55s p=%.2e OR=%.1f (%d/%d)" %
              (o["set"], o["p"], o["odds_ratio"],
               o["n_hidden_in_set"], o["n_set"]), flush=True)
    with open(os.path.join(RES, "enrichment_hidden.csv"), "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["set", "n_set",
                                          "n_hidden_in_set", "p",
                                          "odds_ratio"])
        w.writeheader()
        w.writerows(out)

    # ---- 剂量-反应：|self-KD| vs 尾部占比 ----
    sig = np.load(SIGN, allow_pickle=True)
    scond = [str(c) for c in sig["conditions"]]
    sgenes = [str(g) for g in sig["genes"]]
    LFC = sig["LFC"]
    dr = []
    for r in rows:
        if r["condition"] in scond and r["condition"] in sgenes:
            i = scond.index(r["condition"])
            j = sgenes.index(r["condition"])
            dr.append({"gene": r["condition"],
                       "abs_selfKD": round(abs(float(LFC[i, j])), 3),
                       "tail_rate95": r["rate95"], "n_cells": r["n_cells"]})
    with open(os.path.join(RES, "dose_response.csv"), "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(dr[0].keys()))
        w.writeheader()
        w.writerows(dr)
    if len(dr) >= 10:
        xs = np.array([d["abs_selfKD"] for d in dr])
        ys = np.array([float(d["tail_rate95"]) for d in dr])
        rho, p = stats.spearmanr(xs, ys)
        print("[s63] 剂量-反应 Spearman: rho=%.3f p=%.3g (n=%d)" %
              (rho, p, len(dr)), flush=True)

    # ---- 报告数据 JSON ----
    rep = {
        "n_conditions": len(rows),
        "n_hidden_risk": len(hset),
        "top_hidden": [r["condition"] for r in hidden[:20]],
        "top_enriched_sets": [o["set"] for o in out[:10]],
        "dose_response": {"rho": float(rho), "p": float(p), "n": len(dr)}
        if len(dr) >= 10 else None,
    }
    with open(os.path.join(RES, "report_data.json"), "w",
              encoding="utf-8") as f:
        json.dump(rep, f, ensure_ascii=False, indent=2)
    print("[s63] 阶段 D 完成；report_data.json 已保存", flush=True)


if __name__ == "__main__":
    main()
