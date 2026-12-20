# -*- coding: utf-8 -*-
"""s83_external_gene_matrix.py — 外部验证基因矩阵（10-20 基因 × 多数据集）。

基因选择原则（实验数据驱动，非预测驱动）：
  A 组：K562 隐藏风险基因 ∩ RPE1 实测（hidden ∩ RPE1 = 15 个）——跨细胞系验证基因；
  B 组：Frangieh 2021 Cas9 镶嵌系统 edited/ctrl 尾率比最高的基因（MYC/DNMT1/
       PABPC1/TOP1MT/NOLC1 等，均为实测切割信号）且在 K562 有测量。
输出：results/external_gene_matrix.csv（含各数据集实测列 + 来源标注）。
"""
import csv
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")

B_GROUP = ["MYC", "DNMT1", "PABPC1", "TOP1MT", "NOLC1"]


def main():
    hr = pd.read_csv(os.path.join(RES, "hidden_risk_genes.csv"))
    k562 = pd.read_csv(os.path.join(RES, "tail_table.csv"))
    rpe1 = pd.read_csv(os.path.join(RES, "rpe1_tail_table.csv"))
    fr = pd.read_csv(os.path.join(RES, "frangieh_mosaic.csv"))
    # Adamson 10X010（若已产出）与 Dixit（若已产出）
    adamson = None
    ap = os.path.join(RES, "adamson_growth_tail_table.csv")
    if os.path.exists(ap):
        adamson = pd.read_csv(ap)
        adamson = adamson[adamson["n_cells"] >= 30].copy()
        adamson["gene"] = adamson["condition"].str.replace(
            r"_p\w+$", "", regex=True)
        adamson = adamson[~adamson["gene"].duplicated()].set_index("gene")
    dixit = None
    dp = os.path.join(RES, "dixit2016_tail_table.csv")
    if os.path.exists(dp):
        dixit = pd.read_csv(dp)
        dixit = dixit[~dixit["condition"].str.contains(
            "INTERGENIC", na=False)].copy()
        dixit = dixit.set_index("condition")

    hr_genes = set(hr["condition"])
    rpe1_genes = set(rpe1["condition"])
    a_group = sorted(hr_genes & rpe1_genes)
    print("[s83] A 组 hidden∩RPE1: %d -> %s" % (len(a_group), a_group))

    genes = a_group + [g for g in B_GROUP if g not in a_group]
    print("[s83] 矩阵基因 %d 个" % len(genes))

    k562_idx = {r["condition"]: r for r in k562.to_dict("records")}
    rpe1_idx = {r["condition"]: r for r in rpe1.to_dict("records")}
    fr_map = {}
    for g in fr["gene"].unique():
        sub = fr[fr["gene"] == g]
        fr_map[g] = sub.loc[sub["ratio"].idxmax()]

    out = os.path.join(RES, "external_gene_matrix.csv")
    with open(out, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["gene", "group",
                    "k562_n_cells", "k562_rate95", "k562_strength95",
                    "k562_n_DEG", "k562_hidden_risk",
                    "rpe1_n_cells", "rpe1_rate95",
                    "frangieh_n_cells", "frangieh_edited95",
                    "frangieh_ctrl95", "frangieh_ratio",
                    "adamson_n_cells", "adamson_rate95",
                    "dixit_n_cells", "dixit_rate95"])
        for g in genes:
            k = k562_idx.get(g)
            r = rpe1_idx.get(g)
            fm = fr_map.get(g)
            a = None
            if adamson is not None and g in adamson.index:
                a = adamson.loc[g]
            dx = None
            if dixit is not None and g in dixit.index:
                dx = dixit.loc[g]
            w.writerow([
                g,
                "hidden∩RPE1" if g in a_group else "Frangieh-top",
                k["n_cells"] if k else "",
                k["rate95"] if k else "",
                k["tail_strength95"] if k else "",
                k["n_DEG"] if k else "",
                1 if g in hr_genes else 0,
                r["n_cells"] if r else "",
                r["rate95"] if r else "",
                fm["n_cells"] if fm is not None else "",
                fm["edited_rate95"] if fm is not None else "",
                fm["ctrl_rate95"] if fm is not None else "",
                fm["ratio"] if fm is not None else "",
                a["n_cells"] if a is not None else "",
                a["rate95"] if a is not None else "",
                dx["n_cells"] if dx is not None else "",
                dx["rate95"] if dx is not None else ""])
    print("[s83] ->", out)

    # ---- 跨系统 Spearman（透明报告）----
    shared_kr = [g for g in genes if g in k562_idx and g in rpe1_idx]
    xs = [k562_idx[g]["rate95"] for g in shared_kr]
    ys = [rpe1_idx[g]["rate95"] for g in shared_kr]
    if len(shared_kr) >= 5:
        from scipy.stats import spearmanr
        rho, p = spearmanr(xs, ys)
        print("[s83] K562×RPE1 (%d 基因): Spearman %.3f, p=%.3g" %
              (len(shared_kr), rho, p))
    shared_kf = [g for g in genes if g in k562_idx and g in fr_map]
    if len(shared_kf) >= 5:
        from scipy.stats import spearmanr
        xs = [k562_idx[g]["rate95"] for g in shared_kf]
        ys = [fr_map[g]["ratio"] for g in shared_kf]
        rho, p = spearmanr(xs, ys)
        print("[s83] K562×Frangieh (%d 基因): Spearman %.3f, p=%.3g" %
              (len(shared_kf), rho, p))
    shared_rf = [g for g in genes if g in rpe1_idx and g in fr_map]
    if len(shared_rf) >= 5:
        from scipy.stats import spearmanr
        xs = [rpe1_idx[g]["rate95"] for g in shared_rf]
        ys = [fr_map[g]["ratio"] for g in shared_rf]
        rho, p = spearmanr(xs, ys)
        print("[s83] RPE1×Frangieh (%d 基因): Spearman %.3f, p=%.3g" %
              (len(shared_rf), rho, p))
    # 全数据集跨实验室：K562×Adamson（同细胞系）、K562×Dixit
    if adamson is not None:
        ks = k562[~k562["condition"].duplicated()].set_index("condition")
        sh = sorted(set(ks.index) & set(adamson.index))
        if len(sh) >= 5:
            from scipy.stats import spearmanr
            rho, p = spearmanr(ks.loc[sh, "rate95"], adamson.loc[sh, "rate95"])
            print("[s83] K562×Adamson 全交集 (%d 基因): Spearman %.3f, p=%.3g"
                  % (len(sh), rho, p))
    if dixit is not None:
        ks = k562[~k562["condition"].duplicated()].set_index("condition")
        sh = sorted(set(ks.index) & set(dixit.index))
        if len(sh) >= 5:
            from scipy.stats import spearmanr
            rho, p = spearmanr(ks.loc[sh, "rate95"], dixit.loc[sh, "rate95"])
            print("[s83] K562×Dixit 全交集 (%d 基因): Spearman %.3f, p=%.3g"
                  % (len(sh), rho, p))


if __name__ == "__main__":
    main()
