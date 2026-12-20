# -*- coding: utf-8 -*-
"""s84_dataset_summary.py — 外部验证五数据集汇总（现象复现 × 特异性 × 传递性）。

输入：results/ 下各数据集 tail 表（存在才纳入；adamson_growth 完成后重跑即自动并入）。
输出：results/external_datasets_summary.csv
  dataset, system, lab, n_cells, n_cond, ctrl_rate95, n_tail_excess(rate95>1.5×ctrl),
  n_hidden_risk_style(mean弱+尾强), 备注
"""
import csv
import os

import numpy as np
import pandas as pd

RES = os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "results"))


def load(path):
    if not os.path.exists(path):
        return None
    return pd.read_csv(path, encoding="utf-8-sig")


def summarize(tag, df, ctrl_substr, system, lab, note, n_cells_col="n_cells",
              rate_col="rate95"):
    if df is None or df.empty:
        return None
    ctrl = df[df["condition"].str.contains(ctrl_substr, na=False)]
    conds = df[~df["condition"].str.contains(ctrl_substr, na=False)]
    conds = conds[conds["condition"].isin(["NA", "*"]) == False]
    ctrl_rate = ctrl[rate_col].mean() if len(ctrl) else np.nan
    thr = 1.5 * ctrl_rate
    n_excess = int((conds[rate_col] > thr).sum())
    n_cond = len(conds)
    n_cells = int(conds[n_cells_col].sum()) + int(ctrl[n_cells_col].sum())
    return dict(dataset=tag, system=system, lab=lab, n_cells=n_cells,
                n_cond=n_cond, ctrl_rate95=round(ctrl_rate, 4),
                n_tail_excess=n_excess, note=note)


def main():
    rows = []
    # 1) 主图谱 K562（对照=non-targeting）
    k562 = load(os.path.join(RES, "tail_table.csv"))
    if k562 is not None:
        ctrl = k562[k562["condition"].str.contains("target", case=False, na=False)]
        ctrl_rate = ctrl["rate95"].mean()
        conds = k562[~k562["condition"].str.contains("target", case=False, na=False)]
        rows.append(dict(dataset="K562 essential (Replogle 2022)", system="K562 CRISPRi",
                         lab="Replogle/Weissman", n_cells=310385,
                         n_cond=len(conds), ctrl_rate95=round(ctrl_rate, 4),
                         n_tail_excess=int((conds["rate95"] > 1.5 * ctrl_rate).sum()),
                         note="主图谱；71 hidden-risk（SAC/动粒富集 p=4.2e-6）"))
    # 2) RPE1
    r = load(os.path.join(RES, "rpe1_tail_table.csv"))
    rows.append(summarize("RPE1 essential (Replogle 2022)", r, "target",
                          "RPE1 CRISPRi", "Replogle/Weissman",
                          "9 hidden-risk（跨细胞系复现）") or None)
    # 3) Papalexi（gene 列；对照已按文献 CTRL 行给出）
    p = load(os.path.join(RES, "papalexi_tail_table.csv"))
    if p is not None:
        col = "gene" if "gene" in p.columns else "condition"
        ctrl = p[p[col].str.contains("ctrl|control|nt", case=False, na=False)]
        rows.append(dict(dataset="Papalexi 2021 eccite-seq", system="K562 IFN-γ CRISPRi",
                         lab="Satija", n_cells=20729,
                         n_cond=len(p) - len(ctrl),
                         ctrl_rate95=round(ctrl["rate95"].mean(), 4)
                         if len(ctrl) else np.nan,
                         n_tail_excess=np.nan, note="现象复现；镜像签名=周期构成解释"))
    # 4) Frangieh
    fr = load(os.path.join(RES, "frangieh_mosaic.csv"))
    if fr is not None:
        fr_best = fr.loc[fr.groupby("gene")["ratio"].idxmax()]
        rows.append(dict(dataset="Frangieh 2021 mosaic", system="黑色素瘤 Cas9 镶嵌",
                         lab="Broad", n_cells=218331,
                         n_cond=len(fr_best),
                         ctrl_rate95=round(fr_best["ctrl_rate95"].mean(), 4),
                         n_tail_excess=int((fr_best["ratio"] > 1.5).sum()),
                         note="组内 edited/ctrl 尾强比（组间基因级传递 n.s.）"))
    # 5) Adamson UPR + growth（growth 完成后自动并入）
    rows.append(summarize("Adamson 2016 10X005 UPR",
                          load(os.path.join(RES, "adamson_upr_tail_table.csv")),
                          "neg_ctrl", "K562 CRISPRi", "Adamson/Weissman",
                          "7 条件全部无尾部过剩（特异性）") or None)
    rows.append(summarize("Adamson 2016 10X010 growth",
                          load(os.path.join(RES, "adamson_growth_tail_table.csv")),
                          "mod)_", "K562 CRISPRi", "Adamson/Weissman",
                          "基因级面板") or None)
    # 6) Dixit
    rows.append(summarize("Dixit 2016 Perturb-Seq",
                          load(os.path.join(RES, "dixit2016_tail_table.csv")),
                          "INTERGENIC", "K562 CRISPRi", "Regev",
                          "10 TF 全部无尾部过剩（特异性）") or None)
    rows = [r for r in rows if r]

    out = os.path.join(RES, "external_datasets_summary.csv")
    with open(out, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("[s84] ->", out)
    for r in rows:
        print("  %-34s %s" % (r["dataset"], r.get("note", "")))


if __name__ == "__main__":
    main()
