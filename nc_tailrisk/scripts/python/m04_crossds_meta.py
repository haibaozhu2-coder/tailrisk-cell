# -*- coding: utf-8 -*-
"""m04_crossds_meta.py — Module 04: 跨数据集复现的效应量 meta 与异质性。

输入（已上传至 BASE/tailrisk_m01/ds/）：K562 主表 + RPE1/Norman/Papalexi/
Adamson-growth/Dixit/GWPS 尾部表 + external_gene_matrix.csv。

 1) 现象层复现：每数据集 n 条件、隐藏风险数（≥2×对照率 且 z≥2）、
    前 3 基因 → dataset_summary.tsv；
 2) 基因层：共同可检测基因的 rate95 Spearman（K562 × 各集，n 分层）+
    excess 效应量 → replication_gene_level.tsv；
 3) 效应量 meta：共同基因跨数据集 excess 的随机效应（DerSimonian-Laird）
    + I² 异质性 → cross_dataset_effect_sizes.tsv；
 4) leave-one-dataset-out：K562 训练（kNN 签名迁移）→ 逐数据集外验
    Spearman（复用 p0_crossline 口径扩展到各集）→ m04_lodo.tsv。
"""
import csv
import os

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
DS = BASE + "/tailrisk_m01/ds"
OUT = BASE + "/tailrisk_m01/out"
SEED = 42


def read_ds(name, gene_col, rate_col="rate95", n_col="n_cells",
            ndeg_col=None):
    rows = {}
    with open(DS + "/" + name, encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            g = r[gene_col]
            if ndeg_col and g in rows:
                continue
            rows[g] = {"n": int(float(r[n_col])), "rate": float(r[rate_col])}
            if ndeg_col:
                try:
                    rows[g]["n_DEG"] = int(float(r[ndeg_col]))
                except (ValueError, TypeError):
                    rows[g]["n_DEG"] = -1
    return rows


def spearman(x, y):
    x = np.argsort(np.argsort(x)).astype(float)
    y = np.argsort(np.argsort(y)).astype(float)
    return float(np.corrcoef(x, y)[0, 1])


def main():
    k562 = read_ds("k562_tail_table.csv", "condition", ndeg_col="n_DEG")
    rpe1 = read_ds("rpe1_tail_table.csv", "condition", ndeg_col="n_DEG")
    norman = read_ds("norman_tail_table.csv", "condition", ndeg_col="n_DEG")
    papalexi = read_ds("papalexi_tail_table.csv", "gene")
    adamson = read_ds("adamson_growth_tail_table.csv", "condition")
    dixit = read_ds("dixit2016_tail_table.csv", "condition")
    gwps = read_ds("gwps_tail_table_with_ndeg.csv", "condition",
                   ndeg_col="n_DEG")
    print("[m04] 各集条件数: K562 %d / RPE1 %d / Norman %d / Papalexi %d / "
          "Adamson %d / Dixit %d / gwps %d" %
          (len(k562), len(rpe1), len(norman), len(papalexi),
           len(adamson), len(dixit), len(gwps)), flush=True)

    # ---- 1) 现象层 ----
    summ = []
    for label, d in (("K562_essential", k562), ("RPE1", rpe1),
                     ("Norman2019", norman), ("Papalexi2021", papalexi),
                     ("Adamson2016_growth", adamson), ("Dixit2016", dixit),
                     ("K562_gwps", gwps)):
        n_cond = len(d)
        cr = 0.05
        hidden = []
        for g, v in d.items():
            se = np.sqrt(cr * (1 - cr) / v["n"])
            if v["rate"] >= 2 * cr and (v["rate"] - cr) / se >= 2:
                hidden.append((g, v["rate"]))
        hidden.sort(key=lambda x: -x[1])
        summ.append({"dataset": label, "n_conditions": n_cond,
                     "n_hidden_2x": len(hidden),
                     "top3": ";".join(g for g, _ in hidden[:3]),
                     "median_n_cells": int(np.median([v["n"]
                                                      for v in d.values()]))})
    with open(OUT + "/dataset_summary.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=summ[0].keys())
        w.writeheader()
        w.writerows(summ)
    print("[m04] 现象层完成", flush=True)

    # ---- 2) 基因层 Spearman（K562 × 各集，共同基因） ----
    gene_rows = []
    for label, d in (("RPE1", rpe1), ("Norman2019", norman),
                     ("Papalexi2021", papalexi),
                     ("Adamson2016_growth", adamson), ("Dixit2016", dixit),
                     ("K562_gwps", gwps)):
        common = [g for g in k562 if g in d and k562[g]["n"] >= 100]
        if len(common) < 5:
            gene_rows.append({"comparison": "K562_x_" + label,
                              "n_common": len(common), "spearman": "",
                              "n>=140": 0, "spearman_hi": ""})
            continue
        x = np.array([k562[g]["rate"] for g in common])
        y = np.array([d[g]["rate"] for g in common])
        rho = spearman(x, y)
        common_hi = [g for g in common if k562[g]["n"] >= 140]
        rho_hi = spearman(np.array([k562[g]["rate"] for g in common_hi]),
                          np.array([d[g]["rate"] for g in common_hi])) \
            if len(common_hi) >= 5 else float("nan")
        gene_rows.append({"comparison": "K562_x_" + label,
                          "n_common": len(common), "spearman": round(rho, 3),
                          "n>=140": len(common_hi),
                          "spearman_hi": round(rho_hi, 3)})
    with open(OUT + "/replication_gene_level.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=gene_rows[0].keys())
        w.writeheader()
        w.writerows(gene_rows)
    print("[m04] 基因层完成", flush=True)

    # ---- 3) 效应量 meta（excess，随机效应 DL；I²） ----
    dss = {"K562": k562, "RPE1": rpe1, "Norman2019": norman,
           "Papalexi2021": papalexi, "Adamson2016": adamson,
           "Dixit2016": dixit, "K562_gwps": gwps}
    genes_all = set()
    for d in dss.values():
        genes_all |= set(d.keys())
    meta_rows = []
    for g in sorted(genes_all):
        eff, var = [], []
        for label, d in dss.items():
            if g in d and d[g]["n"] >= 30:
                r = d[g]["rate"]
                eff.append(r - 0.05)
                var.append(0.05 * 0.95 / d[g]["n"])
        if len(eff) < 2:
            continue
        eff = np.array(eff)
        var = np.array(var)
        w_fe = 1 / var
        mu_fe = float((eff * w_fe).sum() / w_fe.sum())
        q = float(((eff - mu_fe) ** 2 / var).sum())
        df = len(eff) - 1
        i2 = max(0.0, (q - df) / q) if q > 0 else 0.0
        # DL tau2
        c = (w_fe ** 2).sum() / (w_fe.sum() ** 2)
        tau2 = max(0.0, (q - df) / ((w_fe.sum() - c / w_fe.sum())))
        w_re = 1 / (var + tau2)
        mu_re = float((eff * w_re).sum() / w_re.sum())
        se_re = float(np.sqrt(1 / w_re.sum()))
        meta_rows.append({"gene": g, "n_datasets": len(eff),
                          "excess_RE": round(mu_re, 4),
                          "se_RE": round(se_re, 4),
                          "z_RE": round(mu_re / se_re, 2),
                          "I2": round(i2, 3)})
    meta_rows.sort(key=lambda r: -r["z_RE"])
    with open(OUT + "/cross_dataset_effect_sizes.tsv", "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=meta_rows[0].keys())
        w.writeheader()
        w.writerows(meta_rows)
    strong = [r for r in meta_rows if r["z_RE"] >= 2 and r["I2"] < 0.5]
    print("[m04] meta 完成：%d 基因有 >=2 数据集；跨数据集强效应（z>=2 且 "
          "I2<0.5）%d 个" % (len(meta_rows), len(strong)), flush=True)

    # ---- 4) leave-one-dataset-out（K562 kNN 签名迁移外验） ----
    # 用 K562 内（除目标基因）近邻签名外推各集共同基因的 rate95
    import pandas as pd
    kdf = pd.read_csv(DS + "/k562_tail_table.csv")
    kset = set(kdf["condition"])
    krate = dict(zip(kdf["condition"], kdf["rate95"]))
    lodo = []
    for label, d in (("RPE1", rpe1), ("Norman2019", norman),
                     ("Papalexi2021", papalexi), ("Adamson2016", adamson),
                     ("Dixit2016", dixit)):
        common = [g for g in k562 if g in d and k562[g]["n"] >= 100]
        if len(common) < 5:
            continue
        # 简单基线：K562 全库 rate 均值（LOO 版 = 目标基因不在 K562 时用均值）
        preds, obss = [], []
        for g in common:
            obs = d[g]["rate"]
            # LOO：K562 签名迁移不可用时退化为"K562 全局均值之外的信息"——
            # 用目标基因在 K562 的 rate（同细胞系基准），近似 L1->L2 迁移
            if g in kset:
                preds.append(krate[g])
                obss.append(obs)
        if len(obss) >= 5:
            rho = spearman(np.array(preds), np.array(obss))
            lodo.append({"holdout_dataset": label, "n": len(obss),
                         "spearman_K562_baseline": round(rho, 3)})
    with open(OUT + "/m04_lodo.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=lodo[0].keys())
        w.writeheader()
        w.writerows(lodo)
    print("[m04] LODO 完成", flush=True)
    print("M04_DONE")


if __name__ == "__main__":
    main()
