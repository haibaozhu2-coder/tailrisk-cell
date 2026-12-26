# -*- coding: utf-8 -*-
"""m08_incremental_value.py — Module 08: 尾部风险的独立增量价值（M1-M4 阶梯）。

标签（独立公共表型，来源=Replogle 2022 附表 mmc2 论文作者计算值，非本管线）：
  L1 mito_high  ：线粒体编码 RNA 比例前 10%（凋亡/应激表型）+ 连续版；
  L2 cin_high   ：Z-scored CIN 前 10%（染色体不稳定）+ 连续版；
  L3 umi_low    ：Z-scored UMI 后 10%（病态细胞表型）+ 连续版。
特征阶梯（基因级，全部标准化于训练折）：
  M1 序列风险      = log10(基因长度) + 外显子数（GENCODE v47 basic）；
  M2 序列+平均功能 = M1 + n_DEG（refdb）；
  M3 序列+尾部风险 = M1 + rate95 + ES（maxz 95 分位，Module 01）；
  M4 全部          = M1 + n_DEG + rate95 + ES。
模型：LogisticRegression（二分类）/ LinearRegression（连续），同 5 折 seed 42。
指标：AUROC/AUPRC（二分类）、Spearman（连续）；**主比较 M4 vs M2** 的
ΔAUROC/ΔAUPRC 配对 bootstrap 2,000 次 95%CI；NRI（二分类，M4 vs M2）。
边界：tail score 不作标签；同细胞来源、独立算法作者表型——独立性级别如实标注；
     无实际 sgRNA 安全性标签时仅主张"潜在功能后果参考价值"。
输出：incremental_value.tsv、m08_nri.tsv。
"""
import csv
import gzip
import os

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
OUT = BASE + "/tailrisk_m01/out"
REFDB = BASE + "/offtarget/refdb/conditions_meta.csv"
TAIL = BASE + "/tailrisk_results/tail_table.csv"
ATLAS = OUT + "/tailrisk_atlas_long.csv"
GTF = BASE + "/offtarget/gencode.v47.basic.annotation.gtf.gz"
MMC2 = BASE + "/replogle2022_mmc2.xlsx"
SEED = 42
N_BOOT = 2000


def spearman(a, b):
    return np.corrcoef(np.argsort(np.argsort(a)).astype(float),
                       np.argsort(np.argsort(b)).astype(float))[0, 1]


def main():
    import pandas as pd
    rng = np.random.default_rng(SEED)

    # ---- 基因长度/外显子数（GENCODE） ----
    glen, gexon = {}, {}
    with gzip.open(GTF, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t")
            if len(p) < 9 or p[2] != "exon":
                continue
            info = p[8]
            gn = None
            for kv in info.split(";"):
                kv = kv.strip()
                if kv.startswith("gene_name "):
                    gn = kv.split('"')[1]
            if gn:
                s = int(p[3]) - 1
                e = int(p[4])
                if gn in glen:
                    glen[gn] = max(glen[gn], e)
                else:
                    glen[gn] = e
                gexon[gn] = gexon.get(gn, 0) + 1
    print("[m08] GENCODE 基因 %d" % len(glen), flush=True)

    # ---- 标签（mmc2 作者表型） ----
    xl = pd.ExcelFile(MMC2)
    tab = xl.parse("TabA_K562_day8_summary_stat")
    tab["gene"] = tab["genetic perturbation"].astype(str).str.split(
        "_", n=1).str[1].str.split("_").str[0]
    cols = {"Fraction of mitochondrially encoded RNA": "mito_frac",
            "Z-scored CIN score": "cin_z", "Z-scored number of UMIs": "umi_z"}
    phen = tab[["gene"] + list(cols.keys())].rename(columns=cols)
    phen = phen.groupby("gene", as_index=False).mean()
    print("[m08] mmc2 表型行 %d" % len(phen), flush=True)

    # ---- 特征 ----
    meta = {}
    for r in csv.DictReader(open(REFDB, encoding="utf-8-sig")):
        try:
            meta[r["condition"]] = int(r["n_DEG"])
        except ValueError:
            meta[r["condition"]] = -1
    tail = {}
    for r in csv.DictReader(open(TAIL, encoding="utf-8-sig")):
        tail[r["condition"]] = float(r["rate95"])
    es = {}
    for r in csv.DictReader(open(ATLAS, encoding="utf-8-sig")):
        if r["method"] == "maxz" and r["thr"] == "95":
            es[r["condition"]] = float(r["ES"]) if r["ES"] != "nan" else 0.0

    rows = []
    for g in sorted(set(tail)):
        if g not in phen.index and g not in set(phen["gene"]):
            continue
        if meta.get(g, -1) < 0 or g not in glen:
            continue
        pv = phen[phen["gene"] == g].iloc[0]
        rows.append({"gene": g, "n_DEG": meta[g],
                     "rate95": tail[g], "ES": es.get(g, 0.0),
                     "log_len": np.log10(glen[g] + 1),
                     "n_exon": gexon[g],
                     "mito_frac": float(pv["mito_frac"]),
                     "cin_z": float(pv["cin_z"]),
                     "umi_z": float(pv["umi_z"])})
    df = pd.DataFrame(rows)
    print("[m08] 交集 n=%d" % len(df), flush=True)

    # ---- 标签构造 ----
    for name, s in (("mito_frac", df["mito_frac"]),
                    ("cin_z", df["cin_z"]),
                    ("umi_z", -df["umi_z"])):
        thr = np.quantile(s, 0.9)
        df["y_" + name] = (s >= thr).astype(int)
    print("[m08] 二分类标签阳性数: mito %d / cin %d / umi %d" %
          (df["y_mito_frac"].sum(), df["y_cin_z"].sum(),
           df["y_umi_z"].sum()), flush=True)

    M = {"M1": ["log_len", "n_exon"],
         "M2": ["log_len", "n_exon", "n_DEG"],
         "M3": ["log_len", "n_exon", "rate95", "ES"],
         "M4": ["log_len", "n_exon", "n_DEG", "rate95", "ES"]}
    from sklearn.linear_model import LogisticRegression, LinearRegression
    from sklearn.metrics import roc_auc_score, average_precision_score
    n = len(df)
    fold = rng.permutation(n) % 5
    Xall = df[["log_len", "n_exon", "n_DEG", "rate95", "ES"]].values
    lab_bin = ["mito_frac", "cin_z", "umi_z"]
    lab_con = {"mito_frac": "mito_frac", "cin_z": "cin_z", "umi_z": "umi_z"}

    res = []
    preds_store = {}
    for model, feats in M.items():
        cols = [["log_len", "n_exon", "n_DEG", "rate95", "ES"].index(f)
                for f in feats]
        for lab in lab_bin:
            yb = df["y_" + lab].values
            yc = df[lab_con[lab]].values
            pb = np.zeros(n)
            pc = np.zeros(n)
            for k in range(5):
                tr, te = fold != k, fold == k
                mu = Xall[tr].mean(0)
                sd = Xall[tr].std(0) + 1e-9
                Xtr = (Xall[tr] - mu) / sd
                Xte = (Xall[te] - mu) / sd
                mb = LogisticRegression(max_iter=1000).fit(Xtr[:, cols],
                                                           yb[tr])
                pb[te] = mb.predict_proba(Xte[:, cols])[:, 1]
                mc = LinearRegression().fit(Xtr[:, cols], yc[tr])
                pc[te] = mc.predict(Xte[:, cols])
            auc = roc_auc_score(yb, pb) if yb.sum() > 0 else float("nan")
            apr = average_precision_score(yb, pb) if yb.sum() > 0 else \
                float("nan")
            rho = spearman(pc, yc)
            res.append({"model": model, "label": lab, "AUROC": round(auc, 3),
                        "AUPRC": round(apr, 3),
                        "Spearman_cont": round(rho, 3)})
            preds_store[(model, lab)] = (pb, yb)
    with open(OUT + "/incremental_value.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=res[0].keys())
        w.writeheader()
        w.writerows(res)
    print("[m08] incremental_value.tsv 完成", flush=True)

    # ---- 主比较 M4 vs M2：ΔAUROC/ΔAUPRC 配对 bootstrap + NRI ----
    idx = np.arange(n)
    boot = rng.integers(0, n, size=(N_BOOT, n))
    nri_rows = []
    for lab in lab_bin:
        p4, y = preds_store[("M4", lab)]
        p2, _ = preds_store[("M2", lab)]
        dauc = np.empty(N_BOOT)
        dapr = np.empty(N_BOOT)
        for b in range(N_BOOT):
            dauc[b] = roc_auc_score(y[boot[b]], p4[boot[b]]) - \
                roc_auc_score(y[boot[b]], p2[boot[b]])
            dapr[b] = average_precision_score(y[boot[b]], p4[boot[b]]) - \
                average_precision_score(y[boot[b]], p2[boot[b]])
        dauc_ci = np.percentile(dauc, [2.5, 97.5])
        dapr_ci = np.percentile(dapr, [2.5, 97.5])
        # NRI（分类阈值 0.1）
        r4 = (p4 >= 0.1).astype(int)
        r2 = (p2 >= 0.1).astype(int)
        nri_ev = ((r4 > r2) & (y == 1)).sum() / max(1, (y == 1).sum())
        nri_ne = ((r4 < r2) & (y == 0)).sum() / max(1, (y == 0).sum())
        nri = nri_ev - nri_ne
        nri_rows.append({"label": lab, "dAUROC_lo": round(dauc_ci[0], 3),
                         "dAUROC_hi": round(dauc_ci[1], 3),
                         "dAUPRC_lo": round(dapr_ci[0], 3),
                         "dAUPRC_hi": round(dapr_ci[1], 3),
                         "NRI": round(nri, 3)})
    with open(OUT + "/m08_nri.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=nri_rows[0].keys())
        w.writeheader()
        w.writerows(nri_rows)
    print("[m08] M4 vs M2 配对检验完成", flush=True)
    print("M08_DONE")


if __name__ == "__main__":
    main()
