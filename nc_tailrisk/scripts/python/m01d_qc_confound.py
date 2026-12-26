# -*- coding: utf-8 -*-
"""m01d_qc_confound.py — Module 01: QC 混杂检查与技术校正。

 1) 每条件 QC 协变量：n_cells、median UMI_count、median ngenes、
    median percent_mito、batch 集中度（最大批占比）、z_gemgroup_UMI 中位数；
 2) 条件级 Spearman：rate95(maxz) × 各协变量；n_cells 加权秩残差偏相关；
 3) 技术校正轨道：logit(T) ~ 协变量（UMI/ngenes/pct_mito/n_cells，权重=n）
    → 残差重排 → 隐藏风险清单与主清单重叠；
 4) 周期条件化轨道：s71 多项式残差 → rate95_adj → 57 清单重叠核对；
 5) doublet 说明：h5ad 无 doublet 打分列 → 用 UMI×ngenes 极值代理（如实标注）。

输出：m01_qc_covariates.tsv、m01_confound_corr.tsv、m01_tech_adjusted.tsv、
      qc_confounding_report.md 素材（m01f 汇总用）。
"""
import csv
import os

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
NPZ = BASE + "/tailrisk_results/percell_scores.npz"
H5AD = BASE + "/scperturb_gene_ReplogleWeissman2022_K562_essential.h5ad"
OUT = BASE + "/tailrisk_m01/out"
REFDB = BASE + "/offtarget/refdb/conditions_meta.csv"


def load_meta():
    meta = {}
    for r in csv.DictReader(open(REFDB, encoding="utf-8-sig")):
        try:
            meta[r["condition"]] = int(r["n_DEG"])
        except ValueError:
            meta[r["condition"]] = -1
    return meta


def spearman(x, y):
    x = np.argsort(np.argsort(x)).astype(float)
    y = np.argsort(np.argsort(y)).astype(float)
    return float(np.corrcoef(x, y)[0, 1])


def main():
    import anndata as ad
    z = np.load(NPZ, allow_pickle=True)
    cond = z["cond"].astype(str)
    ctrl = z["ctrl_mask"].astype(bool)
    maxz = z["maxz"].astype(float)
    P = z["P"].astype(np.float32)
    names = [str(n) for n in z["path_names"]]
    meta = load_meta()

    A = ad.read_h5ad(H5AD, backed="r")
    obs = A.obs
    umi = obs["UMI_count"].to_numpy(dtype=np.float64)
    ngenes = obs["ngenes"].to_numpy(dtype=np.float64)
    pmito = obs["percent_mito"].to_numpy(dtype=np.float64)
    batch = obs["batch"].astype(str).values
    zgum = obs["z_gemgroup_UMI"].to_numpy(dtype=np.float64)

    # ---- 1) 条件级 QC ----
    qc_rows = []
    genes = []
    for g in sorted(set(cond)):
        if "target" in g.lower() or g.lower() in ("ctrl", "control"):
            continue
        msk = cond == g
        n = int(msk.sum())
        if n < 100:
            continue
        genes.append(g)
        bvals, bcnts = np.unique(batch[msk], return_counts=True)
        qc_rows.append({
            "condition": g, "n_cells": n,
            "median_UMI": round(float(np.median(umi[msk])), 1),
            "median_ngenes": round(float(np.median(ngenes[msk])), 1),
            "median_pct_mito": round(float(np.median(pmito[msk])), 3),
            "max_batch_frac": round(float(bcnts.max() / n), 3),
            "median_z_gemgroup_UMI": round(float(np.median(zgum[msk])), 3),
            "rate95": round(float((maxz[msk] > float(z["thr95"])).mean()), 5),
            "n_DEG": meta.get(g, -1)})
    print("[m01d] QC 表 %d 条件" % len(qc_rows), flush=True)

    # ---- 2) 条件级相关 ----
    arr = {k: np.array([r[k] for r in qc_rows], dtype=float)
           for k in ("rate95", "n_cells", "median_UMI", "median_ngenes",
                     "median_pct_mito", "max_batch_frac",
                     "median_z_gemgroup_UMI", "n_DEG")}
    corr_rows = []
    for k in ("n_cells", "median_UMI", "median_ngenes", "median_pct_mito",
              "max_batch_frac", "median_z_gemgroup_UMI", "n_DEG"):
        rho = spearman(arr["rate95"], arr[k])
        # n_cells 加权秩残差偏相关：rate95 对 n_cells 秩回归取残差
        rx = arr[k] - arr[k].mean()
        rn = arr["n_cells"] - arr["n_cells"].mean()
        res_rate = arr["rate95"] - rn * (arr["rate95"] @ rn) / (rn @ rn)
        res_k = rx - rn * (rx @ rn) / (rn @ rn)
        rho_partial = spearman(res_rate, res_k)
        corr_rows.append({"covariate": k, "spearman_with_rate95":
                          round(rho, 4), "spearman_partial_ncells":
                          round(rho_partial, 4)})
    with open(OUT + "/m01_confound_corr.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=corr_rows[0].keys())
        w.writeheader()
        w.writerows(corr_rows)
    print("[m01d] 混杂相关完成", flush=True)

    # ---- 3) 技术校正轨道（logit 加权回归残差） ----
    from numpy.linalg import lstsq
    T = np.clip(arr["rate95"], 1e-4, 1 - 1e-4)
    logit = np.log(T / (1 - T))
    X = np.column_stack([np.ones_like(T), arr["median_UMI"],
                         arr["median_ngenes"], arr["median_pct_mito"],
                         arr["n_cells"]])
    W = np.sqrt(arr["n_cells"])[:, None]
    beta, *_ = lstsq(X * W, logit * np.sqrt(arr["n_cells"]), rcond=None)
    resid = logit - X @ beta
    tech_rows = []
    for i, g in enumerate(genes):
        tech_rows.append({"condition": g, "logit_resid": round(float(resid[i]), 4),
                          "rate95": qc_rows[i]["rate95"],
                          "n_DEG": qc_rows[i]["n_DEG"]})
    tech_rows.sort(key=lambda r: -r["logit_resid"])
    # 技术校正后隐藏风险（残差 z 近似：残差标准化）
    rs = np.array([r["logit_resid"] for r in tech_rows])
    zs = (rs - rs.mean()) / rs.std()
    tech_hidden = {r["condition"] for r, zv in zip(tech_rows, zs)
                   if zv >= 2 and r["n_DEG"] <= 100}
    with open(OUT + "/m01_tech_adjusted.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=tech_rows[0].keys())
        w.writeheader()
        w.writerows(tech_rows)
    print("[m01d] 技术校正轨道完成；技术校正后隐藏风险 %d 个" %
          len(tech_hidden), flush=True)

    # ---- 4) 周期条件化轨道（s71 口径复核） ----
    def idx(key):
        for i, n in enumerate(names):
            if key in n:
                return i
        return None
    i_g2m, i_e2f = idx("HALLMARK_G2M_CHECKPOINT"), idx("HALLMARK_E2F_TARGETS")
    g2m = P[:, i_g2m].astype(float)
    e2f = P[:, i_e2f].astype(float)
    Xd = np.column_stack([np.ones(len(maxz)), g2m, e2f, g2m ** 2, e2f ** 2,
                          g2m * e2f])
    beta_c, *_ = lstsq(Xd, maxz, rcond=None)
    resid = maxz - Xd @ beta_c
    thr95r = float(np.percentile(resid[ctrl], 95))
    crate_r = float((resid[ctrl] > thr95r).mean())
    cyc_hidden = set()
    for g in genes:
        if meta.get(g, -1) < 0:
            continue  # s71 口径：refdb 缺 n_DEG 的基因不入清单
        msk = cond == g
        n = int(msk.sum())
        rate = float((resid[msk] > thr95r).mean())
        se = np.sqrt(crate_r * (1 - crate_r) / n)
        if meta[g] <= 100 and rate >= 2 * crate_r and \
                (rate - crate_r) / se >= 2:
            cyc_hidden.add(g)
    orig = {r["condition"] for r in csv.DictReader(
        open(BASE + "/tailrisk_results/hidden_risk_genes.csv",
             encoding="utf-8-sig"))}
    print("[m01d] 周期调整后隐藏风险 %d；与原始 71 重叠 %d" %
          (len(cyc_hidden), len(cyc_hidden & orig)), flush=True)

    # ---- 5) doublet 代理（UMI×ngenes 极值） ----
    du = np.median(umi[ctrl]) + 4 * np.std(umi[ctrl])
    dg = np.median(ngenes[ctrl]) + 4 * np.std(ngenes[ctrl])
    hi_cells = ((umi > du) & (ngenes > dg)).astype(float)
    hi_rows = []
    for g in genes:
        msk = cond == g
        hi_rows.append({"condition": g,
                        "hi_umi_ngenes_frac": round(float(hi_cells[msk].mean()), 4)})
    hi_map = {r["condition"]: r["hi_umi_ngenes_frac"] for r in hi_rows}
    rho_hi = spearman(np.array([hi_map[g] for g in genes]), arr["rate95"])
    print("[m01d] doublet 代理（UMI>4SD 且 ngenes>4SD 比例）× rate95 "
          "Spearman = %.3f" % rho_hi, flush=True)

    with open(OUT + "/m01_qc_covariates.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=qc_rows[0].keys())
        w.writeheader()
        w.writerows(qc_rows)
    print("[m01d] m01_qc_covariates.tsv 已存", flush=True)
    print("M01D_DONE")


if __name__ == "__main__":
    main()
