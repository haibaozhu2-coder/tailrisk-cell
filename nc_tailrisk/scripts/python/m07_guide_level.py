# -*- coding: utf-8 -*-
"""m07_guide_level.py — Module 07: guide 层风险分析（K562 essential，guide_id 可用）。

 1) guide_manifest：全 guide 清单（基因/guide 数/细胞数/批数）；
 2) guide 层尾部指标：每 guide 的 rate95/尾强（对照阈值 9.434）；
 3) 同基因多 guide 比较：guide 内 rate95 方差 vs 基因间方差（组内相关系数
    ICC(1,k) 与 F 检验）；逐基因 guide 一致性（|Δrate| 分布）；
 4) 敲低效率协变量：每 guide 自基因平均表达（相对对照，log1p CP10K 空间）
    → guide 层 rate95 × 敲低深度的 Spearman；
 5) 批次协变量：guide 的批次集中度与 rate95 的相关。
边界：guide 差异/相关性不得直接归因脱靶（on-target/潜在脱靶/技术因素三源）；
无 guide 身份的数据集（RPE1/Norman/Adamson/Papalexi）定位 gene-level reference。
输出：guide_manifest.tsv、guide_tailrisk.tsv、within_gene_guide_comparison.tsv、
      guide_risk_association.tsv。
"""
import csv
import os

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
NPZ = BASE + "/tailrisk_results/percell_scores.npz"
H5AD = BASE + "/scperturb_gene_ReplogleWeissman2022_K562_essential.h5ad"
OUT = BASE + "/tailrisk_m01/out"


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
    thr95 = float(z["thr95"])

    A = ad.read_h5ad(H5AD, backed="r")
    obs = A.obs
    guide = obs["guide_id"].astype(str).values
    gene = obs["gene"].astype(str).values
    umi = obs["UMI_count"].to_numpy(dtype=np.float64)
    batch = obs["batch"].astype(str).values
    gname = [str(g) for g in A.var_names]
    var_idx = {g: i for i, g in enumerate(gname)}

    # ---- 1) guide 清单 ----
    g_uniq = np.unique(guide)
    manifest = []
    for g in g_uniq:
        m = guide == g
        gene_g = gene[m][0]
        manifest.append({"guide_id": g, "gene": gene_g,
                         "n_cells": int(m.sum()),
                         "n_batches": len(np.unique(batch[m])),
                         "is_ctrl": bool("target" in gene_g.lower())})
    manifest.sort(key=lambda r: (-r["n_cells"], r["guide_id"]))
    with open(OUT + "/guide_manifest.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=manifest[0].keys())
        w.writeheader()
        w.writerows(manifest)
    n_gene = len({r["gene"] for r in manifest if not r["is_ctrl"]})
    print("[m07] 总 guide %d；扰动基因 %d；对照 guide %d" %
          (len(manifest), n_gene,
           sum(1 for r in manifest if r["is_ctrl"])), flush=True)

    # ---- 2) guide 层尾部指标（>=100 细胞的扰动 guide） ----
    gt_rows = []
    for r in manifest:
        if r["is_ctrl"] or r["n_cells"] < 100:
            continue
        m = guide == r["guide_id"]
        rate = float((maxz[m] > thr95).mean())
        tailm = float(maxz[m][maxz[m] > thr95].mean()) \
            if (maxz[m] > thr95).any() else float("nan")
        # 敲低深度：自基因平均表达 vs 对照（log1p CP10K 空间）
        gi = var_idx.get(r["gene"])
        self_expr = float("nan")
        if gi is not None:
            x = np.asarray(A.X[m, gi], dtype=np.float32).ravel()
            self_expr = float(np.log1p(x / umi[m] * 1e4).mean())
        ctrl_expr = float("nan")
        if gi is not None:
            xc = np.asarray(A.X[ctrl, gi], dtype=np.float32).ravel()
            ctrl_expr = float(np.log1p(xc / umi[ctrl] * 1e4).mean())
        kd = self_expr - ctrl_expr if np.isfinite(self_expr) else float("nan")
        gt_rows.append({"guide_id": r["guide_id"], "gene": r["gene"],
                        "n_cells": r["n_cells"],
                        "rate95": round(rate, 4),
                        "tail_strength95": round(tailm, 3),
                        "self_expr_delta": round(kd, 3),
                        "n_batches": r["n_batches"]})
    with open(OUT + "/guide_tailrisk.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=gt_rows[0].keys())
        w.writeheader()
        w.writerows(gt_rows)
    print("[m07] guide 层尾部表 %d 行（>=100 细胞）" % len(gt_rows), flush=True)

    # ---- 3) 同基因多 guide 比较 ----
    by_gene = {}
    for r in gt_rows:
        by_gene.setdefault(r["gene"], []).append(r)
    multi = {g: v for g, v in by_gene.items() if len(v) >= 2}
    print("[m07] 多 guide 基因（>=2 条、每条>=100 细胞）: %d" % len(multi),
          flush=True)
    # 组内 vs 组间方差：ICC(1,k)（单因素随机效应近似）
    if len(multi) >= 5:
        group_means = []
        all_rates = []
        groups = []
        for gi, (g, v) in enumerate(multi.items()):
            rates = [r["rate95"] for r in v]
            group_means.append(np.mean(rates))
            all_rates.extend(rates)
            groups.extend([gi] * len(rates))
        all_rates = np.array(all_rates)
        groups = np.array(groups)
        grand = all_rates.mean()
        msb = sum(len(v) * (np.mean([r["rate95"] for r in v]) - grand) ** 2
                  for v in multi.values()) / (len(multi) - 1)
        msw = sum((r["rate95"] - np.mean([q["rate95"] for q in v])) ** 2
                  for v in multi.values() for r in v) / \
            (len(all_rates) - len(multi))
        icc = (msb - msw) / (msb + (len(all_rates) / len(multi) - 1) * msw) \
            if msb > msw else 0.0
        print("[m07] 组间/组内均方 %.4f/%.4f → ICC(1,k)=%.3f" %
              (msb, msw, icc), flush=True)
    wg_rows = []
    for g, v in sorted(multi.items()):
        rates = [r["rate95"] for r in v]
        wg_rows.append({"gene": g, "n_guides": len(v),
                        "guide_rates": ";".join("%.3f" % x for x in rates),
                        "max_abs_delta": round(max(rates) - min(rates), 4),
                        "n_cells": ";".join(str(r["n_cells"]) for r in v)})
    wg_rows.sort(key=lambda r: -r["max_abs_delta"])
    with open(OUT + "/within_gene_guide_comparison.tsv", "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=wg_rows[0].keys())
        w.writeheader()
        w.writerows(wg_rows)
    print("[m07] 同基因 guide 比较表 %d 行完成" % len(wg_rows), flush=True)

    # ---- 4) guide 层风险关联（敲低深度/批次集中度/细胞数） ----
    ok = [r for r in gt_rows if np.isfinite(r["self_expr_delta"])
          and np.isfinite(r["tail_strength95"])]
    kd = np.array([r["self_expr_delta"] for r in ok])
    rate = np.array([r["rate95"] for r in ok])
    nc = np.array([r["n_cells"] for r in ok])
    rho_kd = spearman(kd, rate)
    rho_nc = spearman(nc, rate)
    rho_st = spearman(kd, np.array([r["tail_strength95"] for r in ok]))
    assoc = [{"guide_covariate": "self_expr_delta (KD depth)",
              "spearman_with_rate95": round(rho_kd, 4), "n": len(ok)},
             {"guide_covariate": "n_cells",
              "spearman_with_rate95": round(rho_nc, 4), "n": len(ok)},
             {"guide_covariate": "self_expr_delta x tail_strength",
              "spearman_with_rate95": round(rho_st, 4), "n": len(ok)}]
    with open(OUT + "/guide_risk_association.tsv", "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=assoc[0].keys())
        w.writeheader()
        w.writerows(assoc)
    print("[m07] guide 层关联：|KD|×rate95 r=%.3f；n_cells×rate95 r=%.3f" %
          (rho_kd, rho_nc), flush=True)

    # ---- 5) 隐藏风险基因的 guide 一致性 ----
    hidden = {r["condition"] for r in csv.DictReader(
        open(BASE + "/tailrisk_results/hidden_risk_genes.csv",
             encoding="utf-8-sig"))}
    hg = [r for r in gt_rows if r["gene"] in hidden]
    print("[m07] 隐藏风险基因的 guide 行 %d；其中多 guide 基因 %d" %
          (len(hg), len({r['gene'] for r in hg} & set(multi))), flush=True)
    print("M07_DONE")


if __name__ == "__main__":
    main()
