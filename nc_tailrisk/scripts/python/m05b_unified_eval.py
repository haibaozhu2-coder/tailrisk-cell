# -*- coding: utf-8 -*-
"""m05b_unified_eval.py — Module 05: 全臂统一指标评估（同一标签、同一协议）。

臂来源：s67a（global/knn）、s67b（GNN）、s68a/b（scGPT 静/条 ×3）、
s72/s73（GEARS/Lingshu ×3）、m05a（GO/random/Ridge/MLP/expr）。
指标：RMSE、MAE、Spearman、Pearson、AUROC(>=10%)、AUPRC、precision/recall@71、
      tail-rate bias、校准斜率；配对 bootstrap 2,000 次的 Spearman 与
      ΔSpearman vs knn 的 95%CI。
任务/输入审计：每臂的输入信息类别（LFC 签名/检索/图结构/预训练嵌入/基因表达/
      GO/随机）→ input_information_audit.tsv。
输出：model_comparison.tsv、input_information_audit.tsv。
"""
import csv
import os

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
OUT = BASE + "/tailrisk_m01/out"
RES = BASE + "/tailrisk_results"
DSRC = BASE + "/tailrisk_m01/ds_src"
SEED = 42
N_BOOT = 2000
K = 71


def spearman(a, b):
    return np.corrcoef(np.argsort(np.argsort(a)).astype(float),
                       np.argsort(np.argsort(b)).astype(float))[0, 1]


def main():
    arms = {}
    z = np.load(RES + "/s67a_baselines.npz", allow_pickle=True)
    y = z["y"].astype(float)
    h = z["hidden"].astype(int)
    genes = [str(g) for g in z["genes"]]
    arms["global_mean"] = z["preds_global"].astype(float)
    arms["kNN_retrieval"] = z["preds_knn"].astype(float)
    for f, key in ((RES + "/s67b_gnn_preds.npz", "preds"),
                   ):
        zz = np.load(f, allow_pickle=True)
        assert (zz["genes"].astype(str) == np.array(genes)).all()
        arms["GNN+retrieval"] = zz[key].astype(float)
    for f, short, src in (("s68a_scgpt_preds.npz", "scGPT", RES),
                          ("s68b_cond_preds.npz", "条件", RES),
                          ("s72_gears_preds.npz", "GEARS", DSRC),
                          ("s73_lingshu_preds.npz", "Lingshu", DSRC)):
        zz = np.load(src + "/" + f, allow_pickle=True)
        assert (zz["genes"].astype(str) == np.array(genes)).all()
        for k2 in (short + "嵌入", short + "嵌入+检索",
                   short + "+LFC+检索"):
            if k2 not in zz.files:
                k2 = short + "嵌入+LFC+检索"  # s68b 键名带"嵌入"
            arms[k2] = zz[k2].astype(float)
    zz = np.load(OUT + "/m05a_baselines.npz", allow_pickle=True)
    assert (zz["genes"].astype(str) == np.array(genes)).all()
    for k in ("GO_knn", "random_knn", "Ridge", "MLP", "expr_ridge"):
        arms[k] = zz[k].astype(float)
    print("[m05b] 臂数 %d；n=%d；阳性 %d" % (len(arms), len(y), h.sum()),
          flush=True)

    from sklearn.metrics import roc_auc_score, average_precision_score

    def pr_at_k(pred, k=K):
        order = np.argsort(-pred)[:k]
        tp = h[order].sum()
        return tp / k, tp / max(1, h.sum())

    rng = np.random.default_rng(SEED)
    idx = np.arange(len(y))
    boot = rng.integers(0, len(y), size=(N_BOOT, len(y)))
    rows = []
    for name, p in arms.items():
        if np.isnan(p).any():
            continue
        rmse = float(np.sqrt(np.mean((p - y) ** 2)))
        mae = float(np.mean(np.abs(p - y)))
        rho_s = float(spearman(p, y))
        rho_p = float(np.corrcoef(p, y)[0, 1])
        auc = float(roc_auc_score(h, p)) if h.sum() > 0 else float("nan")
        auprc = float(average_precision_score(h, p)) if h.sum() > 0 else \
            float("nan")
        prec, rec = pr_at_k(p)
        bias = float(p.mean() - y.mean())
        slope = float(np.polyfit(p, y, 1)[0])
        # 配对 bootstrap CI（Spearman）
        bs = np.empty(N_BOOT)
        for b in range(N_BOOT):
            bs[b] = spearman(p[boot[b]], y[boot[b]])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        # ΔSpearman vs kNN（配对）
        pkn = arms["kNN_retrieval"]
        dk = np.empty(N_BOOT)
        for b in range(N_BOOT):
            dk[b] = spearman(p[boot[b]], y[boot[b]]) - \
                spearman(pkn[boot[b]], y[boot[b]])
        dlo, dhi = np.percentile(dk, [2.5, 97.5])
        rows.append({"arm": name, "RMSE": round(rmse, 4),
                     "MAE": round(mae, 4), "Spearman": round(rho_s, 3),
                     "Spearman_CI": "%.3f-%.3f" % (lo, hi),
                     "Pearson": round(rho_p, 3),
                     "AUROC": round(auc, 3), "AUPRC": round(auprc, 3),
                     "prec@71": round(prec, 3), "rec@71": round(rec, 3),
                     "tail_bias": round(bias, 4),
                     "calib_slope": round(slope, 2),
                     "dSpearman_vs_kNN_CI": "%.3f-%.3f" % (dlo, dhi)})
    order_metrics = {"global_mean": 0, "kNN_retrieval": 1,
                     "GNN+retrieval": 2}
    rows.sort(key=lambda r: order_metrics.get(r["arm"], 9) if
              order_metrics.get(r["arm"], 9) < 9 else -r["Spearman"])
    with open(OUT + "/model_comparison.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    print("[m05b] model_comparison.tsv %d 臂完成" % len(rows), flush=True)

    # ---- 输入信息审计 ----
    info = {
        "global_mean": ("none", "C", "label prior only"),
        "kNN_retrieval": ("measured LFC signatures + retrieval", "B",
                          "measured mean response of train genes"),
        "GNN+retrieval": ("measured LFC + GO graph + retrieval", "B",
                          "measured mean + gene-set structure"),
        "scGPT嵌入": ("pretrained static gene embedding", "C",
                      "gene-prior only"),
        "scGPT嵌入+检索": ("pretrained embedding + retrieval", "B+C",
                           "gene prior + measured neighbors"),
        "scGPT嵌入+LFC+检索": ("pretrained + LFC + retrieval", "B+C", ""),
        "条件嵌入": ("pretrained condition embedding", "C", "gene-prior only"),
        "条件嵌入+检索": ("condition embedding + retrieval", "B+C", ""),
        "条件嵌入+LFC+检索": ("condition + LFC + retrieval", "B+C", ""),
        "GEARS嵌入": ("GEARS trained embedding", "C", "gene-prior only"),
        "GEARS嵌入+检索": ("GEARS + retrieval", "B+C", ""),
        "GEARS+LFC+检索": ("GEARS + LFC + retrieval", "B+C", ""),
        "Lingshu嵌入": ("Lingshu ESM2 embedding", "C", "gene-prior only"),
        "Lingshu嵌入+检索": ("Lingshu + retrieval", "B+C", ""),
        "Lingshu+LFC+检索": ("Lingshu + LFC + retrieval", "B+C", ""),
        "GO_knn": ("GO term features + retrieval", "C",
                   "gene-set structure only"),
        "random_knn": ("random embedding + retrieval", "C",
                       "null: no information"),
        "Ridge": ("measured LFC signatures", "B", "linear on measured mean"),
        "MLP": ("measured LFC signatures", "B", "nonlinear on measured mean"),
        "expr_ridge": ("gene mean expression", "C",
                       "expression level only"),
    }
    irows = []
    for name, p in arms.items():
        if name not in info:
            continue
        irows.append({"arm": name, "input": info[name][0],
                      "task": info[name][1], "note": info[name][2]})
    with open(OUT + "/input_information_audit.tsv", "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=irows[0].keys())
        w.writeheader()
        w.writerows(irows)
    print("M05B_DONE")


if __name__ == "__main__":
    main()
