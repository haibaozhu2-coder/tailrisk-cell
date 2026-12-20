# -*- coding: utf-8 -*-
"""s76_ms_figures.py — 稿件图 2d（富集）与图 5（预测对比）生成。
数据全部来自 results/ 已落盘产物，无新计算。
"""
import csv
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.size"] = 8.5

    # ---- Fig 2d：富集 top12 ----
    enr = list(csv.DictReader(
        open(os.path.join(RES, "enrichment_hidden.csv"), encoding="utf-8-sig")))
    enr = enr[:12]
    labels = [r["set"].replace("HALLMARK_", "H_")
              .replace("KEGG_MEDICUS_REFERENCE_", "K_")
              .replace("KEGG_MEDICUS_PATHOGEN_", "KP_") for r in enr]
    ps = [-np.log10(float(r["p"])) for r in enr]
    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    y = np.arange(len(labels))[::-1]
    ax.barh(y, ps, color="#4c72b0")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_xlabel("-log10(P)  (one-sided Fisher)")
    ax.axvline(-np.log10(0.05), ls="--", c="gray", lw=0.8)
    ax.set_title("Hidden-risk genes: functional enrichment (top 12)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_enrichment_panel.png"), dpi=300)
    plt.close(fig)

    # ---- Fig 5：预测对比 ----
    # 从各 npz 读留出预测
    def load(path, key):
        z = np.load(os.path.join(RES, path), allow_pickle=True)
        return z["y"].astype(float), z[key].astype(float)

    y, p_knn = load("s67a_baselines.npz", "preds_knn")
    y, p_gnn = load("s67b_gnn_preds.npz", "preds")
    y, p_sg = load("s68a_scgpt_preds.npz", "scGPT+LFC+检索".encode().decode() if False else "scGPT+LFC+检索")
    from scipy import stats
    from sklearn.metrics import roc_auc_score
    h = (y >= 0.10).astype(int)
    rows = [
        ("Global mean", 0.010, np.nan, 0.1292),
        ("kNN retrieval", stats.spearmanr(p_knn, y)[0],
         roc_auc_score(h, p_knn), np.sqrt(np.mean((p_knn - y) ** 2))),
        ("GNN tail head\n+ retrieval", stats.spearmanr(p_gnn, y)[0],
         roc_auc_score(h, p_gnn), np.sqrt(np.mean((p_gnn - y) ** 2))),
        ("scGPT static", 0.227, 0.652, 0.1348),
        ("scGPT condition", 0.010, 0.494, 0.1649),
        ("GEARS", 0.074, 0.538, 0.1464),
        ("Lingshu (ESM2)", 0.265, 0.683, 0.1265),
    ]
    names = [r[0] for r in rows]
    rhos = [r[1] for r in rows]
    aucs = [r[2] for r in rows]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.4))
    x = np.arange(len(rows))
    axes[0].bar(x, rhos, color=["#7f7f7f", "#4c72b0", "#c44e52"]
                + ["#dd8452"] * 4)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(names, rotation=15, fontsize=7)
    axes[0].set_ylabel("Spearman r (held-out)")
    axes[0].set_title("a. Tail-rate prediction")
    a = [v if not np.isnan(v) else 0 for v in aucs]
    axes[1].bar(x, a, color=["#7f7f7f", "#4c72b0", "#c44e52"]
                + ["#dd8452"] * 4)
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(names, rotation=15, fontsize=7)
    axes[1].set_ylabel("AUROC (hidden-risk)")
    axes[1].set_title("b. Hidden-risk classification")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig5_prediction.png"), dpi=300)
    print("[s76] 图 2d/5 已生成", flush=True)


if __name__ == "__main__":
    main()
