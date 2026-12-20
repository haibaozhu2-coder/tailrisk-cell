# -*- coding: utf-8 -*-
"""s91_fig23_composites.py — 补齐 Fig 2 / Fig 3 缺失面板，生成完整四面板合成图。

Fig 2 (fig2.png): a 均值×尾部散点（隐藏象限）; b 尾率直方图; c top 隐藏风险基因;
                  d 富集 top12（OR）。
Fig 3 (fig3.png): a-b 沿用已验收的 fig3a-b_cycle.png 左右两半;
                  c 调整前后隐藏风险重叠（71→49）; d Papalexi 镜像签名
                  （K562 vs Papalexi 的 E2F/G2M/MITOTIC/MYC 模块 d 对比）。
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")


def fig2():
    atlas = pd.read_csv(os.path.join(RES, "tail_atlas.csv"))
    hr = pd.read_csv(os.path.join(RES, "hidden_risk_genes.csv"))
    enr = pd.read_csv(os.path.join(RES, "enrichment_hidden.csv"))
    enr = enr.sort_values("odds_ratio", ascending=False).head(12)

    fig, axes = plt.subplots(2, 2, figsize=(10, 8))
    # a 均值×尾部
    ax = axes[0, 0]
    ax.scatter(atlas["mean_dim_nDEG"], atlas["tail_rate95"], s=8,
               color="#BDC3C7", alpha=0.6, edgecolor="none",
               label="analyzed genes")
    h = atlas[atlas["hidden_risk"] == 1]
    ax.scatter(h["mean_dim_nDEG"], h["tail_rate95"], s=16,
               color="#C0392B", alpha=0.9, edgecolor="black",
               linewidth=0.3, label="hidden-risk (71)")
    ax.axvline(100, color="gray", lw=0.8, ls="--")
    ax.axhline(0.10, color="gray", lw=0.8, ls="--")
    ax.set_xlabel("Mean dimension (n_DEG)")
    ax.set_ylabel("Severe-cell fraction (rate95)")
    ax.set_title("a  Mean x tail", fontsize=10)
    ax.legend(fontsize=7, loc="upper right")
    ax.tick_params(labelsize=8)
    # b 直方图
    ax = axes[0, 1]
    ax.hist(atlas["tail_rate95"], bins=50, color="#4C72B0", alpha=0.8)
    ax.axvline(0.05, color="#C0392B", lw=1.2, ls="--")
    ax.text(0.05, ax.get_ylim()[1] * 0.9, "  control 5%", color="#C0392B",
            fontsize=8)
    ax.set_xlabel("rate95")
    ax.set_ylabel("Number of genes")
    ax.set_title("b  Tail-rate distribution", fontsize=10)
    ax.tick_params(labelsize=8)
    # c top 基因
    ax = axes[1, 0]
    top = hr.sort_values("rate95", ascending=False).head(12)
    ax.barh(top["condition"][::-1], top["rate95"][::-1], color="#C0392B",
            alpha=0.9)
    ax.axvline(0.05, color="gray", lw=0.8, ls="--")
    ax.set_xlabel("rate95")
    ax.set_title("c  Top hidden-risk genes", fontsize=10)
    ax.tick_params(labelsize=8)
    # d 富集
    ax = axes[1, 1]
    names = [s.replace("HALLMARK_", "").replace("KEGG_MEDICUS_", "").replace(
        "REFERENCE_", "").replace("_", " ").lower()[:34] for s in enr["set"]]
    ax.barh(names[::-1], enr["odds_ratio"][::-1], color="#E8A33D", alpha=0.9)
    ax.set_xlabel("Odds ratio")
    ax.set_title("d  Enrichment (top 12)", fontsize=10)
    ax.tick_params(labelsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2.png"), dpi=300)
    plt.close(fig)
    print("[s91] fig2.png done")


def fig3():
    src = plt.imread(os.path.join(FIG, "fig3a-b_cycle.png"))
    h, w, _ = src.shape
    left, right = src[:, :w // 2], src[:, w // 2:]

    fig, axes = plt.subplots(2, 2, figsize=(10, 8))
    axes[0, 0].imshow(left)
    axes[0, 0].axis("off")
    axes[0, 0].set_title("a  Control severity vs cycling", fontsize=10)
    axes[0, 1].imshow(right)
    axes[0, 1].axis("off")
    axes[0, 1].set_title("b  Severe-cell cycle positions", fontsize=10)

    # c 调整前后重叠
    ax = axes[1, 0]
    hr = pd.read_csv(os.path.join(RES, "hidden_risk_genes.csv"))
    adj = pd.read_csv(os.path.join(RES, "hidden_risk_after_cycle_adjust.csv"))
    n_full = len(hr)
    kept = set(adj["gene"]) & set(hr["condition"])
    n_kept = len(kept)
    ax.bar([0, 1], [n_full, n_kept], width=0.55,
           color=["#4C72B0", "#2E8B57"], edgecolor="black", linewidth=0.5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Full list", "After cycle\nadjustment"], fontsize=9)
    ax.set_ylabel("Hidden-risk genes")
    ax.set_ylim(0, n_full * 1.2)
    for x, v in [(0, n_full), (1, n_kept)]:
        ax.text(x, v + 1.5, str(v), ha="center", fontsize=10)
    ax.set_title("c  Hidden-risk list survives adjustment (69%)", fontsize=10)
    ax.tick_params(labelsize=8)

    # d Papalexi 镜像
    ax = axes[1, 1]
    d = np.load(os.path.join(RES, "papalexi_severe_d.npz"),
                allow_pickle=True)
    pnames = [str(s) for s in d["path_names"]]
    dpap = d["d_papalexi"]
    k562 = pd.read_csv(os.path.join(RES, "severe_signature.csv")).set_index(
        "pathway")["cohen_d"].to_dict()
    mods = ["HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT",
            "HALLMARK_MITOTIC_SPINDLE", "HALLMARK_MYC_TARGETS_V1"]
    vals_k, vals_p = [], []
    labs = []
    for m in mods:
        k = k562.get(m)
        p = dpap[pnames.index(m)] if m in pnames else None
        if k is None or p is None:
            continue
        vals_k.append(k)
        vals_p.append(p)
        labs.append(m.replace("HALLMARK_", "").replace("_", " ").title())
    x = np.arange(len(labs))
    ax.bar(x - 0.2, vals_k, 0.4, color="#4C72B0", label="K562 (primary)",
           edgecolor="black", linewidth=0.4)
    ax.bar(x + 0.2, vals_p, 0.4, color="#C0392B", label="Papalexi (IFN-γ)",
           edgecolor="black", linewidth=0.4)
    ax.axhline(0, color="gray", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(labs, fontsize=8, rotation=15)
    ax.set_ylabel("Severe-vs-other Cohen's d")
    ax.set_title("d  Mirror signature in an IFN-γ-stimulated screen",
                 fontsize=10)
    ax.legend(fontsize=7)
    ax.tick_params(labelsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig3.png"), dpi=300)
    plt.close(fig)
    print("[s91] fig3.png done")


if __name__ == "__main__":
    fig2()
    fig3()
