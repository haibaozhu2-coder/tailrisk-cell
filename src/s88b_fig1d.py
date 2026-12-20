# -*- coding: utf-8 -*-
"""s88b_fig1d.py — Fig 1d：PPRC1 损伤程序跨筛选复现（essential vs gwps 模块 d 谱散点）。"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")


def main():
    ess = pd.read_csv(os.path.join(RES, "pprc1_module_d.csv"),
                      encoding="utf-8-sig").set_index("module")
    gw = pd.read_csv(os.path.join(RES, "pprc1_gwps_module_d.csv"),
                     encoding="utf-8-sig").set_index("module")
    shared = sorted(set(ess.index) & set(gw.index))
    x = ess.loc[shared, "cohen_d"].values.astype(float)
    y = gw.loc[shared, "cohen_d"].values.astype(float)
    rho, p = spearmanr(x, y)

    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    ax.scatter(x, y, s=14, color="#4C72B0", edgecolor="black", linewidth=0.3,
               alpha=0.75)
    # 标注代表性模块：引线连接，文字沿"点−聚簇中心"方向外推，不覆盖点；
    # 被标注点用醒目色重绘（区分于其余点）
    centroid = np.array([np.mean(x), np.mean(y)])
    label_modules = ["KEGG_MEDICUS_REFERENCE_TRANSLATION_INITIATION",
                     "HALLMARK_G2M_CHECKPOINT", "HALLMARK_E2F_TARGETS",
                     "HALLMARK_P53_PATHWAY", "HALLMARK_MITOTIC_SPINDLE",
                     "HALLMARK_APOPTOSIS", "HALLMARK_DNA_REPAIR"]
    labeled = [nm for nm in label_modules if nm in shared]
    ax.scatter(ess.loc[labeled, "cohen_d"].astype(float),
               gw.loc[labeled, "cohen_d"].astype(float),
               s=42, color="#C0392B", edgecolor="black", linewidth=0.6,
               zorder=5, label="annotated modules")
    ax.legend(fontsize=7, loc="lower right", framealpha=0.9)
    for nm in labeled:
        px = ess.loc[nm, "cohen_d"]
        py = gw.loc[nm, "cohen_d"]
        v = np.array([px, py]) - centroid
        n = np.linalg.norm(v)
        v = v / n if n > 1e-6 else np.array([1.0, 1.0])
        short = nm.split("_", 1)[-1].replace("_", " ")
        ax.annotate(short, (px, py), xytext=(px + v[0] * 1.15,
                                             py + v[1] * 1.15),
                    fontsize=7,
                    arrowprops=dict(arrowstyle="-", color="#C0392B",
                                    lw=0.7, shrinkA=4, shrinkB=3),
                    ha="center", va="center")
    ax.plot([-3, 1.5], [-3, 1.5], color="gray", lw=0.7, ls="--")
    ax.axhline(0, color="gray", lw=0.5)
    ax.axvline(0, color="gray", lw=0.5)
    ax.set_xlim(-3.7, 2.6)
    ax.set_ylim(-3.7, 2.5)
    ax.text(0.03, 0.96,
            "n = %d shared modules\nSpearman %.2f\nP = %.1g" %
            (len(shared), rho, p),
            transform=ax.transAxes, fontsize=9, va="top",
            bbox=dict(boxstyle="round", fc="white", ec="gray", alpha=0.85))
    ax.set_xlabel("PPRC1 severe-vs-non-severe effect (Cohen's d)\n"
                  "K562 essential screen")
    ax.set_ylabel("Same effect (Cohen's d)\nK562 gwps screen")
    ax.set_title("PPRC1 damage program reproduces across screens", fontsize=10)
    ax.tick_params(labelsize=7)
    fig.tight_layout()
    out = os.path.join(FIG, "fig1d_pprc1_crossscreen.png")
    fig.savefig(out, dpi=300)
    print("[s88b] ->", out)
    plt.close(fig)


if __name__ == "__main__":
    main()
