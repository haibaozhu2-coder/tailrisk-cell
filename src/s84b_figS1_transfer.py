# -*- coding: utf-8 -*-
"""s84b_figS1_transfer.py — Fig. S1 外部传递散点：同细胞系跨实验室 vs 跨细胞系/系统。

三面板：K562×Adamson（同细胞系、独立实验室）、K562×RPE1（跨细胞系）、
K562×Frangieh（跨系统、Cas9 镶嵌）。y/x 均为 severe-cell rate95
（Frangieh 用 edited_rate95）。Spearman 由脚本实时计算（不再硬编码）。
"""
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


def shared_index(a, b, col_a, col_b):
    s = sorted(set(a.index) & set(b.index))
    return s


def main():
    k562 = pd.read_csv(os.path.join(RES, "tail_table.csv"))
    k562 = k562[~k562["condition"].duplicated()].set_index("condition")
    rpe1 = pd.read_csv(os.path.join(RES, "rpe1_tail_table.csv"))
    rpe1 = rpe1[~rpe1["condition"].duplicated()].set_index("condition")
    adamson = pd.read_csv(os.path.join(RES, "adamson_growth_tail_table.csv"))
    adamson = adamson[adamson["n_cells"] >= 30].copy()
    adamson["gene"] = adamson["condition"].str.replace(r"_p\w+$", "", regex=True)
    adamson = adamson[~adamson["gene"].duplicated()].set_index("gene")
    fr = pd.read_csv(os.path.join(RES, "frangieh_mosaic.csv"))
    fr = fr.loc[fr.groupby("gene")["ratio"].idxmax()].set_index("gene")

    panels = [
        ("K562 (Replogle 2022) × Adamson 2016", k562, adamson, "rate95", "rate95",
         "same cell line, independent lab"),
        ("K562 (Replogle 2022) × RPE1 (Replogle 2022)", k562, rpe1, "rate95", "rate95",
         "different cell line"),
        ("K562 (Replogle 2022) × Frangieh 2021", k562, fr, "rate95", "edited_rate95",
         "different system (Cas9 mosaic)"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.0), sharey=True)
    for ax, (title, A, B, ca, cb, note) in zip(axes, panels):
        s = sorted(set(A.index) & set(B.index))
        x = A.loc[s, ca].values.astype(float)
        y = B.loc[s, cb].values.astype(float)
        rho, p = spearmanr(x, y)
        ax.scatter(x, y, s=26, color="#4C72B0", edgecolor="black", linewidth=0.4)
        ax.plot([0, 1], [0, 1], color="gray", lw=0.6, ls="--", alpha=0.6)
        ax.axhline(0.05, color="#C0392B", lw=0.6, ls=":")
        ax.axvline(0.05, color="#C0392B", lw=0.6, ls=":")
        ax.set_title("%s\n%s" % (title, note), fontsize=8)
        ax.text(0.03, 0.93, "n=%d\nSpearman %.2f\nP=%s" %
                (len(s), rho, ("%.2g" % p) if p >= 0.001 else "%.1g" % p),
                transform=ax.transAxes, fontsize=8, va="top",
                bbox=dict(boxstyle="round", fc="white", ec="gray", alpha=0.8))
        ax.tick_params(labelsize=7)
        if ax is axes[0]:
            ax.set_ylabel("severe-cell rate95 (second dataset)", fontsize=8)
        ax.set_xlabel("severe-cell rate95 (K562 atlas)", fontsize=8)
    fig.tight_layout()
    out = os.path.join(FIG, "figS1_external_transfer.png")
    fig.savefig(out, dpi=300)
    print("[s84b] ->", out)
    plt.close(fig)


if __name__ == "__main__":
    main()
