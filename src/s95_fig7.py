# -*- coding: utf-8 -*-
"""s95_fig7.py — Fig. 7 TailRisk-Atlas 四层架构图（不含图例；图例信息见图注）。"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
FIG = os.path.join(ROOT, "figures")

LAYERS = [
    ("1", "Single-cell\nperturbation atlases", "raw counts, controls",
     "#4C72B0"),
    ("2", "Per-cell severity\nscoring", "control-calibrated pathway z",
     "#55A868"),
    ("3", "Dual-track profiles", "mean n_DEG +\nsevere-cell tail", "#C44E52"),
    ("4", "Query services", "lookup, retrieval/GNN,\nwarning report",
     "#8172B2"),
]


def main():
    fig, ax = plt.subplots(figsize=(11.5, 3.4))
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 3.6)
    ax.axis("off")

    w, h = 2.5, 2.2
    y0 = 1.15
    xs = [0.4, 3.5, 6.6, 9.7]
    for (num, title, sub, color), x in zip(LAYERS, xs):
        box = FancyBboxPatch((x, y0), w, h,
                             boxstyle="round,pad=0.08,rounding_size=0.12",
                             facecolor=color, edgecolor="black", lw=0.8,
                             alpha=0.92)
        ax.add_patch(box)
        ax.text(x + w / 2, y0 + h - 0.45, title, ha="center", va="center",
                fontsize=10.5, color="white", weight="bold")
        ax.text(x + w / 2, y0 + 0.55, sub, ha="center", va="center",
                fontsize=8.5, color="white")
        ax.text(x + w / 2, y0 + h + 0.18, num, ha="center", va="center",
                fontsize=12, color="black", weight="bold")
        ax.text(x + w / 2, y0 + h - 0.45 - 0.0, "", ha="center")

    # 层间箭头
    for i in range(3):
        x1 = xs[i] + w + 0.08
        x2 = xs[i + 1] - 0.08
        arrow = FancyArrowPatch((x1, y0 + h / 2), (x2, y0 + h / 2),
                                arrowstyle="-|>", mutation_scale=18,
                                color="black", lw=1.2)
        ax.add_patch(arrow)

    fig.tight_layout()
    out = os.path.join(FIG, "fig7_atlas_structure.png")
    fig.savefig(out, dpi=300)
    print("[s95] ->", out)
    plt.close(fig)


if __name__ == "__main__":
    main()
