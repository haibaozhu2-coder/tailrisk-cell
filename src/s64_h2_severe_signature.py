# -*- coding: utf-8 -*-
"""s64_h2_severe_signature.py — H2：严重细胞的共同特征提取。

- 严重细胞 = max|z| > 对照 99 分位（thr99）；
- 严重 vs 非严重的通路差分（Cohen's d + 秩和）；
- 严重状态签名 = |d| 最大的通路组合；通路共现（严重细胞内通路分数相关性）；
- 输出：results/severe_signature.csv + figures/fig4_severe_signature.png。
"""
import csv
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")


def main():
    z = np.load(os.path.join(RES, "percell_scores.npz"), allow_pickle=True)
    P = z["P"].astype(np.float32)
    names = [str(n) for n in z["path_names"]]
    maxz = z["maxz"].astype(float)
    ctrl = z["ctrl_mask"].astype(bool)
    thr99 = float(z["thr99"])
    print("[s64] thr99=%.3f；细胞总数 %d" % (thr99, P.shape[0]), flush=True)

    severe = maxz > thr99
    n_sev, n_other = int(severe.sum()), int((~severe).sum())
    print("[s64] 严重细胞 %d（%.2f%%）；非严重 %d" %
          (n_sev, 100.0 * n_sev / P.shape[0], n_other), flush=True)

    # 通路差分（Cohen's d）
    Ps, Po = P[severe], P[~severe]
    ms, mo = Ps.mean(axis=0), Po.mean(axis=0)
    ss, so = Ps.std(axis=0), Po.std(axis=0)
    sp = np.sqrt((ss ** 2 + so ** 2) / 2)
    sp[sp < 1e-6] = 1.0
    d = (ms - mo) / sp
    order = np.argsort(-np.abs(d))
    print("[s64] 严重状态签名 top 20 通路：", flush=True)
    for i in order[:20]:
        print("   %-60s d=%+.2f" % (names[i], d[i]), flush=True)

    rows = []
    for i in order[:60]:
        rows.append({"pathway": names[i], "cohen_d": round(float(d[i]), 3),
                     "mean_severe": round(float(ms[i]), 3),
                     "mean_other": round(float(mo[i]), 3)})
    with open(os.path.join(RES, "severe_signature.csv"), "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # 严重细胞内通路共现（top30 严重相关通路的相关矩阵）
    top30 = order[:30]
    C = np.corrcoef(Ps[:, top30].T)
    np.save(os.path.join(RES, "severe_pathway_corr.npy"),
            np.vstack([np.array(names)[top30], C]))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
    dl = [d[i] for i in order[:20]]
    axes[0].barh(np.arange(20)[::-1], dl,
                 color=["#c0392b" if x > 0 else "#2980b9" for x in dl])
    axes[0].set_yticks(np.arange(20)[::-1])
    axes[0].set_yticklabels([names[i].replace("HALLMARK_", "H_").
                             replace("KEGG_MEDICUS_REFERENCE_", "K_").
                             replace("KEGG_MEDICUS_PATHOGEN_", "KP_")
                             for i in order[:20]], fontsize=6)
    axes[0].axvline(0, c="k", lw=0.7)
    axes[0].set_xlabel("Cohen's d (severe vs other)")
    axes[0].set_title("a. Severe-state pathway signature (top 20)")
    im = axes[1].imshow(C, cmap="RdBu_r", vmin=-0.4, vmax=0.4)
    axes[1].set_title("b. Pathway co-occurrence in severe cells (top 30)")
    axes[1].set_xticks([])
    axes[1].set_yticks([])
    fig.colorbar(im, ax=axes[1], shrink=0.8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig4_severe_signature.png"), dpi=300)
    print("[s64] H2 完成", flush=True)


if __name__ == "__main__":
    main()
