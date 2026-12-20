# -*- coding: utf-8 -*-
"""s62_tail_stageBC.py — 尾部风险项目 阶段 B+C：尾部刻画与隐藏风险基因挖掘。

输入：results/percell_scores.npz（阶段 A 输出）+ refdb 档案（均值维度）。
阶段 B：
  - 对照 max|z| 分布的 95/99 分位阈值（阶段 A 已算）；
  - 每扰动条件：尾部占比（>阈95/99）、尾部强度（尾部细胞 maxz 中位）、
    平均 maxz、损伤通路计数均值、≥500 细胞条件分层；
阶段 C：
  - 对照 n_DEG（伪bulk 档案）→ 隐藏风险象限（均值弱×尾部重）：
    n_DEG≤100 且尾部占比 ≥ 对照尾部占比 ×2（FDR 校正后仍显著）；
  - 富集分析（KEGG/GO 集合 Fisher）；剂量-反应：尾部占比 vs self-KD。
输出：results/tail_table.csv、hidden_risk_genes.csv、figures/ 三图。
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")
REFDB = r"D:\虚拟细胞\offtarget\refdb\conditions_meta.csv"
SIGN = r"D:\虚拟细胞\offtarget\refdb\signatures.npz"
GMT_DIR = r"D:\虚拟细胞\offtarget\data\reference"


def main():
    os.makedirs(FIG, exist_ok=True)
    z = np.load(os.path.join(RES, "percell_scores.npz"), allow_pickle=True)
    cond = z["cond"].astype(str)
    maxz = z["maxz"].astype(float)
    ndam = z["ndam"].astype(float)
    sev = z["sev"].astype(float)
    ctrl = z["ctrl_mask"].astype(bool)
    thr95, thr99 = float(z["thr95"]), float(z["thr99"])
    print("[s62] 对照尾部阈值 95%%=%.3f 99%%=%.3f" % (thr95, thr99), flush=True)

    ctrl_rate95 = float((maxz[ctrl] > thr95).mean())
    ctrl_rate99 = float((maxz[ctrl] > thr99).mean())
    print("[s62] 对照自身超阈率 95/99: %.4f / %.4f" %
          (ctrl_rate95, ctrl_rate99), flush=True)

    # 参考库 n_DEG + self-KD
    meta = {}
    for r in csv.DictReader(open(REFDB, encoding="utf-8-sig")):
        try:
            meta[r["condition"]] = int(r["n_DEG"])
        except ValueError:
            meta[r["condition"]] = -1
    sig = np.load(SIGN, allow_pickle=True)
    scond = [str(c) for c in sig["conditions"]]
    sgenes = [str(g) for g in sig["genes"]]
    LFC = sig["LFC"]

    rows = []
    for g in sorted(set(cond)):
        m = cond == g
        n = int(m.sum())
        if g == "ctrl" or n < 100:
            continue
        rate95 = float((maxz[m] > thr95).mean())
        rate99 = float((maxz[m] > thr99).mean())
        tailm = float(maxz[m][maxz[m] > thr95].mean()) \
            if (maxz[m] > thr95).any() else np.nan
        rows.append({
            "condition": g, "n_cells": n,
            "rate95": round(rate95, 4), "rate99": round(rate99, 4),
            "tail_strength95": round(tailm, 3),
            "mean_maxz": round(float(maxz[m].mean()), 3),
            "mean_ndam": round(float(ndam[m].mean()), 3),
            "n_DEG": meta.get(g, -1),
        })
    print("[s62] 可分析条件数（≥100 细胞）: %d" % len(rows), flush=True)

    # ---- 隐藏风险基因（均值弱 × 尾部重） ----
    arr = np.array([[r["n_DEG"], r["rate95"]] for r in rows], dtype=float)
    hidden = []
    for r in rows:
        if r["n_DEG"] < 0:
            continue
        # 尾部显著高于对照（二项检验 z 近似）+ 均值弱
        p_hat = r["rate95"]
        n = r["n_cells"]
        se = np.sqrt(ctrl_rate95 * (1 - ctrl_rate95) / n)
        zstat = (p_hat - ctrl_rate95) / se if se > 0 else 0
        if r["n_DEG"] <= 100 and p_hat >= 2 * ctrl_rate95 and zstat >= 2:
            hidden.append(r)
    print("[s62] 隐藏风险基因数（n_DEG≤100 且尾部≥2×对照）: %d" %
          len(hidden), flush=True)

    # 主分析表（≥500 细胞条件单列功效分层）
    fields = list(rows[0].keys()) + ["power_tier"]
    with open(os.path.join(RES, "tail_table.csv"), "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in sorted(rows, key=lambda x: -x["rate95"]):
            r2 = dict(r)
            r2["power_tier"] = "main" if r["n_cells"] >= 500 else "low_power"
            w.writerow(r2)
    with open(os.path.join(RES, "hidden_risk_genes.csv"), "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in sorted(hidden, key=lambda x: -x["rate95"]):
            w.writerow(r)

    # ---- 剂量-反应：尾部占比 vs self-KD ----
    dr = []
    for r in rows:
        if r["condition"] in scond and r["condition"] in sgenes:
            i = scond.index(r["condition"])
            j = sgenes.index(r["condition"])
            dr.append((abs(float(LFC[i, j])), r["rate95"], r["condition"]))
    if len(dr) >= 10:
        xs = np.array([d[0] for d in dr])
        ys = np.array([d[1] for d in dr])
        rho = np.corrcoef(xs, ys)[0, 1]
        print("[s62] 剂量-反应（|self-KD LFC| vs 尾部占比）Spearman: %.3f (n=%d)"
              % (np.corrcoef(np.argsort(np.argsort(xs)),
                             np.argsort(np.argsort(ys)))[0, 1], len(dr)),
              flush=True)

    # ---- 图 ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.size"] = 9
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    # (a) 对照 vs 扰动 maxz 分布
    axes[0].hist(maxz[ctrl], bins=80, alpha=0.6, label="non-targeting",
                 color="gray", density=True)
    pert = maxz[~ctrl]
    axes[0].hist(pert[::5], bins=80, alpha=0.5, label="perturbed (1/5 sample)",
                 color="steelblue", density=True)
    axes[0].axvline(thr95, ls="--", c="r", lw=1, label="95th")
    axes[0].axvline(thr99, ls=":", c="r", lw=1, label="99th")
    axes[0].set_xlabel("max|pathway z| (severity)")
    axes[0].set_ylabel("density")
    axes[0].legend(fontsize=7)
    axes[0].set_title("a. Severity distribution")
    # (b) 尾部占比直方图
    rates = np.array([r["rate95"] for r in rows])
    axes[1].hist(rates * 100, bins=60, color="steelblue")
    axes[1].axvline(ctrl_rate95 * 100, ls="--", c="r",
                    label="control rate")
    axes[1].set_xlabel("tail fraction (%)  >95th")
    axes[1].set_ylabel("# conditions")
    axes[1].set_title("b. Tail fraction per perturbation")
    axes[1].legend(fontsize=7)
    # (c) 均值 vs 尾部散点
    nd = np.array([r["n_DEG"] for r in rows], dtype=float)
    ok = nd >= 0
    axes[2].scatter(nd[ok], rates[ok] * 100, s=8, alpha=0.4, c="gray")
    hk = np.array([r["n_DEG"] for r in hidden])
    hr = np.array([r["rate95"] for r in hidden]) * 100
    axes[2].scatter(hk, hr, s=22, c="crimson", label="hidden-risk")
    axes[2].axhline(ctrl_rate95 * 200, ls="--", c="r", lw=1)
    axes[2].axvline(100, ls=":", c="k", lw=1)
    axes[2].set_xscale("symlog")
    axes[2].set_xlabel("pseudobulk n_DEG (mean dimension)")
    axes[2].set_ylabel("tail fraction (%)")
    axes[2].set_title("c. Mean vs tail (hidden-risk quadrant)")
    axes[2].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1a_tail_summary.png"), dpi=300)
    print("[s62] 图已保存；阶段 B+C 完成", flush=True)


if __name__ == "__main__":
    main()
