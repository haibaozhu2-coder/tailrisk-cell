# -*- coding: utf-8 -*-
"""s65_tail_cross_dataset.py — 跨数据集重复（RPE1 / Norman），阶段 A+B+C 一体化。

用法: python -X utf8 s65_tail_cross_dataset.py rpe1|norman
- rpe1：GPU 处理版 h5ad（162,733×5,000，X 已是 log1p 归一化层，无原始计数）
  → 不做 CP10K，直接对照基准 z；obs['condition'] = GENE+ctrl/ctrl；
- norman：91,205×5,045，layers['counts'] 原始计数 → log1p(CP10K)；
  条件标签 = obs 的扰动列（载入时探测）。
输出：results/{ds}_percell_scores.npz / {ds}_tail_table.csv /
      {ds}_hidden_risk_genes.csv + figures/fig_{ds}_tail.png
并与 K562 隐藏风险清单比对（重叠基因 + 方向一致性）。
"""
import csv
import gzip
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")
DATA = os.path.join(ROOT, "data")
GMT_DIR = r"D:\虚拟细胞\offtarget\data\reference"
REFDB = r"D:\虚拟细胞\offtarget\refdb\conditions_meta.csv"
CHUNK = 20_000
Z_THR = 3.0

CFG = {
    "rpe1": {
        "path": os.path.join(DATA, "replogle_rpe1", "replogle_rpe1_essential",
                             "perturb_processed.h5ad"),
        "norm": "log1p",      # X 已是 log1p 归一化层
        "cond_col": "condition",
        "ctrl_vals": ("ctrl", "non-targeting", "NT"),
        "min_cells": 100,
        "refdb": r"D:\虚拟细胞\offtarget\refdb_rpe1\conditions_meta.csv",
    },
    "norman": {
        "path": os.path.join(DATA, "norman", "norman", "perturb_processed.h5ad"),
        "norm": "cp10k",      # layers['counts'] 原始计数
        "cond_col": None,     # 载入时探测
        "ctrl_vals": ("ctrl", "control", "non-targeting", "NT"),
        "min_cells": 100,
        "refdb": r"D:\虚拟细胞\offtarget\refdb_norman\conditions_meta.csv",
    },
}


def load_gmts():
    sets = {}
    for fname in ("h.all.v2023.2.Hs.symbols.gmt",
                  "c2.cp.kegg_medicus.v2023.2.Hs.symbols.gmt"):
        p = os.path.join(GMT_DIR, fname)
        opener = gzip.open if fname.endswith(".gz") else open
        with opener(p, "rt", encoding="utf-8") as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if parts[0] not in sets:
                    sets[parts[0]] = set(parts[2:])
    return sets


def main():
    ds = sys.argv[1] if len(sys.argv) > 1 else "rpe1"
    cfg = CFG[ds]
    import anndata as ad
    import scipy.sparse as sp
    os.makedirs(RES, exist_ok=True)
    os.makedirs(FIG, exist_ok=True)

    print("[s65:%s] 载入 %s" % (ds, cfg["path"]), flush=True)
    A = ad.read_h5ad(cfg["path"], backed="r")
    print("[s65:%s] shape %s；obs 列 %s" % (ds, A.shape, list(A.obs.columns)),
          flush=True)

    # 条件标签探测
    if cfg["cond_col"]:
        cond = A.obs[cfg["cond_col"]].astype(str).values
    else:
        for cand in ("gene", "condition", "perturbation", "guide"):
            if cand in A.obs:
                cond = A.obs[cand].astype(str).values
                print("[s65:%s] 条件列=%s" % (ds, cand), flush=True)
                break
        else:
            raise KeyError("未找到条件列")
    uniq = np.unique(cond)
    ctrl_mask = np.isin(cond, list(cfg["ctrl_vals"]))
    print("[s65:%s] 条件数 %d；对照 %d 细胞" %
          (ds, len(uniq), int(ctrl_mask.sum())), flush=True)

    genes = ([str(g) for g in A.var["gene_name"]]
             if "gene_name" in A.var else [str(g) for g in A.var_names])
    print("[s65:%s] 基因名来源: %s（前3: %s）" %
          (ds, "gene_name" if "gene_name" in A.var else "var_names",
           genes[:3]), flush=True)
    n_cells, n_genes = A.shape

    def get_Xn(rows):
        if cfg["norm"] == "log1p":
            Xs = A.X[rows]
            Xn = np.asarray(Xs.toarray() if sp.issparse(Xs) else Xs,
                            dtype=np.float32)
            return Xn
        Xs = A.layers["counts"][rows]
        Xc = np.asarray(Xs.toarray() if sp.issparse(Xs) else Xs,
                        dtype=np.float32)
        tot = Xc.sum(axis=1, keepdims=True)
        tot[tot == 0] = 1.0
        return np.log1p(Xc / tot * 1e4)

    # 对照基准（log 空间）
    ctrl_idx = np.flatnonzero(ctrl_mask)
    Xn_ctrl = get_Xn(ctrl_idx)
    mean = Xn_ctrl.mean(axis=0).astype(np.float64)
    sd = Xn_ctrl.std(axis=0).astype(np.float64)
    del Xn_ctrl
    sd[sd < 1e-8] = 1.0

    # 通路矩阵
    sets = load_gmts()
    gene_idx = {g: i for i, g in enumerate(genes)}
    rows_i, cols_j, vals = [], [], []
    names = []
    for name, gset in sorted(sets.items()):
        idx = [gene_idx[g] for g in gset if g in gene_idx]
        if len(idx) < 10:
            continue
        w = 1.0 / np.sqrt(len(idx))
        rows_i.extend(idx)
        cols_j.extend([len(names)] * len(idx))
        vals.extend([w] * len(idx))
        names.append(name)
    n_path = len(names)
    M = sp.csr_matrix((vals, (rows_i, cols_j)),
                      shape=(n_genes, n_path), dtype=np.float32)

    P = np.zeros((n_cells, n_path), dtype=np.float32)
    for lo in range(0, n_cells, CHUNK):
        hi = min(lo + CHUNK, n_cells)
        Zc = (get_Xn(np.arange(lo, hi)) - mean.astype(np.float32)) \
            / sd.astype(np.float32)
        P[lo:hi] = Zc @ M
        if lo % (CHUNK * 5) == 0:
            print("[s65:%s] 分块 %d/%d" % (ds, hi, n_cells), flush=True)

    maxz = np.abs(P).max(axis=1)
    ndam = (np.abs(P) > Z_THR).sum(axis=1)
    thr95, thr99 = np.percentile(maxz[ctrl_mask], [95, 99])
    ctrl_rate95 = float((maxz[ctrl_mask] > thr95).mean())
    print("[s65:%s] 阈值 95/99 = %.3f/%.3f；对照率 %.4f" %
          (ds, thr95, thr99, ctrl_rate95), flush=True)
    np.savez_compressed(os.path.join(RES, ds + "_percell_scores.npz"),
                        cond=cond, maxz=maxz, ndam=ndam,
                        thr95=thr95, thr99=thr99, ctrl_mask=ctrl_mask)

    # 阶段 B+C（n_DEG 用该数据集自己的档案：rpe1→refdb_rpe1，norman→refdb_norman）
    meta = {}
    for r in csv.DictReader(open(cfg["refdb"], encoding="utf-8-sig")):
        try:
            meta[r["condition"]] = int(r["n_DEG"])
        except ValueError:
            meta[r["condition"]] = -1
    print("[s65:%s] 档案来源 %s：%d 条件" %
          (ds, os.path.basename(cfg["refdb"]), len(meta)), flush=True)
    rows = []
    for g in sorted(set(cond)):
        m = cond == g
        n = int(m.sum())
        if g in cfg["ctrl_vals"] or n < cfg["min_cells"]:
            continue
        if g.endswith("+ctrl"):
            g_clean = g[:-5]          # "GENE+ctrl" -> "GENE"
        elif "+" in g:
            continue                  # Norman 双基因组合，单基因分析排除
        else:
            g_clean = g
        rate95 = float((maxz[m] > thr95).mean())
        tailm = float(maxz[m][maxz[m] > thr95].mean()) \
            if (maxz[m] > thr95).any() else np.nan
        rows.append({"condition": g_clean, "n_cells": n,
                     "rate95": round(rate95, 4),
                     "tail_strength95": round(tailm, 3),
                     "mean_maxz": round(float(maxz[m].mean()), 3),
                     "mean_ndam": round(float(ndam[m].mean()), 3),
                     "n_DEG": meta.get(g_clean, -1)})
    hidden = []
    for r in rows:
        if r["n_DEG"] < 0:
            continue
        se = np.sqrt(ctrl_rate95 * (1 - ctrl_rate95) / r["n_cells"])
        zstat = (r["rate95"] - ctrl_rate95) / se if se > 0 else 0
        if r["n_DEG"] <= 100 and r["rate95"] >= 2 * ctrl_rate95 and zstat >= 2:
            hidden.append(r)
    print("[s65:%s] 可分析条件 %d；隐藏风险基因 %d" %
          (ds, len(rows), len(hidden)), flush=True)
    with open(os.path.join(RES, ds + "_tail_table.csv"), "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(sorted(rows, key=lambda x: -x["rate95"]))
    with open(os.path.join(RES, ds + "_hidden_risk_genes.csv"), "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(sorted(hidden, key=lambda x: -x["rate95"]))
    for r in sorted(hidden, key=lambda x: -x["rate95"])[:15]:
        print("   %-9s n_DEG=%-4s 尾部=%.1f%% n=%d" %
              (r["condition"], r["n_DEG"], 100 * r["rate95"], r["n_cells"]),
              flush=True)

    # 与 K562 清单比对
    k562h = set(r["condition"] for r in csv.DictReader(
        open(os.path.join(RES, "hidden_risk_genes.csv"),
             encoding="utf-8-sig")))
    ov = sorted(set(r["condition"] for r in hidden) & k562h)
    print("[s65:%s] 与 K562 隐藏风险清单重叠 %d/%d：%s" %
          (ds, len(ov), len(hidden), ov[:15]), flush=True)
    np.save(os.path.join(RES, ds + "_overlap_k562.npy"),
            np.array(list(set(r["condition"] for r in hidden) & k562h)))

    # 图
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(9, 4))
    rates = np.array([r["rate95"] for r in rows])
    axes[0].hist(rates * 100, bins=50, color="steelblue")
    axes[0].axvline(ctrl_rate95 * 100, ls="--", c="r")
    axes[0].set_xlabel("tail fraction (%)  >95th")
    axes[0].set_title("%s: tail fraction per perturbation" % ds)
    nd = np.array([r["n_DEG"] for r in rows], dtype=float)
    ok = nd >= 0
    axes[1].scatter(nd[ok], rates[ok] * 100, s=8, alpha=0.4, c="gray")
    hk = np.array([r["n_DEG"] for r in hidden])
    hr = np.array([r["rate95"] for r in hidden]) * 100
    axes[1].scatter(hk, hr, s=22, c="crimson", label="hidden-risk")
    axes[1].axhline(ctrl_rate95 * 200, ls="--", c="r", lw=1)
    axes[1].set_xscale("symlog")
    axes[1].set_xlabel("pseudobulk n_DEG")
    axes[1].set_ylabel("tail fraction (%)")
    axes[1].legend(fontsize=7)
    axes[1].set_title("%s: mean vs tail" % ds)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_%s_tail.png" % ds), dpi=300)
    print("[s65:%s] 完成" % ds, flush=True)


if __name__ == "__main__":
    main()
