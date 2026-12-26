# -*- coding: utf-8 -*-
"""m01e_batch_standardization.py — Module 01: 逐批次对照标准化稳健性（长时任务）。

主口径（s61）以全部 48 批的对照合并统计 mean/sd；本脚本改以每个批次自己的
对照细胞统计（逐批标准化），重算全部 310,385 细胞的 max|z|，回答：
  a) 阈值是否随批次标准化移动（批次吸收 vs 批次校正）；
  b) 隐藏风险清单对批次口径的稳健性（重叠率）；
  c) 条件级 rate95 在两口径下的相关性。

流程：backed 载入 → 对照细胞按批分组算 mean/sd（log1p CP10K 空间）→
      分块逐细胞 Zc_batch @ M → maxz_batch → 阈值/条件尾部率/隐藏风险。
输出：m01_batch_maxz.npz（逐细胞分）、m01_batch_summary.tsv。
"""
import csv
import gzip
import os

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
H5AD = BASE + "/scperturb_gene_ReplogleWeissman2022_K562_essential.h5ad"
GMT_DIR = BASE + "/offtarget/data/reference"
OUT = BASE + "/tailrisk_m01/out"
REFDB = BASE + "/offtarget/refdb/conditions_meta.csv"
CHUNK = 20000
Z_THR = 3.0


def load_meta():
    meta = {}
    for r in csv.DictReader(open(REFDB, encoding="utf-8-sig")):
        try:
            meta[r["condition"]] = int(r["n_DEG"])
        except ValueError:
            meta[r["condition"]] = -1
    return meta


def load_gmts():
    sets = {}
    for fname in ("h.all.v2023.2.Hs.symbols.gmt",
                  "c2.cp.kegg_medicus.v2023.2.Hs.symbols.gmt"):
        p = os.path.join(GMT_DIR, fname)
        opener = gzip.open if fname.endswith(".gz") else open
        with opener(p, "rt", encoding="utf-8") as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                sets[parts[0]] = [g for g in parts[2:] if g]
    return sets


def main():
    import anndata as ad
    import scipy.sparse as sp
    A = ad.read_h5ad(H5AD, backed="r")
    n_cells, n_genes = A.shape
    genes = [str(g) for g in A.var_names]
    cond = A.obs["gene"].astype(str).values
    umi = A.obs["UMI_count"].to_numpy(dtype=np.float64)
    batch = A.obs["batch"].astype(str).values
    ctrl_vals = [c for c in np.unique(cond) if "target" in c.lower()
                 or c.lower() in ("ctrl", "control")]
    ctrl_mask = np.isin(cond, ctrl_vals)
    print("[m01e] shape %s；对照 %d；批数 %d" %
          (str(A.shape), int(ctrl_mask.sum()),
           len(np.unique(batch))), flush=True)

    # ---- 每批对照 mean/sd ----
    X = A.X
    ctrl_idx = np.flatnonzero(ctrl_mask)
    Xn_ctrl = np.log1p(np.asarray(X[ctrl_idx], dtype=np.float32)
                       / umi[ctrl_idx, None] * 1e4)
    b_ctrl = batch[ctrl_idx]
    bvals = np.unique(b_ctrl)
    mean_b = np.zeros((len(bvals), n_genes), dtype=np.float64)
    sd_b = np.zeros((len(bvals), n_genes), dtype=np.float64)
    b_id = {b: i for i, b in enumerate(bvals)}
    ctrl_bidx = np.array([b_id[b] for b in b_ctrl])
    for i, b in enumerate(bvals):
        m = ctrl_bidx == i
        mean_b[i] = Xn_ctrl[m].mean(axis=0)
        sd_b[i] = Xn_ctrl[m].std(axis=0)
        print("[m01e] 批 %s: %d 对照" % (b, int(m.sum())), flush=True)
    del Xn_ctrl
    sd_b[sd_b < 1e-8] = 1.0

    # ---- 通路矩阵 ----
    sets = load_gmts()
    gene_idx = {g: i for i, g in enumerate(genes)}
    rows_i, cols_j, vals, names = [], [], [], []
    for name, glist in sorted(sets.items()):
        idx = [gene_idx[g] for g in glist if g in gene_idx]
        if len(idx) < 10:
            continue
        w = 1.0 / np.sqrt(len(idx))
        rows_i.extend(idx)
        cols_j.extend([len(names)] * len(idx))
        vals.extend([w] * len(idx))
        names.append(name)
    M = sp.csr_matrix((vals, (rows_i, cols_j)),
                      shape=(n_genes, len(names)), dtype=np.float32)
    print("[m01e] 通路集 %d" % len(names), flush=True)

    # ---- 逐批标准化全量打分 ----
    all_bidx = np.array([b_id[b] for b in batch])
    maxz_b = np.zeros(n_cells, dtype=np.float32)
    for lo in range(0, n_cells, CHUNK):
        hi = min(lo + CHUNK, n_cells)
        Xc = np.asarray(X[lo:hi], dtype=np.float32)
        Xn = np.log1p(Xc / umi[lo:hi, None] * 1e4)
        Zc = (Xn - mean_b[all_bidx[lo:hi]].astype(np.float32)) / \
             sd_b[all_bidx[lo:hi]].astype(np.float32)
        P = Zc @ M
        maxz_b[lo:hi] = np.abs(P).max(axis=1)
        if (lo // CHUNK) % 5 == 0:
            print("[m01e] 分块 %d/%d" % (lo // CHUNK,
                  int(np.ceil(n_cells / CHUNK))), flush=True)

    np.savez_compressed(OUT + "/m01_batch_maxz.npz",
                        maxz_batch=maxz_b, cond=cond, ctrl=ctrl_mask)
    thr95b = float(np.percentile(maxz_b[ctrl_mask], 95))
    crate_b = float((maxz_b[ctrl_mask] > thr95b).mean())
    print("[m01e] 逐批口径阈值 95 = %.3f；对照率 %.4f" %
          (thr95b, crate_b), flush=True)

    # ---- 条件级汇总与隐藏风险 ----
    z0 = np.load(BASE + "/tailrisk_results/percell_scores.npz",
                 allow_pickle=True)
    thr95g = float(z0["thr95"])
    maxz_g = z0["maxz"].astype(float)
    meta = load_meta()
    rows = []
    for g in sorted(set(cond)):
        if "target" in g.lower() or g.lower() in ("ctrl", "control"):
            continue
        msk = cond == g
        n = int(msk.sum())
        if n < 100:
            continue
        rate_b = float((maxz_b[msk] > thr95b).mean())
        rate_g = float((maxz_g[msk] > thr95g).mean())
        se = np.sqrt(crate_b * (1 - crate_b) / n)
        rows.append({"condition": g, "n_cells": n,
                     "rate95_batch": round(rate_b, 4),
                     "rate95_global": round(rate_g, 4),
                     "n_DEG": meta.get(g, -1),
                     "batch_hidden": 1 if (meta.get(g, -1) <= 100
                                           and rate_b >= 2 * crate_b
                                           and (rate_b - crate_b) / se >= 2)
                     else 0})
    with open(OUT + "/m01_batch_summary.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    bh = {r["condition"] for r in rows if r["batch_hidden"] == 1}
    orig = {r["condition"] for r in csv.DictReader(
        open(BASE + "/tailrisk_results/hidden_risk_genes.csv",
             encoding="utf-8-sig"))}
    print("[m01e] 逐批口径隐藏风险 %d；与主清单重叠 %d/%d (%.0f%%)" %
          (len(bh), len(bh & orig), len(orig),
           100.0 * len(bh & orig) / max(1, len(orig))), flush=True)
    x = np.array([r["rate95_batch"] for r in rows])
    y = np.array([r["rate95_global"] for r in rows])
    print("[m01e] rate95 两口径 Spearman = %.4f (n=%d)" %
          (np.corrcoef(np.argsort(np.argsort(x)),
                       np.argsort(np.argsort(y)))[0, 1], len(rows)),
          flush=True)
    print("M01E_DONE")


if __name__ == "__main__":
    main()
