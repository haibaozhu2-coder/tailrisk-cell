# -*- coding: utf-8 -*-
"""s82_h5ad_external_tail.py — harmonized h5ad 外部验证尾部管线（通用）。

用于 scPerturb zenodo 7041849 的 harmonized h5ad（Adamson 2016 / Dixit 2016 等）。
与 s61 阶段 A 完全同口径：
  log1p(CP10K) → 对照均值/标准差（log 空间）→ 通路模块 z（Hallmark+KEGG，
  decoupler 式 z×sqrt(n)）→ 每细胞 max|z|/损伤计数/严重签名 → 对照 95/99 分位阈值
  → 每条件 rate95/rate99/尾强比。

用法：
  python -X utf8 src/s82_h5ad_external_tail.py \
      --h5ad D:/虚拟细胞/尾部风险项目/data/external/adamson2016_scp/harmonized/AdamsonWeissman2016_GSM2406677_10X005.h5ad \
      --tag adamson_upr --ctrl-substr neg_ctrl
"""
import argparse
import csv
import gzip
import os

import h5py
import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
GMT_DIR = r"D:\虚拟细胞\offtarget\data\reference"
OUT_DIR = os.path.join(ROOT, "results")
CHUNK = 5_000
Z_THR = 3.0


def load_gmts():
    sets = {}
    for fname in ("h.all.v2023.2.Hs.symbols.gmt",
                  "c2.cp.kegg_medicus.v2023.2.Hs.symbols.gmt"):
        p = os.path.join(GMT_DIR, fname)
        opener = gzip.open if fname.endswith(".gz") else open
        with opener(p, "rt", encoding="utf-8") as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                name, genes = parts[0], parts[2:]
                sets[name] = [g for g in genes if g]
    return sets


def decode_col(f, col):
    """h5ad obs 列：兼容 categorical（categories/codes）与普通字符串数组。"""
    g = f["obs"][col]
    if isinstance(g, h5py.Group) and "categories" in g:
        cats = [x.decode() if isinstance(x, bytes) else str(x)
                for x in g["categories"]]
        codes = np.asarray(g["codes"])
        return np.array([cats[c] if c >= 0 else "NA" for c in codes])
    d = np.asarray(g)
    if d.dtype.kind in ("S", "O"):
        return np.array([x.decode() if isinstance(x, bytes) else str(x)
                         for x in d])
    return d.astype(str)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--ctrl-substr", default="neg_ctrl")
    ap.add_argument("--cond-col", default="perturbation")
    ap.add_argument("--umi-col", default=None)
    args = ap.parse_args()

    f = h5py.File(args.h5ad, "r")
    Xg = f["X"]
    n_cells, n_genes = Xg.attrs["shape"]
    varkey = "gene_symbol" if "gene_symbol" in f["var"] else "_index"
    genes = [x.decode() if isinstance(x, bytes) else str(x)
             for x in f["var"][varkey]]
    cond = decode_col(f, args.cond_col)
    # UMI 列名：--umi-col 显式 > UMI_count/UMI count > ncounts
    umi_key = args.umi_col or (
        "UMI_count" if "UMI_count" in f["obs"] else
        ("UMI count" if "UMI count" in f["obs"] else "ncounts"))
    umi = np.asarray(f["obs"][umi_key], dtype=np.float64)
    # 排除：双 guide 组合（' + '）与 NA/* 标签（既不进对照也不进条件）
    excl = np.array([(" + " in c) or c in ("NA", "*", "nan")
                     for c in cond])
    print("[s82:%s] 排除双 guide/NA 细胞 %d" % (args.tag, int(excl.sum())),
          flush=True)
    print("[s82:%s] shape %d x %d, cond 唯一 %d" %
          (args.tag, n_cells, n_genes, len(np.unique(cond))), flush=True)

    # 组装 CSR（h5ad csc 组不支持花式索引）
    X = sp.csc_matrix((np.asarray(Xg["data"]), np.asarray(Xg["indices"]),
                       np.asarray(Xg["indptr"])),
                      shape=(n_cells, n_genes)).tocsr()

    ctrl_mask = np.array([(args.ctrl_substr.lower() in c.lower())
                          and not ex for c, ex in zip(cond, excl)])
    n_ctrl = int(ctrl_mask.sum())
    if n_ctrl < 20:
        f.close()
        raise SystemExit("[s82] 对照细胞不足: %d" % n_ctrl)
    print("[s82:%s] 对照细胞 %d (%.1f%%)" %
          (args.tag, n_ctrl, 100.0 * ctrl_mask.mean()), flush=True)

    # ---- 对照 log1p(CP10K) 每基因均值/标准差 ----
    ctrl_idx = np.flatnonzero(ctrl_mask)
    umi32 = umi.astype(np.float32)
    Xctrl = X[ctrl_idx].toarray()
    Xn_ctrl = np.log1p(Xctrl / umi32[ctrl_idx, None] * 1e4)
    del Xctrl
    mean = Xn_ctrl.mean(axis=0).astype(np.float64)
    sd = Xn_ctrl.std(axis=0).astype(np.float64)
    del Xn_ctrl
    sd[sd < 1e-8] = 1.0
    print("[s82:%s] 对照基准完成；中位 mean %.3f sd %.4f" %
          (args.tag, float(np.median(mean)), float(np.median(sd))), flush=True)

    # ---- 通路成员矩阵 ----
    sets = load_gmts()
    gene_idx = {g: i for i, g in enumerate(genes)}
    rows_i, cols_j, vals = [], [], []
    names = []
    for name, glist in sorted(sets.items()):
        idx = [gene_idx[g] for g in glist if g in gene_idx]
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
    print("[s82:%s] 可用通路集 %d" % (args.tag, n_path), flush=True)

    # ---- 逐细胞通路 z ----
    P = np.zeros((n_cells, n_path), dtype=np.float32)
    for lo in range(0, n_cells, CHUNK):
        hi = min(lo + CHUNK, n_cells)
        Xc = X[lo:hi].toarray()
        cpm = Xc / umi32[lo:hi, None] * 1e4
        Xn = np.log1p(cpm, dtype=np.float32)
        Zc = (Xn - mean.astype(np.float32)) / sd.astype(np.float32)
        P[lo:hi] = Zc @ M
        print("[s82:%s] 分块 %d-%d" % (args.tag, lo, hi), flush=True)

    sev_keys = [k for k in names if any(t in k.lower() for t in
               ("p53", "apoptosis", "dna repair", "g2m", "mitotic",
                "tnfa", "interferon", "uv response", "unfolded",
                "reactive oxygen", "hypoxia", "e2f"))]
    sev_idx = [names.index(k) for k in sev_keys]
    sev = P[:, sev_idx].mean(axis=1)
    maxz = np.abs(P).max(axis=1)
    ndam = (np.abs(P) > Z_THR).sum(axis=1)

    thr95, thr99 = np.percentile(maxz[ctrl_mask], [95, 99])
    ctrl_rate95 = float((maxz[ctrl_mask] > thr95).mean())
    print("[s82:%s] 阈值 95/99 = %.3f/%.3f；对照 rate95 = %.4f" %
          (args.tag, thr95, thr99, ctrl_rate95), flush=True)

    # ---- 每条件汇总 ----
    out_csv = os.path.join(OUT_DIR, "%s_tail_table.csv" % args.tag)
    with open(out_csv, "w", newline="", encoding="utf-8-sig") as fo:
        w = csv.writer(fo)
        w.writerow(["condition", "n_cells", "rate95", "rate99",
                    "tail_strength95", "mean_maxz", "mean_ndam",
                    "mean_sev"])
        for c in np.unique(cond[~excl]):
            m = cond == c
            rate95 = float((maxz[m] > thr95).mean())
            rate99 = float((maxz[m] > thr99).mean())
            w.writerow([c, int(m.sum()), round(rate95, 4), round(rate99, 4),
                        round(rate95 / ctrl_rate95, 3),
                        round(float(maxz[m].mean()), 3),
                        round(float(ndam[m].mean()), 3),
                        round(float(sev[m].mean()), 4)])
    print("[s82:%s] 完成 -> %s" % (args.tag, out_csv), flush=True)
    f.close()


if __name__ == "__main__":
    main()
