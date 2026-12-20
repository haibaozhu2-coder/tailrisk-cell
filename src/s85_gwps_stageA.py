# -*- coding: utf-8 -*-
"""s85_gwps_stageA.py — K562 全基因组版（gwps）尾部评分：1,989,578 细胞 × 8,248 基因。

与 s61 阶段 A 完全同口径（log1p(CP10K) → 对照均值/标准差 → 通路模块 z →
每细胞 max|z|/损伤计数/严重签名 → 对照 95/99 分位阈值 → 每条件 rate95/rate99）。
数据：D:\\虚拟细胞\\尾部风险项目\\data\\external\\gwps\\（MD5 已验
13db594f8f1d2ccb88fec44a13e414dc）。
内存策略：行块流式（20k 行/块，gzip 列分块布局下行访问=整块顺序读），
每块算完 P_block 后立即按条件聚合丢弃，内存峰值 <1.5GB。
--bench 模式：只跑 3 块测速后退出。
"""
import argparse
import csv
import gzip
import os
import time

import h5py
import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
GMT_DIR = r"D:\虚拟细胞\offtarget\data\reference"
OUT_DIR = os.path.join(ROOT, "results")
DATA = r"D:\虚拟细胞\尾部风险项目\data\external\gwps\ReplogleWeissman2022_K562_gwps.h5ad"
CHUNK = 20_000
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench", action="store_true")
    ap.add_argument("--chunk", type=int, default=CHUNK)
    args = ap.parse_args()

    f = h5py.File(DATA, "r")
    X = f["X"]
    n_cells, n_genes = X.shape
    genes = [x.decode() if isinstance(x, bytes) else str(x)
             for x in f["var"]["gene_name"]]
    g = f["obs"]["gene"]
    cats = [x.decode() if isinstance(x, bytes) else str(x)
            for x in g["categories"]]
    cond = np.array([cats[c] if c >= 0 else "NA" for c in np.asarray(g["codes"])])
    umi = np.asarray(f["obs"]["UMI_count"], dtype=np.float64)
    umi32 = umi.astype(np.float32)
    print("[s85] %d cells x %d genes, %d conditions" %
          (n_cells, n_genes, len(np.unique(cond))), flush=True)

    ctrl_mask = cond == "non-targeting"
    print("[s85] 对照细胞 %d" % int(ctrl_mask.sum()), flush=True)
    ctrl_idx = np.flatnonzero(ctrl_mask)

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
    print("[s85] 通路集 %d" % n_path, flush=True)

    # ---- Pass 1: 对照统计（行块流式，仅取对照行） ----
    t0 = time.time()
    s_mean = np.zeros(n_genes, dtype=np.float64)
    s_sq = np.zeros(n_genes, dtype=np.float64)
    n_ctrl_done = 0
    maxz_ctrl = np.zeros(int(ctrl_mask.sum()), dtype=np.float32)
    pos = 0
    for lo in range(0, n_cells, args.chunk):
        hi = min(lo + args.chunk, n_cells)
        rows = ctrl_idx[(ctrl_idx >= lo) & (ctrl_idx < hi)] - lo
        if len(rows) == 0:
            continue
        Xc = np.asarray(X[lo:hi], dtype=np.float32)
        Xn = np.log1p(Xc[rows] / umi32[lo:hi][rows, None] * 1e4)
        s_mean += Xn.sum(axis=0)
        s_sq += (Xn ** 2).sum(axis=0)
        del Xc
        # 对照 max|z| 需要 z：先按当前均值/方差近似？否——两遍：先累计统计，
        # 再回读对照行算 maxz。为省内存：此处只累计；Pass 1b 单独回读。
        n_ctrl_done += len(rows)
        print("[s85] pass1 %d/%d ctrl" % (n_ctrl_done, len(ctrl_idx)), flush=True)
        if args.bench and lo >= 2 * args.chunk:
            print("[s85] bench pass1 done (3 blocks): %.1f s" % (time.time() - t0))
            f.close()
            return
    mean = s_mean / max(n_ctrl_done, 1)
    sd = np.sqrt(np.maximum(s_sq / max(n_ctrl_done, 1) - mean ** 2, 0))
    sd[sd < 1e-8] = 1.0
    mean32 = mean.astype(np.float32)
    sd32 = sd.astype(np.float32)
    print("[s85] 对照统计完成 %.1f min" % ((time.time() - t0) / 60), flush=True)

    # ---- Pass 1b: 对照 maxz（回读对照行，分块） ----
    t1 = time.time()
    pos = 0
    for lo in range(0, n_cells, args.chunk):
        hi = min(lo + args.chunk, n_cells)
        rows = ctrl_idx[(ctrl_idx >= lo) & (ctrl_idx < hi)] - lo
        if len(rows) == 0:
            continue
        Xc = np.asarray(X[lo:hi], dtype=np.float32)
        Xn = np.log1p(Xc[rows] / umi32[lo:hi][rows, None] * 1e4)
        Zc = (Xn - mean32) / sd32
        P = Zc @ M
        mz = np.abs(P).max(axis=1)
        maxz_ctrl[pos:pos + len(rows)] = mz
        pos += len(rows)
        del Xc
    thr95, thr99 = np.percentile(maxz_ctrl, [95, 99])
    ctrl_rate95 = float((maxz_ctrl > thr95).mean())
    print("[s85] 阈值 95/99 = %.3f/%.3f；对照 rate95 %.4f（%.1f min）" %
          (thr95, thr99, ctrl_rate95, (time.time() - t1) / 60), flush=True)

    # ---- Pass 2: 全部细胞分块评分 + 条件聚合 ----
    t2 = time.time()
    sev_keys = [k for k in names if any(t in k.lower() for t in
               ("p53", "apoptosis", "dna repair", "g2m", "mitotic",
                "tnfa", "interferon", "uv response", "unfolded",
                "reactive oxygen", "hypoxia", "e2f"))]
    sev_idx = [names.index(k) for k in sev_keys]
    cond_codes = np.zeros(len(np.unique(cond)), dtype=np.int64)
    cond_names = np.unique(cond)
    cond_map = {c: i for i, c in enumerate(cond_names)}
    n_cond = len(cond_names)
    acc = np.zeros((n_cond, 6), dtype=np.float64)  # n, sum_mz, sum_ndam, sum_sev, n95, n99
    for lo in range(0, n_cells, args.chunk):
        hi = min(lo + args.chunk, n_cells)
        Xc = np.asarray(X[lo:hi], dtype=np.float32)
        Xn = np.log1p(Xc / umi32[lo:hi, None] * 1e4)
        Zc = (Xn - mean32) / sd32
        P = Zc @ M
        maxz = np.abs(P).max(axis=1)
        ndam = (np.abs(P) > Z_THR).sum(axis=1)
        sev = P[:, sev_idx].mean(axis=1)
        cc = np.array([cond_map[c] for c in cond[lo:hi]])
        n95 = (maxz > thr95).astype(np.float64)
        n99 = (maxz > thr99).astype(np.float64)
        np.add.at(acc[:, 0], cc, 1.0)
        np.add.at(acc[:, 1], cc, maxz.astype(np.float64))
        np.add.at(acc[:, 2], cc, ndam.astype(np.float64))
        np.add.at(acc[:, 3], cc, sev.astype(np.float64))
        np.add.at(acc[:, 4], cc, n95)
        np.add.at(acc[:, 5], cc, n99)
        del Xc
        if (lo // args.chunk) % 10 == 0:
            print("[s85] pass2 %d/%d (%.1f min)" %
                  (lo, n_cells, (time.time() - t2) / 60), flush=True)
        if args.bench and lo >= 2 * args.chunk:
            print("[s85] bench pass2 done: %.1f s per %d blocks" %
                  (time.time() - t2, 3))
            f.close()
            return

    out_csv = os.path.join(OUT_DIR, "gwps_tail_table.csv")
    with open(out_csv, "w", newline="", encoding="utf-8-sig") as fo:
        w = csv.writer(fo)
        w.writerow(["condition", "n_cells", "rate95", "rate99",
                    "tail_strength95", "mean_maxz", "mean_ndam", "mean_sev"])
        for i, name in enumerate(cond_names):
            n = acc[i, 0]
            if n == 0:
                continue
            rate95 = acc[i, 4] / n
            rate99 = acc[i, 5] / n
            w.writerow([name, int(n), round(rate95, 4), round(rate99, 4),
                        round(rate95 / ctrl_rate95, 3),
                        round(acc[i, 1] / n, 3), round(acc[i, 2] / n, 3),
                        round(acc[i, 3] / n, 4)])
    print("[s85] 完成 %.1f min -> %s" % ((time.time() - t2) / 60, out_csv),
          flush=True)
    f.close()


if __name__ == "__main__":
    main()
