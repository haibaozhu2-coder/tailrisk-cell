# -*- coding: utf-8 -*-
"""s61_tail_stageA.py — 尾部风险项目 阶段 A：逐细胞功能损伤评分（K562 essential 原始数据）。

数据：scperturb_gene_ReplogleWeissman2022_K562_essential.h5ad（310,385 细胞 × 8,563 基因，
稠密 float32 原始计数 ~10.6GB → **backed 模式 + 分块流式**，本机 7.8GB 适配）。

预注册口径（00_项目设计.md §四 阶段 A）：
  - 归一化：log1p(CP10K)（每细胞按 obs['UMI_count'] 缩放）；
  - 每基因 z：以 **non-targeting 对照细胞** 的均值/标准差为基准（偏差 z 分，
    对照跨越全部 48 批 → 批次组成天然吸收）；
  - 通路模块分 = 集合基因 z 均值 × sqrt(n)（decoupler z-score 法自研实现；
    Hallmark + KEGG-medicus，集合基因 ≥10 且与数据基因相交）；
  - S(cell) 三组件：max|z|、损伤通路计数(|z|>3)、严重状态参考签名均值
    （p53/apoptosis/DDR/G2M/TNFa/IFN/UV/未折叠/ROS/缺氧/E2F 类集合）。
输出：results/percell_scores.npz。
"""
import gzip
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data",
                    "scperturb_gene_ReplogleWeissman2022_K562_essential.h5ad")
GMT_DIR = r"D:\虚拟细胞\offtarget\data\reference"
OUT_DIR = os.path.join(ROOT, "results")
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
    import anndata as ad
    os.makedirs(OUT_DIR, exist_ok=True)
    print("[s61] backed 载入 h5ad...", flush=True)
    A = ad.read_h5ad(DATA, backed="r")
    n_cells, n_genes = A.shape
    print("[s61] shape:", A.shape, flush=True)
    genes = [str(g) for g in A.var_names]
    cond = A.obs["gene"].astype(str).values
    umi = A.obs["UMI_count"].to_numpy(dtype=np.float64)
    uniq = np.unique(cond)
    ctrl_vals = [c for c in uniq if "target" in c.lower()
                 or c.lower() in ("ctrl", "control")]
    print("[s61] 条件数: %d；对照标签: %s" % (len(uniq), ctrl_vals),
          flush=True)
    ctrl_mask = np.isin(cond, ctrl_vals)
    print("[s61] 对照细胞数: %d（%.1f%%）" %
          (int(ctrl_mask.sum()), 100.0 * ctrl_mask.mean()), flush=True)

    X = A.X  # backed 模式下为 h5py 惰性访问
    # ---- 对照基准：log1p(CP10K) 空间的每基因均值/标准差 ----
    # （修复 2026-12-18 量纲 bug：旧版在原始计数上算 mean/sd、在 log 空间打分，
    #   致核糖体基因 z 恒为极大常数、翻译起始通路统治全部细胞）
    print("[s61] 对照 log1p(CP10K) 每基因均值/标准差...", flush=True)
    ctrl_idx = np.flatnonzero(ctrl_mask)
    n_ctrl = ctrl_idx.size
    Xctrl = np.asarray(X[ctrl_idx], dtype=np.float32)  # 10,691×8,563 ≈ 366MB
    Xn_ctrl = np.log1p(Xctrl / umi[ctrl_idx, None] * 1e4)
    del Xctrl
    mean = Xn_ctrl.mean(axis=0).astype(np.float64)
    sd = Xn_ctrl.std(axis=0).astype(np.float64)
    del Xn_ctrl
    sd[sd < 1e-8] = 1.0
    print("[s61] 对照均值/标准差完成（log 空间）", flush=True)
    print("[s61] 量纲自检：对照 log1p(CP10K) 中位 %.3f、z 分范围基准 sd 中位 %.4f"
          % (float(np.median(mean)), float(np.median(sd))), flush=True)

    # ---- 通路集（稀疏成员矩阵，一次 matmul 完成全部集合评分） ----
    import scipy.sparse as sp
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
    print("[s61] 可用通路集: %d" % n_path, flush=True)

    # ---- 逐细胞通路 z（流式分块，P = Zc @ M） ----
    P = np.zeros((n_cells, n_path), dtype=np.float32)
    for lo in range(0, n_cells, CHUNK):
        hi = min(lo + CHUNK, n_cells)
        Xc = np.asarray(X[lo:hi], dtype=np.float32)  # 原始计数
        cpm = Xc / umi[lo:hi, None] * 1e4
        Xn = np.log1p(cpm)                          # log1p(CP10K)
        Zc = (Xn - mean.astype(np.float32)) / sd.astype(np.float32)
        P[lo:hi] = Zc @ M
        print("[s61] 分块 %d-%d 完成" % (lo, hi), flush=True)

    # ---- 严重状态参考签名 ----
    sev_keys = [k for k in names if any(t in k.lower() for t in
               ("p53", "apoptosis", "dna repair", "g2m", "mitotic",
                "tnfa", "interferon", "uv response", "unfolded",
                "reactive oxygen", "hypoxia", "e2f"))]
    sev_idx = [names.index(k) for k in sev_keys]
    sev = P[:, sev_idx].mean(axis=1)
    maxz = np.abs(P).max(axis=1)
    ndam = (np.abs(P) > Z_THR).sum(axis=1)

    thr95, thr99 = np.percentile(maxz[ctrl_mask], [95, 99])
    print("[s61] 对照 max|z| 95/99 分位阈值: %.3f / %.3f" % (thr95, thr99),
          flush=True)

    np.savez_compressed(os.path.join(OUT_DIR, "percell_scores.npz"),
                        cond=cond, maxz=maxz, ndam=ndam, sev=sev,
                        P=P, path_names=np.array(names),
                        thr95=thr95, thr99=thr99, ctrl_mask=ctrl_mask,
                        umi=umi)
    print("[s61] 已保存 percell_scores.npz；阶段 A 完成", flush=True)


if __name__ == "__main__":
    main()
