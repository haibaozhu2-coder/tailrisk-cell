# -*- coding: utf-8 -*-
"""s70_papalexi_validation.py — 外部验证路线②b：Papalexi 2021 eccite-seq（GSE153056）。

独立实验室（Satija 实验室，Nat Genet 2021）K562 5' 单细胞 CRISPRi 扰动 + 表面蛋白。
验证两层（与 s69 同口径）：
 1) 现象复现：对照阈值 + 逐扰动尾部占比（Papalexi 扰动基因 ~25-30 个，细胞数较大）；
 2) 签名迁移（跨平台最强检验）：Papalexi 严重细胞的通路 d 向量与 K562 H2 严重签名
    （MYC/翻译/糖酵解/氧化磷酸化关闭）的相关性。
"""
import csv
import gzip
import os
import re
import tarfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")
EXT = os.path.join(ROOT, "data", "external", "papalexi2021")
GMT_DIR = r"D:\虚拟细胞\offtarget\data\reference"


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
    import pandas as pd
    os.makedirs(RES, exist_ok=True)
    tar = tarfile.open(os.path.join(EXT, "GSE153056_RAW.tar"))
    cdna = next(x for x in tar.getmembers()
                if x.name.endswith("ECCITE_cDNA_counts.tsv.gz"))
    gdo = next(x for x in tar.getmembers()
               if x.name.endswith("ECCITE_GDO_counts.tsv.gz"))
    print("[s70] 读 cDNA 矩阵...", flush=True)
    Xdf = pd.read_csv(gzip.GzipFile(fileobj=tar.extractfile(cdna)),
                      sep="\t", index_col=0)
    Gdf = pd.read_csv(gzip.GzipFile(fileobj=tar.extractfile(gdo)),
                      sep="\t", index_col=0)
    print("[s70] cDNA %s；GDO %s" % (Xdf.shape, Gdf.shape), flush=True)

    # 扰动分配：每细胞最大计数的 guide → 基因（guide 名去尾 gN）
    def gene_of(g):
        base = re.sub(r"g\d+$", "", g)
        if base in ("NT", "eGFP", "NTC", "NonTargeting", "non-targeting"):
            return "ctrl"
        return base

    g2gene = {g: gene_of(g) for g in Gdf.index}
    cells = list(Xdf.columns)
    gids = Gdf.columns.tolist()
    # Gdf 列 = 细胞；取每列 argmax
    Gv = Gdf.values.astype(np.float32)
    cond = []
    for j in range(Gv.shape[1]):
        col = Gv[:, j]
        if col.max() == 0:
            cond.append("unassigned")
            continue
        gi = int(np.argmax(col))
        cond.append(g2gene[Gdf.index[gi]])
    cond = np.array(cond)
    from collections import Counter
    print("[s70] 条件分布 top8:", Counter(cond).most_common(8), flush=True)

    # 矩阵转置（基因 × 细胞 → 细胞 × 基因），保留基因名
    genes = [str(g) for g in Xdf.index]
    X = Xdf.values.astype(np.float32).T  # 细胞 × 基因
    del Xdf, Gdf, Gv
    n_cells, n_genes = X.shape
    ctrl = cond == "ctrl"
    print("[s70] 细胞 %d；对照 %d；扰动基因 %d" %
          (n_cells, int(ctrl.sum()),
           len(set(cond) - {"ctrl", "unassigned"})), flush=True)

    # log1p(CP10K) + 对照基准 z + 通路评分
    tot = X.sum(axis=1)
    tot[tot == 0] = 1
    Xn = np.log1p(X / tot[:, None] * 1e4)
    del X
    mean = Xn[ctrl].mean(axis=0)
    sd = Xn[ctrl].std(axis=0)
    sd[sd < 1e-8] = 1.0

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
    import scipy.sparse as sp
    M = sp.csr_matrix((vals, (rows_i, cols_j)),
                      shape=(n_genes, len(names)), dtype=np.float32)
    P = np.zeros((n_cells, len(names)), dtype=np.float32)
    for lo in range(0, n_cells, 20000):
        hi = min(lo + 20000, n_cells)
        Zc = (Xn[lo:hi] - mean) / sd
        P[lo:hi] = Zc @ M
    maxz = np.abs(P).max(axis=1)
    thr95, thr99 = np.percentile(maxz[ctrl], [95, 99])
    ctrl_rate = float((maxz[ctrl] > thr95).mean())
    print("[s70] 阈值 95/99 = %.3f/%.3f；对照率 %.4f" %
          (thr95, thr99, ctrl_rate), flush=True)

    # 逐扰动尾部占比（≥100 细胞）
    rows = []
    for g in sorted(set(cond)):
        m = cond == g
        n = int(m.sum())
        if g in ("ctrl", "unassigned") or n < 100:
            continue
        rows.append((g, n, float((maxz[m] > thr95).mean())))
    rows.sort(key=lambda x: -x[2])
    print("[s70] 可分析扰动 %d" % len(rows), flush=True)
    for g, n, r in rows[:12]:
        print("   %-12s n=%d 尾部=%.1f%%" % (g, n, 100 * r), flush=True)
    with open(os.path.join(RES, "papalexi_tail_table.csv"), "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene", "n_cells", "rate95"])
        for g, n, r in rows:
            w.writerow([g, n, round(r, 4)])

    # ---- 签名迁移 ----
    sev = maxz > thr99
    Ps, Po = P[sev], P[~sev]
    d_p = (Ps.mean(axis=0) - Po.mean(axis=0)) / \
        (np.sqrt(Ps.std(axis=0) ** 2 + Po.std(axis=0) ** 2) / 2 + 1e-6)
    k562 = list(csv.DictReader(open(os.path.join(RES, "severe_signature.csv"),
                                    encoding="utf-8-sig")))
    kd = {r["pathway"]: float(r["cohen_d"]) for r in k562}
    common_paths = [n for n in names if n in kd]
    va = np.array([d_p[names.index(n)] for n in common_paths])
    vk = np.array([kd[n] for n in common_paths])
    rho = np.corrcoef(va, vk)[0, 1]
    print("[s70] 签名迁移：Papalexi vs K562 严重签名（%d 通路）Pearson r=%.3f"
          % (len(common_paths), rho), flush=True)
    order = np.argsort(-np.abs(d_p))
    print("[s70] Papalexi 严重签名 top10:", flush=True)
    for i in order[:10]:
        print("   %-55s d=%+.2f（K562=%s）" %
              (names[i], d_p[i],
               "%.2f" % kd[names[i]] if names[i] in kd else "无"), flush=True)
    np.savez(os.path.join(RES, "papalexi_severe_d.npz"),
             path_names=np.array(names), d_papalexi=d_p)
    print("[s70] 完成", flush=True)


if __name__ == "__main__":
    main()
