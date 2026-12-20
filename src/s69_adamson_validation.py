# -*- coding: utf-8 -*-
"""s69_adamson_validation.py — 外部验证路线②：Adamson 2016 Perturb-seq（GSE90546）。

独立实验室 K562 CRISPRi 单细胞扰动（Adamson/Norman/Weissman 2016）。
验证两层：
 1) 现象复现：Adamson 数据中是否存在"尾部细胞"（对照阈值 + 逐扰动尾部占比，
    功效如实分层——~100 扰动基因、每基因细胞数有限）；
 2) 签名复现（跨平台最强检验）：Adamson 严重细胞是否呈现与本项目 H2 一致的
    "MYC/翻译/糖酵解/氧化磷酸化关闭"签名（对 K562 severe_signature 的 d 向量
    做跨实验室相关迁移检验）。
"""
import csv
import gzip
import io
import os
import tarfile

import numpy as np
import scipy.io as sio
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")
EXT = os.path.join(ROOT, "data", "external", "adamson2016")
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
    os.makedirs(RES, exist_ok=True)
    tar = tarfile.open(os.path.join(EXT, "GSE90546_RAW.tar"))
    members = tar.getmembers()
    mats = sorted([m for m in members if "matrix" in m.name], key=lambda x: x.name)
    print("[s69] 重复数 %d" % len(mats), flush=True)

    Xs, conds, genes_all = [], [], []
    for m in mats:
        samp = m.name.split("_")[1]  # 10X001 等
        gz = gzip.GzipFile(fileobj=tar.extractfile(m))
        Xm = sio.mmread(gz).tocsr()
        Xs.append(Xm)
        gm = next(x for x in members if x.name.endswith(samp + "_genes.tsv.gz"))
        gzgm = gzip.GzipFile(fileobj=tar.extractfile(gm))
        gnames = [l.decode().split("\t")[1] for l in gzgm
                  if not l.decode().startswith("#")]
        genes_all.append(gnames)
        im = next(x for x in members if x.name.endswith(samp + "_cell_identities.csv.gz"))
        gzim = gzip.GzipFile(fileobj=tar.extractfile(im))
        idents = list(csv.DictReader((l.decode() for l in gzim)))
        bm = next(x for x in members if x.name.endswith(samp + "_barcodes.tsv.gz"))
        gzbm = gzip.GzipFile(fileobj=tar.extractfile(bm))
        barcodes = [l.decode().strip() for l in gzbm]
        bc2ident = {r["cell BC"]: r["guide identity"] for r in idents}
        c = []
        for bc in barcodes:
            gid = bc2ident.get(bc, "")
            if "(mod)" in gid:
                c.append("ctrl")
            elif "_" in gid:
                c.append(gid.split("_")[0])
            else:
                c.append(gid or "unassigned")
        conds.append(np.array(c))
        print("[s69] %s: %d 细胞；对照 %d；扰动基因 %d" %
              (samp, Xm.shape[0], sum(x == "ctrl" for x in c),
               len(set(x for x in c if x != "ctrl"))), flush=True)

    # 基因交集合并
    common = sorted(set(genes_all[0]) & set(genes_all[1]) & set(genes_all[2]))
    Xall, cond = None, []
    for Xm, gnames, c in zip(Xs, genes_all, conds):
        idx = [gnames.index(g) for g in common]
        Xall = sp.vstack([Xall, Xm[:, idx]]) if Xall is not None else Xm[:, idx]
        cond.extend(c)
    cond = np.array(cond)
    print("[s69] 合并: %s；交集基因 %d" % (Xall.shape, len(common)),
          flush=True)

    # log1p(CP10K) + 对照基准 z + 通路评分（与主管线同口径）
    tot = np.asarray(Xall.sum(axis=1)).ravel()
    tot[tot == 0] = 1
    Xn = np.log1p(Xall / tot[:, None] * 1e4)
    ctrl = cond == "ctrl"
    mean = np.asarray(Xn[ctrl].mean(axis=0)).ravel()
    sd = np.asarray(Xn[ctrl].std(axis=0)).ravel()
    sd[sd < 1e-8] = 1.0

    sets = load_gmts()
    gene_idx = {g: i for i, g in enumerate(common)}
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
                      shape=(len(common), n_path), dtype=np.float32)
    P = np.zeros((Xn.shape[0], n_path), dtype=np.float32)
    for lo in range(0, Xn.shape[0], 10000):
        hi = min(lo + 10000, Xn.shape[0])
        Zc = ((np.asarray(Xn[lo:hi].todense(), dtype=np.float32)
               - mean.astype(np.float32)) / sd.astype(np.float32))
        P[lo:hi] = Zc @ M
    maxz = np.abs(P).max(axis=1)
    thr95, thr99 = np.percentile(maxz[ctrl], [95, 99])
    print("[s69] 对照阈值 95/99 = %.3f/%.3f" % (thr95, thr99), flush=True)

    # 逐扰动尾部占比（≥50 细胞）
    rows = []
    for g in sorted(set(cond)):
        m = cond == g
        n = int(m.sum())
        if g in ("ctrl", "unassigned") or n < 50:
            continue
        rows.append((g, n, float((maxz[m] > thr95).mean())))
    ctrl_rate = float((maxz[ctrl] > thr95).mean())
    rows.sort(key=lambda x: -x[2])
    print("[s69] 可分析扰动 %d；对照率 %.4f" % (len(rows), ctrl_rate),
          flush=True)
    print("[s69] 尾部占比 top10:", flush=True)
    for g, n, r in rows[:10]:
        print("   %-14s n=%d 尾部=%.1f%%" % (g, n, 100 * r), flush=True)
    with open(os.path.join(RES, "adamson_tail_table.csv"), "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene", "n_cells", "rate95"])
        for g, n, r in rows:
            w.writerow([g, n, round(r, 4)])

    # ---- 签名迁移检验：Adamson 严重 vs 非严重的通路 d 向量 vs K562 H2 签名 ----
    sev = maxz > thr99
    Ps, Po = P[sev], P[~sev]
    d_a = (Ps.mean(axis=0) - Po.mean(axis=0)) / \
        (np.sqrt(Ps.std(axis=0) ** 2 + Po.std(axis=0) ** 2) / 2 + 1e-6)
    k562 = list(csv.DictReader(open(os.path.join(RES, "severe_signature.csv"),
                                    encoding="utf-8-sig")))
    kd = {r["pathway"]: float(r["cohen_d"]) for r in k562}
    common_paths = [n for n in names if n in kd]
    va = np.array([d_a[names.index(n)] for n in common_paths])
    vk = np.array([kd[n] for n in common_paths])
    rho = np.corrcoef(va, vk)[0, 1]
    print("[s69] 签名迁移：Adamson vs K562 严重签名（%d 通路）Pearson r=%.3f"
          % (len(common_paths), rho), flush=True)
    # Adamson 严重签名 top10（与 K562 对比）
    order = np.argsort(-np.abs(d_a))
    print("[s69] Adamson 严重签名 top10:", flush=True)
    for i in order[:10]:
        print("   %-55s d=%+.2f（K562=%s）" %
              (names[i], d_a[i],
               "%.2f" % kd[names[i]] if names[i] in kd else "无"), flush=True)
    np.savez(os.path.join(RES, "adamson_severe_d.npz"),
             path_names=np.array(names), d_adamson=d_a)
    print("[s69] 完成", flush=True)


if __name__ == "__main__":
    main()
