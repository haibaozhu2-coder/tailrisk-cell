# -*- coding: utf-8 -*-
"""s88_pprc1_gwps.py — PPRC1 损伤程序的独立筛选（gwps）验证。

主图谱（K562 essential）：PPRC1 严重细胞 = 翻译关闭（d=-2.67）+ 周期模块上调 +
线粒体 RNA 机器上调（LRPPRC/MT-ND5）。
本脚本在 gwps（同实验室第二套独立筛选，1.99M 细胞）中：
  1) 重算 gwps 对照 log1p(CP10K) 均值/方差与阈值（与 s85 同口径）；
  2) 读 PPRC1 262 个细胞的通路 z（296 模块）；
  3) gwps 内 severe vs non-severe 模块 d 谱；与主图谱 230 模块 d 谱在
     同名模块上做 Spearman —— 损伤程序是否跨筛选一致；
  4) 损伤组（翻译/凋亡/DDR/有丝分裂）d 的跨筛选比对。
输出：results/pprc1_gwps_validation.csv + 控制台摘要。
"""
import gzip
import os

import h5py
import numpy as np
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
GMT_DIR = r"D:\虚拟细胞\offtarget\data\reference"
DATA = r"D:\虚拟细胞\尾部风险项目\data\external\gwps\ReplogleWeissman2022_K562_gwps.h5ad"
CHUNK = 20_000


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


def cohen_d(a, b):
    na, nb = len(a), len(b)
    sp = np.sqrt(((na - 1) * a.var(ddof=1) + (nb - 1) * b.var(ddof=1)) /
                 (na + nb - 2))
    return float((a.mean() - b.mean()) / sp) if sp > 0 else 0.0


def main():
    f = h5py.File(DATA, "r")
    X = f["X"]
    n_cells, n_genes = X.shape
    genes = [x.decode() if isinstance(x, bytes) else str(x)
             for x in f["var"]["gene_name"]]
    g = f["obs"]["gene"]
    cats = [x.decode() if isinstance(x, bytes) else str(x)
            for x in g["categories"]]
    cond = np.array([cats[c] if c >= 0 else "NA"
                     for c in np.asarray(g["codes"])])
    umi = np.asarray(f["obs"]["UMI_count"], dtype=np.float64)
    umi32 = umi.astype(np.float32)

    pr_idx = np.flatnonzero(cond == "PPRC1")
    ctrl_idx = np.flatnonzero(cond == "non-targeting")
    print("[s88] PPRC1 cells in gwps: %d; ctrl: %d" %
          (len(pr_idx), len(ctrl_idx)), flush=True)

    # ---- 模块矩阵 ----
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
    print("[s88] 模块 %d" % n_path, flush=True)

    # ---- 对照统计（行块流式，仅对照行） ----
    s_mean = np.zeros(n_genes, dtype=np.float64)
    s_sq = np.zeros(n_genes, dtype=np.float64)
    n_ctrl_done = 0
    maxz_ctrl = []
    for lo in range(0, n_cells, CHUNK):
        hi = min(lo + CHUNK, n_cells)
        rows = ctrl_idx[(ctrl_idx >= lo) & (ctrl_idx < hi)] - lo
        if len(rows) == 0:
            continue
        Xc = np.asarray(X[lo:hi], dtype=np.float32)
        Xn = np.log1p(Xc[rows] / umi32[lo:hi][rows, None] * 1e4)
        s_mean += Xn.sum(axis=0)
        s_sq += (Xn ** 2).sum(axis=0)
        n_ctrl_done += len(rows)
        if (n_ctrl_done % 20000) < len(rows):
            print("[s88] ctrl pass %d/%d" % (n_ctrl_done, len(ctrl_idx)),
                  flush=True)
    mean = s_mean / n_ctrl_done
    sd = np.sqrt(np.maximum(s_sq / n_ctrl_done - mean ** 2, 0))
    sd[sd < 1e-8] = 1.0
    mean32 = mean.astype(np.float32)
    sd32 = sd.astype(np.float32)
    print("[s88] ctrl stats done", flush=True)

    # ---- 对照 maxz（同块回读） ----
    pos = 0
    for lo in range(0, n_cells, CHUNK):
        hi = min(lo + CHUNK, n_cells)
        rows = ctrl_idx[(ctrl_idx >= lo) & (ctrl_idx < hi)] - lo
        if len(rows) == 0:
            continue
        Xc = np.asarray(X[lo:hi], dtype=np.float32)
        Xn = np.log1p(Xc[rows] / umi32[lo:hi][rows, None] * 1e4)
        Zc = (Xn - mean32) / sd32
        maxz_ctrl.append(np.abs(Zc @ M).max(axis=1))
    mzc = np.concatenate(maxz_ctrl)
    thr95 = np.percentile(mzc, 95)
    ctrl_rate95 = float((mzc > thr95).mean())
    print("[s88] gwps thr95=%.3f ctrl_rate95=%.4f" % (thr95, ctrl_rate95),
          flush=True)

    # ---- PPRC1 行 ----
    Xpr = np.asarray(X[pr_idx], dtype=np.float32)
    Xn = np.log1p(Xpr / umi32[pr_idx, None] * 1e4)
    Zc = (Xn - mean32) / sd32
    P = Zc @ M
    mz = np.abs(P).max(axis=1)
    sev = mz > thr95
    print("[s88] gwps PPRC1 severe: %d/%d (%.1f%%)" %
          (int(sev.sum()), len(pr_idx), 100.0 * sev.mean()), flush=True)

    # ---- gwps 内 d 谱 + 损伤组 ----
    d_gw = np.array([cohen_d(P[sev, j], P[~sev, j]) for j in range(n_path)])
    groups = {
        "translation": ("TRANSLATION", "EIF2", "EIF4", "RIBOSOME"),
        "apoptosis": ("APOPTOSIS",),
        "dna_damage_repair": ("DAMAGE", "REPAIR", "P53"),
        "mitotic_segregation": ("MITOTIC", "SPINDLE", "KINETOCHORE", "MCC",
                                "DYNEIN", "SEGREGATION", "G2M", "ANAPHASE"),
    }
    gd_gw = {}
    for tag, keys in groups.items():
        idx = [j for j, nm in enumerate(names)
               if any(t in nm for t in keys)]
        if idx:
            gd_gw[tag] = float(np.median(d_gw[idx]))

    # ---- 主图谱 d 谱（s87 产出） ----
    import csv as _csv
    d_ess = {}
    with open(os.path.join(RES, "pprc1_module_d.csv"),
              encoding="utf-8-sig") as fp:
        rd = _csv.DictReader(fp)
        for r in rd:
            d_ess[r["module"]] = float(r["cohen_d"])
    gd_ess = {}
    for tag, keys in groups.items():
        vals = [v for k, v in d_ess.items() if any(t in k for t in keys)]
        if vals:
            gd_ess[tag] = float(np.median(vals))

    # ---- 保存 gwps 模块 d 谱（供 Fig 1d） ----
    import csv as _csv2
    with open(os.path.join(RES, "pprc1_gwps_module_d.csv"), "w",
              newline="", encoding="utf-8-sig") as fo:
        w = _csv2.writer(fo)
        w.writerow(["module", "cohen_d"])
        for j, nm in enumerate(names):
            w.writerow([nm, "%.4f" % d_gw[j]])

    # ---- 同名模块 Spearman ----
    shared = sorted(set(names) & set(d_ess.keys()))
    xs = np.array([d_gw[names.index(k)] for k in shared])
    ys = np.array([d_ess[k] for k in shared])
    rho, p = spearmanr(xs, ys)
    print("[s88] 同名模块 d 谱 Spearman (n=%d): %.3f, p=%.3g" %
          (len(shared), rho, p), flush=True)

    print("\n%s" % "-" * 62)
    print("%-22s %10s %10s" % ("damage group", "essential d", "gwps d"))
    for tag in groups:
        print("%-22s %10s %10s" % (tag,
              ("%.2f" % gd_ess[tag]) if tag in gd_ess else "—",
              ("%.2f" % gd_gw[tag]) if tag in gd_gw else "—"))

    with open(os.path.join(RES, "pprc1_gwps_validation.csv"), "w",
              newline="", encoding="utf-8-sig") as fo:
        import csv
        w = csv.writer(fo)
        w.writerow(["metric", "value"])
        w.writerow(["gwps_PPRC1_n_cells", len(pr_idx)])
        w.writerow(["gwps_PPRC1_severe_rate95", round(sev.mean(), 4)])
        w.writerow(["gwps_ctrl_rate95", round(ctrl_rate95, 4)])
        w.writerow(["shared_modules", len(shared)])
        w.writerow(["spearman_d_profile", round(rho, 4)])
        w.writerow(["spearman_p", p])
        for tag in groups:
            w.writerow(["d_%s_essential" % tag,
                        gd_ess.get(tag, "")])
            w.writerow(["d_%s_gwps" % tag, gd_gw.get(tag, "")])
    print("[s88] -> results/pprc1_gwps_validation.csv", flush=True)
    f.close()


if __name__ == "__main__":
    main()
