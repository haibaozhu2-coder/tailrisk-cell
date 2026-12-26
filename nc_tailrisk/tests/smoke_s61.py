# -*- coding: utf-8 -*-
"""smoke_s61.py — s61 评分代码路径子集验证（GPU）。

做法：完全复用 s61 的逻辑（log1p(CP10K)、对照 mean/sd、通路成员矩阵 M、
P = Zc @ M、maxz/ndam/sev），但只计算全部对照细胞（10,691）+ 抽样 2,000
个扰动细胞，与已存 percell_scores.npz 的对应条目逐一比对（float32 精度）。
另重算对照 95/99 分位阈值，与 npz 内嵌 9.434/14.125 比对。
"""
import gzip
import os

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
DATA = BASE + "/scperturb_gene_ReplogleWeissman2022_K562_essential.h5ad"
GMT_DIR = BASE + "/offtarget/data/reference"
NPZ = BASE + "/tailrisk_results/percell_scores.npz"
CHUNK = 2000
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
    import scipy.sparse as sp
    A = ad.read_h5ad(DATA, backed="r")
    print("[smoke61] shape:", A.shape, flush=True)
    genes = [str(g) for g in A.var_names]
    cond = A.obs["gene"].astype(str).values
    umi = A.obs["UMI_count"].to_numpy(dtype=np.float64)
    uniq = np.unique(cond)
    ctrl_vals = [c for c in uniq if "target" in c.lower()
                 or c.lower() in ("ctrl", "control")]
    ctrl_mask = np.isin(cond, ctrl_vals)
    print("[smoke61] 对照标签 %s；对照细胞 %d" % (ctrl_vals, ctrl_mask.sum()),
          flush=True)

    # ---- 对照 mean/sd（log1p CP10K） ----
    X = A.X
    ctrl_idx = np.flatnonzero(ctrl_mask)
    Xn_ctrl = np.log1p(np.asarray(X[ctrl_idx], dtype=np.float32)
                       / umi[ctrl_idx, None] * 1e4)
    mean = Xn_ctrl.mean(axis=0).astype(np.float64)
    sd = Xn_ctrl.std(axis=0).astype(np.float64)
    sd[sd < 1e-8] = 1.0
    del Xn_ctrl
    print("[smoke61] 对照 mean/sd 完成；量纲自检: log1p(CP10K) 中位 %.3f"
          % float(np.median(mean)), flush=True)

    # ---- 通路成员矩阵（与 s61 同构造） ----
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
                      shape=(len(genes), len(names)), dtype=np.float32)
    print("[smoke61] 通路集: %d" % len(names), flush=True)

    # ---- 全部对照细胞的 P（阈值验证） ----
    Pctrl = np.zeros((len(ctrl_idx), len(names)), dtype=np.float32)
    for lo in range(0, len(ctrl_idx), CHUNK):
        hi = min(lo + CHUNK, len(ctrl_idx))
        Xc = np.asarray(X[ctrl_idx[lo:hi]], dtype=np.float32)
        Xn = np.log1p(Xc / umi[ctrl_idx[lo:hi], None] * 1e4)
        Pctrl[lo:hi] = ((Xn - mean.astype(np.float32))
                        / sd.astype(np.float32)) @ M
    maxz_ctrl = np.abs(Pctrl).max(axis=1)
    thr95, thr99 = np.percentile(maxz_ctrl, [95, 99])
    print("[smoke61] 重算对照阈值 95/99 = %.3f / %.3f"
          % (thr95, thr99), flush=True)

    # ---- 抽样 2,000 扰动细胞比对 ----
    rng = np.random.default_rng(42)
    pert_idx = np.flatnonzero(~ctrl_mask)
    samp = np.sort(rng.choice(pert_idx, 2000, replace=False))  # h5py 要求升序
    z = np.load(NPZ, allow_pickle=True)
    Pz = z["P"].astype(np.float32)
    maxz_z = z["maxz"].astype(float)
    ndam_z = z["ndam"].astype(float)
    sev_z = z["sev"].astype(float)
    Psamp = np.zeros((len(samp), len(names)), dtype=np.float32)
    for lo in range(0, len(samp), CHUNK):
        hi = min(lo + CHUNK, len(samp))
        Xc = np.asarray(X[samp[lo:hi]], dtype=np.float32)
        Xn = np.log1p(Xc / umi[samp[lo:hi], None] * 1e4)
        Psamp[lo:hi] = ((Xn - mean.astype(np.float32))
                        / sd.astype(np.float32)) @ M
    names_z = [str(n) for n in z["path_names"]]
    assert names == names_z, "pathway name lists differ"
    dP = np.abs(Psamp - Pz[samp])
    print("[smoke61] P 比对 (2000 cells x %d paths): max|diff|=%.3e "
          "mean|diff|=%.3e" % (len(names), dP.max(), dP.mean()), flush=True)
    assert dP.max() < 1e-4, "P matrix mismatch beyond float32 tolerance"
    maxz_s = np.abs(Psamp).max(axis=1)
    ndam_s = (np.abs(Psamp) > Z_THR).sum(axis=1)
    sev_idx = [i for i, n in enumerate(names) if any(t in n.lower() for t in
               ("p53", "apoptosis", "dna repair", "g2m", "mitotic",
                "tnfa", "interferon", "uv response", "unfolded",
                "reactive oxygen", "hypoxia", "e2f"))]
    sev_s = Psamp[:, sev_idx].mean(axis=1)
    for nm, a, b in [("maxz", maxz_s, maxz_z[samp]),
                     ("ndam", ndam_s.astype(float), ndam_z[samp]),
                     ("sev", sev_s, sev_z[samp])]:
        print("[smoke61] %s 比对: max|diff|=%.3e (npz 范围 %.3f-%.3f)"
              % (nm, np.abs(a - b).max(), b.min(), b.max()), flush=True)
        assert np.abs(a - b).max() < 1e-3, nm + " mismatch"
    print("[smoke61] thr 比对: npz=%.3f/%.3f vs 重算=%.3f/%.3f"
          % (float(z["thr95"]), float(z["thr99"]), thr95, thr99), flush=True)
    assert abs(thr95 - float(z["thr95"])) < 1e-2
    assert abs(thr99 - float(z["thr99"])) < 1e-2
    print("S61_SMOKE_PASS")
    del X


if __name__ == "__main__":
    main()
