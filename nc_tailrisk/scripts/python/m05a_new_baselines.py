# -*- coding: utf-8 -*-
"""m05a_new_baselines.py — Module 05: 公平基线补齐（与 s67a 完全同协议）。

协议：标签宇宙 = tail_table 中 n_DEG>=0 且有参考库签名的条件（1,296）；
     标签 = rate95（回归）+ hidden（rate95>=10% 二分类）；
     5 折基因划分 seed 42（rng.permutation(n) % 5，同 s67a）。
新基线：
  B1 basic_gene_expression：基因平均表达（h5ad var mean，log 尺度）标量 →
     Spearman + Ridge 标量预测；
  B2 GO_features：gene2go GO 项二元向量（>=10 基因的项）→ kNN 检索 + Ridge；
  B3 random_embedding：500 维标准正态（seed 42）→ kNN 检索；
  B4 Ridge：500-LFC 特征，alpha 内层网格（train 折内 3 折）；
  B5 MLP：500-LFC 特征，MLPRegressor(64,32)。
输出：m05a_baselines.npz（各臂 preds + y + genes）。
"""
import csv
import os
import pickle

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
SIGN = BASE + "/offtarget/refdb/signatures.npz"
H5AD = BASE + "/scperturb_gene_ReplogleWeissman2022_K562_essential.h5ad"
GENE2GO = BASE + "/offtarget/gene2go_all.pkl"
TAIL = BASE + "/tailrisk_results/tail_table.csv"
OUT = BASE + "/tailrisk_m01/out"
SEED = 42


def main():
    rng = np.random.default_rng(SEED)
    rows = list(csv.DictReader(open(TAIL, encoding="utf-8-sig")))
    rows = [r for r in rows if r["n_DEG"] not in ("", "-1", "-1.0")
            and int(r["n_DEG"]) >= 0]
    genes_all = [r["condition"] for r in rows]
    rates_all = np.array([float(r["rate95"]) for r in rows])

    sig = np.load(SIGN, allow_pickle=True)
    scond = [str(c) for c in sig["conditions"]]
    sgenes = [str(g) for g in sig["genes"]]
    LFC = np.asarray(sig["LFC"], dtype=float)
    top = np.argsort(-np.abs(LFC).mean(axis=0))[:500]
    F = LFC[:, top].copy()
    F = F / (np.linalg.norm(F, axis=1, keepdims=True) + 1e-9)
    cond2f = {c: F[i] for i, c in enumerate(scond)}
    idx = [i for i, g in enumerate(genes_all) if g in cond2f]
    X = np.array([cond2f[genes_all[i]] for i in idx])
    y = rates_all[idx]
    h = (y >= 0.10).astype(int)
    gs = [genes_all[i] for i in idx]
    n = len(gs)
    fold = rng.permutation(n) % 5
    print("[m05a] 标签宇宙 %d；阳性 %d" % (n, h.sum()), flush=True)

    # ---- B1 基因表达 ----
    import anndata as ad
    vmean = ad.read_h5ad(H5AD, backed="r").var["mean"].to_numpy(dtype=float)
    g2e = {g: float(vmean[i]) for i, g in enumerate(
        [str(x) for x in ad.read_h5ad(H5AD, backed="r").var_names])}
    expr = np.array([g2e.get(g, 0.0) for g in gs])
    from scipy.stats import spearmanr
    rho_expr = spearmanr(expr, y)[0]
    print("[m05a] B1 基因表达 Spearman = %.3f" % rho_expr, flush=True)

    # ---- B2 GO 特征 ----
    go = pickle.load(open(GENE2GO, "rb"))
    # gene2go_all.pkl: gene -> set(go_terms)（沿用旧项目口径）
    terms = {}
    for g, ts in go.items():
        for t in ts:
            terms[t] = terms.get(t, 0) + 1
    keep_terms = [t for t, c in terms.items() if c >= 10]
    t2i = {t: i for i, t in enumerate(sorted(keep_terms))}
    print("[m05a] GO 特征：%d 基因、%d 项(>=10)" % (len(go), len(keep_terms)),
          flush=True)
    GO = np.zeros((n, len(keep_terms)), dtype=np.float32)
    hit = 0
    for i, g in enumerate(gs):
        if g in go:
            for t in go[g]:
                if t in t2i:
                    GO[i, t2i[t]] = 1.0
            hit += 1
    GO = GO / (np.linalg.norm(GO, axis=1, keepdims=True) + 1e-9)
    print("[m05a] GO 覆盖 %d/%d" % (hit, n), flush=True)

    # ---- B3 随机嵌入 ----
    R = rng.standard_normal((n, 500))
    R = R / (np.linalg.norm(R, axis=1, keepdims=True) + 1e-9)

    def knn_cv(Fmat):
        preds = np.zeros(n)
        for k in range(5):
            tr, te = fold != k, fold == k
            for i in np.flatnonzero(te):
                sim = Fmat[tr] @ Fmat[i]
                preds[i] = y[tr][np.argsort(-sim)[:5]].mean()
        return preds

    def ridge_cv(Fmat, alphas=(0.1, 1.0, 10.0, 100.0)):
        from sklearn.linear_model import Ridge
        from sklearn.model_selection import KFold
        preds = np.zeros(n)
        for k in range(5):
            tr, te = fold != k, fold == k
            best_a, best_m = None, 1e18
            for a in alphas:
                mse = 0.0
                for itr, ite in KFold(3, shuffle=True, random_state=SEED + k
                                      ).split(Fmat[tr]):
                    mdl = Ridge(alpha=a).fit(Fmat[tr][itr], y[tr][itr])
                    mse += ((mdl.predict(Fmat[tr][ite]) - y[tr][ite]) ** 2).mean()
                if mse < best_m:
                    best_m, best_a = mse, a
            mdl = Ridge(alpha=best_a).fit(Fmat[tr], y[tr])
            preds[te] = mdl.predict(Fmat[te])
        return preds

    print("[m05a] 计算各臂...", flush=True)
    preds = {}
    preds["GO_knn"] = knn_cv(GO)
    preds["random_knn"] = knn_cv(R)
    preds["Ridge"] = ridge_cv(X)
    from sklearn.neural_network import MLPRegressor
    pred_mlp = np.zeros(n)
    for k in range(5):
        tr, te = fold != k, fold == k
        mdl = MLPRegressor(hidden_layer_sizes=(64, 32), max_iter=500,
                           random_state=SEED, early_stopping=True,
                           validation_fraction=0.15).fit(X[tr], y[tr])
        pred_mlp[te] = mdl.predict(X[te])
    preds["MLP"] = pred_mlp
    preds["expr_scalar"] = np.full(n, np.nan)
    # expr_scalar 用 Ridge 形式（中心化标量）：
    from sklearn.linear_model import Ridge as R2
    ex = np.log1p(expr)[:, None]
    ex = ex - ex.mean(axis=0)
    pred_ex = np.zeros(n)
    for k in range(5):
        tr, te = fold != k, fold == k
        mdl = R2(alpha=1.0).fit(ex[tr], y[tr])
        pred_ex[te] = mdl.predict(ex[te])
    preds["expr_ridge"] = pred_ex

    np.savez(OUT + "/m05a_baselines.npz",
             genes=np.array(gs), y=y, hidden=h, **preds)
    from scipy.stats import spearmanr
    for name, p in preds.items():
        if np.isnan(p).all():
            continue
        print("[m05a] %s: RMSE=%.4f Spearman=%.3f" %
              (name, float(np.sqrt(np.mean((p - y) ** 2))),
               float(spearmanr(p, y)[0])), flush=True)
    print("M05A_DONE")


if __name__ == "__main__":
    main()
