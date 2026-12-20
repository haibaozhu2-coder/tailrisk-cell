# -*- coding: utf-8 -*-
"""s67a_tail_baselines.py — H3 前置检验：尾部目标的可预测性（基线 + 检索增强）。

预注册协议（00_项目设计.md §5.3）：
  调整后的尾部预测器须显著优于 ①全局尾部均值 ②go_knn 类迁移基线。
本脚本先立起两条基线 + 一条检索增强基线（kNN 档案迁移），为 GEARS 尾部头
训练（s67b）提供达标线；任务 = 留出基因的尾部占比（rate95）回归 +
隐藏风险二分类（AUROC）。

特征 = 参考库扰动签名（signatures.npz LFC，8,411 维 → top500 |LFC| 空间余弦）。
"""
import csv
import os

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
SIGN = r"D:\虚拟细胞\offtarget\refdb\signatures.npz"
SEED = 42


def main():
    rng = np.random.default_rng(SEED)
    rows = list(csv.DictReader(
        open(os.path.join(RES, "tail_table.csv"), encoding="utf-8-sig")))
    rows = [r for r in rows if r["n_DEG"] not in ("", "-1", "-1.0")
            and int(r["n_DEG"]) >= 0]
    genes = [r["condition"] for r in rows]
    rates = np.array([float(r["rate95"]) for r in rows])
    hidden = np.array([1 if float(r["rate95"]) >= 0.10 else 0 for r in rows])
    print("[s67a] 条件数 %d；rate95 中位 %.3f；隐藏(≥10%%) %d" %
          (len(genes), np.median(rates), hidden.sum()), flush=True)

    sig = np.load(SIGN, allow_pickle=True)
    scond = [str(c) for c in sig["conditions"]]
    sgenes = [str(g) for g in sig["genes"]]
    LFC = np.asarray(sig["LFC"], dtype=float)
    g2i = {g: i for i, g in enumerate(sgenes)}
    # 特征：每条件 LFC 向量的 top500 |LFC| 子空间（行标准化）
    top = np.argsort(-np.abs(LFC).mean(axis=0))[:500]
    F = LFC[:, top].copy()
    F = F / (np.linalg.norm(F, axis=1, keepdims=True) + 1e-9)
    cond2f = {c: F[i] for i, c in enumerate(scond)}

    X = np.array([cond2f[g] for g in genes if g in cond2f])
    idx = [i for i, g in enumerate(genes) if g in cond2f]
    y = rates[idx]
    h = hidden[idx]
    gs = [genes[i] for i in idx]
    print("[s67a] 有签名的条件 %d/%d" % (len(gs), len(genes)), flush=True)

    # 5 折留出（按基因）
    n = len(gs)
    fold = rng.permutation(n) % 5
    res_global, res_knn = [], []
    preds_global, preds_knn = np.zeros(n), np.zeros(n)
    for k in range(5):
        tr, te = fold != k, fold == k
        # 基线①全局尾部均值
        mu = y[tr].mean()
        preds_global[te] = mu
        # 基线②kNN 档案迁移（k=5，余弦）
        for i in np.flatnonzero(te):
            sim = X[tr] @ X[i]
            nn = np.argsort(-sim)[:5]
            preds_knn[i] = y[tr][nn].mean()
    rmse_g = float(np.sqrt(np.mean((preds_global - y) ** 2)))
    rmse_k = float(np.sqrt(np.mean((preds_knn - y) ** 2)))
    rho_g = stats.spearmanr(preds_global, y)[0]
    rho_k = stats.spearmanr(preds_knn, y)[0]
    print("[s67a] 基线①全局均值: RMSE=%.4f Spearman=%.3f" % (rmse_g, rho_g))
    print("[s67a] 基线②kNN迁移 : RMSE=%.4f Spearman=%.3f" % (rmse_k, rho_k))
    # 二分类 AUROC（隐藏风险 ≥10% 尾部）
    from sklearn.metrics import roc_auc_score
    auc_k = roc_auc_score(h, preds_knn) if h.sum() > 0 else np.nan
    print("[s67a] kNN 迁移 隐藏风险 AUROC=%.3f (n_pos=%d)" % (auc_k, h.sum()))
    np.savez(os.path.join(RES, "s67a_baselines.npz"),
             preds_global=preds_global, preds_knn=preds_knn, y=y,
             hidden=hidden, genes=np.array(gs),
             rmse_global=rmse_g, rmse_knn=rmse_k)
    print("[s67a] 完成；达标线已立：GEARS 尾部头须显著优于上述两基线", flush=True)


if __name__ == "__main__":
    main()
