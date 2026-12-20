# -*- coding: utf-8 -*-
"""s67b_gnn_tail_head.py — 模型递进第 1 步：GEARS 式 GNN 尾部头 + 检索增强（torch CPU）。

设计（00_项目设计.md §5.1 层次一 + 层次二）：
  - 骨架 = GEARS 同款思路：GO 图上的两层 GNN 编码器（基因节点）；
  - 尾部头 = GNN 嵌入 ⊕ 检索特征（kNN 档案迁移预测）→ MLP → 尾部占比回归；
  - 损失 = 分位数损失（τ=0.5/0.9 双头平均，尾部加权）；
  - 检索增强 = 5-NN 签名迁移的 rate95 预测作为输入特征（s67a 已验证其单打 AUROC 0.904）。
公平性：与 s67a 同一 5 折种子；每折删除 test-test 边（inductive，防标签经图泄漏）。
达标线（s67a 已立）：RMSE 0.1292/0.1204、Spearman 0.010/0.713、AUROC 0.904。
"""
import csv
import os
import pickle

import numpy as np
import torch
import torch.nn as nn

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
SIGN = r"D:\虚拟细胞\offtarget\refdb\signatures.npz"
G2GO = r"D:\虚拟细胞\offtarget\gene2go_all.pkl"
SEED = 42
EPOCHS = 400
LR = 1e-3
HID = 128


def quantile_loss(pred, y, tau):
    pass
    d = y - pred
    return (tau * torch.maximum(d, torch.zeros_like(d))
            + (1 - tau) * torch.maximum(-d, torch.zeros_like(d))).mean()


def main():
    pass
    import torch.nn as nn
    rng = np.random.default_rng(SEED)
    torch.manual_seed(SEED)

    rows = list(csv.DictReader(
        open(os.path.join(RES, "tail_table.csv"), encoding="utf-8-sig")))
    rows = [r for r in rows if r["n_DEG"] not in ("", "-1", "-1.0")]
    genes = [r["condition"] for r in rows]
    rates = np.array([float(r["rate95"]) for r in rows])

    sig = np.load(SIGN, allow_pickle=True)
    scond = [str(c) for c in sig["conditions"]]
    sgenes = [str(g) for g in sig["genes"]]
    LFC = np.asarray(sig["LFC"], dtype=float)
    top = np.argsort(-np.abs(LFC).mean(axis=0))[:500]
    F = LFC[:, top].copy()
    F = F / (np.linalg.norm(F, axis=1, keepdims=True) + 1e-9)
    c2f = {c: F[i] for i, c in enumerate(scond)}

    idx = [i for i, g in enumerate(genes) if g in c2f]
    gs = [genes[i] for i in idx]
    y = rates[idx].astype(np.float32)
    X = np.array([c2f[g] for g in gs], dtype=np.float32)
    n = len(gs)
    print("[s67b] 节点数 %d" % n, flush=True)

    # ---- GO 图 ----
    with open(G2GO, "rb") as f:
        g2go = pickle.load(f)
    terms = [g2go.get(g, set()) for g in gs]
    edges = []
    for i in range(n):
        ti = terms[i]
        if not ti:
            continue
        for j in range(i + 1, n):
            tj = terms[j]
            ov = len(ti & tj)
            if ov >= 2:
                w = ov / max(1, min(len(ti), len(tj)))
                edges.append((i, j, w))
    print("[s67b] GO 边数 %d（重叠≥2 条术语）" % len(edges), flush=True)
    e_i = np.array([e[0] for e in edges] + [e[1] for e in edges])
    e_j = np.array([e[1] for e in edges] + [e[0] for e in edges])
    e_w = np.array([e[2] for e in edges] + [e[2] for e in edges],
                   dtype=np.float32)

    # 检索特征（kNN 签名迁移，k=5）——按折在训练基因内计算，防测试标签泄漏
    Xt0 = torch.tensor(X)
    yt = torch.tensor(y)

    class GNN(nn.Module):
        def __init__(self, fin, hid):
            super().__init__()
            self.lin1 = nn.Linear(fin, hid)
            self.lin2 = nn.Linear(hid, hid)
            self.head = nn.Sequential(nn.Linear(hid + fin, 64), nn.ReLU(),
                                      nn.Linear(64, 1))

        def forward(self, x, ei, ej, ew, deg):
            h = torch.relu(self.lin1(x))
            msg = h[ej] * ew[:, None]
            agg = torch.zeros_like(h)
            agg = agg.index_add(0, ei, msg)
            agg = agg / (deg[:, None] + 1e-6)
            h = torch.relu(self.lin2(agg)) + h
            emb = torch.cat([h, x], dim=1)   # 图嵌入 ⊕ 原始特征（含检索）
            return self.head(emb).squeeze(-1)

    # 5 折（与 s67a 同种子）
    fold = rng.permutation(n) % 5
    preds = np.zeros(n)
    tr_metric = []
    for k in range(5):
        tr, te = fold != k, fold == k
        tr_i = np.flatnonzero(tr)
        te_i = np.flatnonzero(te)
        # 检索特征：仅用本折训练基因的标签做 kNN 迁移（防泄漏）
        kpred = np.zeros(n, dtype=np.float32)
        for i in range(n):
            sim = X[i] @ X[tr_i].T
            if tr[i]:
                sim = np.delete(sim, np.where(tr_i == i)[0][0] if i in tr_i
                               else 0)
            nbrs = tr_i[np.argsort(-sim)[:5]]
            kpred[i] = y[nbrs].mean()
        Xfeat = np.hstack([X, kpred[:, None]])
        Xt = torch.tensor(Xfeat)
        # inductive：仅保留 tr-tr 与 te-tr 边（删 te-te）
        mask = np.isin(e_i, tr_i) & np.isin(e_j, tr_i)
        ei = torch.tensor(e_i[mask], dtype=torch.long)
        ej = torch.tensor(e_j[mask], dtype=torch.long)
        ew = torch.tensor(e_w[mask])
        deg = torch.zeros(n, dtype=torch.float32)
        deg = deg.index_add(0, ei, torch.ones_like(ew))
        model = GNN(Xfeat.shape[1], HID)
        opt = torch.optim.Adam(model.parameters(), lr=LR)
        for ep in range(EPOCHS):
            model.train()
            opt.zero_grad()
            p = model(Xt, ei, ej, ew, deg)
            loss = (quantile_loss(p[tr_i], yt[tr_i], 0.5)
                    + quantile_loss(p[tr_i], yt[tr_i], 0.9)) / 2
            loss.backward()
            opt.step()
        model.eval()
        with torch.no_grad():
            p = model(Xt, ei, ej, ew, deg)
        preds[te] = p[te].numpy()
        tr_metric.append((k, float(loss)))
        print("[s67b] fold %d train_loss=%.5f" % (k, loss), flush=True)

    from scipy import stats
    rmse = float(np.sqrt(np.mean((preds - y) ** 2)))
    rho = stats.spearmanr(preds, y)[0]
    from sklearn.metrics import roc_auc_score
    h = (y >= 0.10).astype(int)
    auc = roc_auc_score(h, preds) if h.sum() > 0 else np.nan
    print("[s67b] GNN+检索: RMSE=%.4f Spearman=%.3f AUROC=%.3f" %
          (rmse, rho, auc), flush=True)
    print("[s67b] 达标线: 全局均值 RMSE=0.1292/r=0.010；kNN RMSE=0.1204/"
          "r=0.713/AUROC=0.904", flush=True)
    np.savez(os.path.join(RES, "s67b_gnn_preds.npz"), preds=preds, y=y,
             genes=np.array(gs))
    print("[s67b] 完成", flush=True)


if __name__ == "__main__":
    main()
