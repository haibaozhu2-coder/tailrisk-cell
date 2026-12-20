# -*- coding: utf-8 -*-
"""s72_gears_embedding.py — GEARS 本体基因嵌入测试（预训练大模型证据链第 3 环）。

- 权重：旧项目正式训练 seed=11 GO-only 的 model.pt（D 盘），其 gene_emb 表
  (2128×64) = GEARS 训练所得基因嵌入；基因序 = formal h5ad var gene_name；
- 协议同 s68a：同 5 折种子、三臂（嵌入单独 / +检索 / +LFC+检索）、同达标线。
"""
import csv
import os

import numpy as np
import torch
import torch.nn as nn

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
SIGN = r"D:\虚拟细胞\offtarget\refdb\signatures.npz"
SEED = 42
EPOCHS = 400
LR = 1e-3


def quantile_loss(pred, y, tau):
    d = y - pred
    return (tau * torch.maximum(d, torch.zeros_like(d))
            + (1 - tau) * torch.maximum(-d, torch.zeros_like(d))).mean()


def train_eval(Xfeat, y, fold, label):
    n = len(y)
    preds = np.zeros(n)
    Xt = torch.tensor(Xfeat)
    yt = torch.tensor(y)
    for k in range(5):
        tr, te = fold != k, fold == k
        tr_i = np.flatnonzero(tr)
        model = nn.Sequential(nn.Linear(Xfeat.shape[1], 128), nn.ReLU(),
                              nn.Linear(128, 64), nn.ReLU(),
                              nn.Linear(64, 1))
        opt = torch.optim.Adam(model.parameters(), lr=LR)
        for ep in range(EPOCHS):
            model.train()
            opt.zero_grad()
            p = model(Xt).squeeze(-1)
            loss = (quantile_loss(p[tr_i], yt[tr_i], 0.5)
                    + quantile_loss(p[tr_i], yt[tr_i], 0.9)) / 2
            loss.backward()
            opt.step()
        model.eval()
        with torch.no_grad():
            preds[te] = model(Xt).squeeze(-1).numpy()[te]
    from scipy import stats
    rmse = float(np.sqrt(np.mean((preds - y) ** 2)))
    rho = stats.spearmanr(preds, y)[0]
    from sklearn.metrics import roc_auc_score
    h = (y >= 0.10).astype(int)
    auc = roc_auc_score(h, preds) if h.sum() > 0 else np.nan
    print("[s72:%s] RMSE=%.4f Spearman=%.3f AUROC=%.3f" % (label, rmse, rho, auc))
    return preds, rmse, rho, auc


def main():
    rng = np.random.default_rng(SEED)
    torch.manual_seed(SEED)

    rows = list(csv.DictReader(
        open(os.path.join(RES, "tail_table.csv"), encoding="utf-8-sig")))
    rows = [r for r in rows if r["n_DEG"] not in ("", "-1", "-1.0")]
    genes = [r["condition"] for r in rows]
    rates = np.array([float(r["rate95"]) for r in rows])

    sig = np.load(SIGN, allow_pickle=True)
    scond = [str(c) for c in sig["conditions"]]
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

    # GEARS gene_emb 提取
    ck = torch.load(r"D:\vscode20261212\虚拟细胞\千问分析\formal"
                    r"\weights_formal_seed11_from_scratch\model.pt",
                    map_location="cpu", weights_only=True)
    E_gears = ck["gene_emb.weight"].float().numpy()  # (2128, 64)
    del ck
    gorder = [str(g) for g in np.load(
        os.path.join(RES, "gears_gene_order.npy"), allow_pickle=True)]
    g2i = {g: i for i, g in enumerate(gorder)}
    E = np.zeros((n, 64), dtype=np.float32)
    for i, g in enumerate(gs):
        if g in g2i:
            E[i] = E_gears[g2i[g]]
    n_avail = int(sum(g in g2i for g in gs))
    print("[s72] GEARS 基因空间覆盖 %d/%d" % (n_avail, n), flush=True)

    fold = rng.permutation(n) % 5
    kpred = np.zeros(n, dtype=np.float32)
    for k in range(5):
        tr_i = np.flatnonzero(fold != k)
        for i in range(n):
            sim = X[i] @ X[tr_i].T
            if fold[i] != k:
                sim = np.delete(sim, np.where(tr_i == i)[0][0])
            nbrs = tr_i[np.argsort(-sim)[:5]]
            kpred[i] = y[nbrs].mean()

    arms = {
        "GEARS嵌入": E,
        "GEARS嵌入+检索": np.hstack([E, kpred[:, None]]),
        "GEARS+LFC+检索": np.hstack([E, X, kpred[:, None]]),
    }
    out = {}
    for label, Xf in arms.items():
        preds, rmse, rho, auc = train_eval(Xf, y, fold, label)
        out[label] = {"preds": preds, "rmse": rmse, "rho": rho, "auc": auc}
    np.savez(os.path.join(RES, "s72_gears_preds.npz"),
             genes=np.array(gs), y=y, **{k: v["preds"] for k, v in out.items()})
    print("[s72] 完成。达标线: kNN 0.713/0.904；GNN 0.741/0.950；"
          "scGPT 静态 0.227/0.652；条件 0.010/0.494")


if __name__ == "__main__":
    main()
