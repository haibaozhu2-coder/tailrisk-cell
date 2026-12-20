# -*- coding: utf-8 -*-
"""s73_lingshu_embedding.py — Lingshu 基因嵌入测试（预训练大模型证据链第 4 环，收口）。

- 权重：bibona/lingshu-cell 官方 gene_embeddings.npz（18,036 基因 × 5,120 维，
  ESM2 衍生基因表示）；symbol→ENSG 经 GENCODE v47 GTF 映射；
- 协议同 s68a/s72：同 5 折种子、三臂（嵌入单独 / +检索 / +LFC+检索）、同达标线。
"""
import csv
import os

import numpy as np
import torch
import torch.nn as nn

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
DATA = os.path.join(ROOT, "data", "lingshu")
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
    print("[s73:%s] RMSE=%.4f Spearman=%.3f AUROC=%.3f" % (label, rmse, rho, auc))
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

    # Lingshu 嵌入（symbol → ENSG → 5120d）
    z = np.load(os.path.join(DATA, "gene_embeddings.npz"), allow_pickle=True)
    ensg_keys = set(str(k) for k in z.keys())
    sym2ensg = {str(k): str(v) for k, v in
                np.load(os.path.join(RES, "sym2ensg.npy"),
                        allow_pickle=True)}
    dim = z[list(z.keys())[0]].shape[0]
    E = np.zeros((n, dim), dtype=np.float32)
    covered = 0
    for i, g in enumerate(gs):
        eid = sym2ensg.get(g)
        if eid in ensg_keys:
            E[i] = z[eid]
            covered += 1
    del z
    print("[s73] Lingshu 嵌入覆盖 %d/%d" % (covered, n), flush=True)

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
        "Lingshu嵌入": E,
        "Lingshu嵌入+检索": np.hstack([E, kpred[:, None]]),
        "Lingshu+LFC+检索": np.hstack([E, X, kpred[:, None]]),
    }
    out = {}
    for label, Xf in arms.items():
        preds, rmse, rho, auc = train_eval(Xf, y, fold, label)
        out[label] = {"preds": preds, "rmse": rmse, "rho": rho, "auc": auc}
    np.savez(os.path.join(RES, "s73_lingshu_preds.npz"),
             genes=np.array(gs), y=y, **{k: v["preds"] for k, v in out.items()})
    print("[s73] 完成。达标线: kNN 0.713/0.904；GNN 0.741/0.950；"
          "GEARS 0.074/0.538；scGPT 静态 0.227/0.652、条件 0.010/0.494")


if __name__ == "__main__":
    main()
