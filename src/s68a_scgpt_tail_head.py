# -*- coding: utf-8 -*-
"""s68a_scgpt_tail_head.py — 模型递进第 2 步（静态嵌入版）：scGPT 基因嵌入 + 尾部适配头。

- scGPT 权重：perturblab/scgpt-human best_model.pt（sha256 6cb5d451…=官方钉定值），
  encoder.embedding.weight = 512 维静态基因嵌入（与旧项目 s29 同配方）；
- 尾部头：嵌入 → MLP → 尾部占比回归；分位数损失（τ=0.5/0.9）；
- 消融三臂（同 5 折种子 42，同 s67a/s67b 协议）：
  a) scGPT 嵌入单独；b) +检索特征；c) +LFC 签名+检索；
- 达标线：kNN r=0.713/AUROC=0.904；GNN+检索 r=0.741/AUROC=0.950（第 1 步）。
"""
import csv
import json
import os

import numpy as np
import torch
import torch.nn as nn

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
DATA = os.path.join(ROOT, "data", "scgpt")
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
        te_i = np.flatnonzero(te)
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
    print("[s68a:%s] RMSE=%.4f Spearman=%.3f AUROC=%.3f" % (label, rmse, rho, auc))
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
    print("[s68a] 节点数 %d" % n, flush=True)

    # scGPT 嵌入
    ck = torch.load(os.path.join(DATA, "best_model.pt"),
                    map_location="cpu", weights_only=True)
    E_full = ck["encoder.embedding.weight"].float().numpy()
    vocab = json.load(open(os.path.join(DATA, "vocab.json"), encoding="utf-8"))
    del ck
    avail = [g in vocab for g in gs]
    E = np.zeros((n, E_full.shape[1]), dtype=np.float32)
    for i, g in enumerate(gs):
        if g in vocab:
            E[i] = E_full[vocab[g]]
    n_avail = int(sum(avail))
    print("[s68a] scGPT 嵌入覆盖 %d/%d 基因" % (n_avail, n), flush=True)

    fold = rng.permutation(n) % 5

    # 检索特征（折内 kNN，同 s67b）
    kpred = np.zeros(n, dtype=np.float32)
    for k in range(5):
        tr_i = np.flatnonzero(fold != k)
        for i in range(n):
            sim = X[i] @ X[tr_i].T
            if fold[i] != k:
                sim = np.delete(sim, np.where(tr_i == i)[0][0])
            nbrs = tr_i[np.argsort(-sim)[:5]]
            kpred[i] = y[nbrs].mean()

    # 三臂消融
    arms = {
        "scGPT嵌入": E,
        "scGPT嵌入+检索": np.hstack([E, kpred[:, None]]),
        "scGPT+LFC+检索": np.hstack([E, X, kpred[:, None]]),
    }
    out = {}
    for label, Xf in arms.items():
        preds, rmse, rho, auc = train_eval(Xf, y, fold, label)
        out[label] = {"preds": preds, "rmse": rmse, "rho": rho, "auc": auc}
    np.savez(os.path.join(RES, "s68a_scgpt_preds.npz"),
             genes=np.array(gs), y=y, **{k: v["preds"] for k, v in out.items()})
    print("[s68a] 完成。达标线: kNN r=0.713/AUROC=0.904；GNN r=0.741/AUROC=0.950")


if __name__ == "__main__":
    main()
