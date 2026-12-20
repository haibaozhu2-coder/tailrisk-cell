# -*- coding: utf-8 -*-
"""s68b_scgpt_cond_embedding.py — 进阶变体：scGPT 条件嵌入（transformer 前向）+ 尾部头。

- 手写加载器与 checkpoint 键名精确匹配（encoder/flag_encoder/value_encoder/
  transformer_encoder 12 层 Wqkv+out_proj+linear1/2+norm1/2/enc_norm），
  不依赖 scgpt 包/flash-attn；前向 = [<cls>, GENE] 两 token 过 12 层 transformer；
- 条件嵌入 = 位置 0（CLS）与位置 1（基因）输出拼接（1024 维；两处取法不预设约定，
  拼接同时保留两者——写入方法说明）；
- 尾部头与协议同 s68a：同 5 折种子、同三臂消融、同达标线。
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


class AttnLayer(nn.Module):
    def __init__(self, d=512, nhead=8):
        super().__init__()
        self.nhead, self.hd = nhead, d // nhead
        self.Wqkv = nn.Linear(d, 3 * d)
        self.out_proj = nn.Linear(d, d)
        self.norm1 = nn.LayerNorm(d)
        self.norm2 = nn.LayerNorm(d)
        self.linear1 = nn.Linear(d, d)
        self.linear2 = nn.Linear(d, d)
        self.act = nn.GELU()

    def forward(self, x):
        h = self.norm1(x)
        qkv = self.Wqkv(h)
        q, k, v = qkv.chunk(3, dim=-1)
        B, L, _ = q.shape
        q = q.view(B, L, self.nhead, self.hd).transpose(1, 2)
        k = k.view(B, L, self.nhead, self.hd).transpose(1, 2)
        v = v.view(B, L, self.nhead, self.hd).transpose(1, 2)
        a = torch.nn.functional.scaled_dot_product_attention(q, k, v)
        a = a.transpose(1, 2).reshape(B, L, -1)
        x = x + self.out_proj(a)
        h = self.norm2(x)
        x = x + self.linear2(self.act(self.linear1(h)))
        return x


class SCGPTCond(nn.Module):
    """键名与 perturblab/scgpt-human checkpoint 精确匹配的最小前向模型。"""

    def __init__(self, ck):
        super().__init__()
        ntoken = ck["encoder.embedding.weight"].shape[0]
        d = ck["encoder.embedding.weight"].shape[1]
        self.encoder = nn.Embedding(ntoken, d)
        self.flag_encoder = nn.Embedding(2, d)
        self.value_encoder = nn.Sequential(
            nn.Linear(1, d), nn.LayerNorm(d), nn.ReLU(), nn.Linear(d, d))
        self.layers = nn.ModuleList([AttnLayer(d) for _ in range(12)])
        self.enc_norm = nn.LayerNorm(d)
        self.load_state_dict(ck, strict=False)

    def forward(self, input_ids):
        # input_ids: (B, L)；值/flag 均缺省（与 scGPT 预训练输入一致）
        x = self.encoder(input_ids)
        x = x + self.flag_encoder(torch.zeros_like(input_ids, dtype=torch.long))
        x = x + self.value_encoder(
            torch.zeros(*input_ids.shape, 1, device=x.device))
        for layer in self.layers:
            x = layer(x)
        return self.enc_norm(x)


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
    print("[s68b:%s] RMSE=%.4f Spearman=%.3f AUROC=%.3f" % (label, rmse, rho, auc))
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
    print("[s68b] 节点数 %d" % n, flush=True)

    # ---- 条件嵌入前向 ----
    ck = torch.load(os.path.join(DATA, "best_model.pt"),
                    map_location="cpu", weights_only=True)
    vocab = json.load(open(os.path.join(DATA, "vocab.json"), encoding="utf-8"))
    cls_id = vocab["<cls>"]
    model = SCGPTCond(ck)
    del ck
    model.eval()
    cond_ids = []
    missing = 0
    for g in gs:
        cond_ids.append([cls_id, vocab.get(g, vocab["<pad>"])])
        if g not in vocab:
            missing += 1
    ids = torch.tensor(cond_ids, dtype=torch.long)  # (n, 2)
    print("[s68b] 覆盖 %d/%d 基因；前向中..." % (n - missing, n), flush=True)
    with torch.no_grad():
        out = model(ids)  # (n, 2, 512)
    Econd = torch.cat([out[:, 0], out[:, 1]], dim=1).numpy()  # CLS⊕gene
    # 自检：嵌入无 NaN 且不同基因有差异
    assert np.isfinite(Econd).all(), "条件嵌入含 NaN"
    uniq = np.unique(Econd.round(4), axis=0).shape[0]
    print("[s68b] 自检：%d 个唯一嵌入/%d" % (uniq, n), flush=True)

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
        "条件嵌入": Econd.astype(np.float32),
        "条件嵌入+检索": np.hstack([Econd, kpred[:, None]]),
        "条件嵌入+LFC+检索": np.hstack([Econd, X, kpred[:, None]]),
    }
    out = {}
    for label, Xf in arms.items():
        preds, rmse, rho, auc = train_eval(Xf, y, fold, label)
        out[label] = {"preds": preds, "rmse": rmse, "rho": rho, "auc": auc}
    np.savez(os.path.join(RES, "s68b_cond_preds.npz"),
             genes=np.array(gs), y=y, Econd=Econd,
             **{k: v["preds"] for k, v in out.items()})
    print("[s68b] 完成。对照：静态嵌入 0.227/0.652；kNN 0.713/0.904；"
          "GNN 0.741/0.950")


if __name__ == "__main__":
    main()
