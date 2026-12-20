# -*- coding: utf-8 -*-
"""s74_tail_service.py — 尾部风险查询服务（产品化核心模块）。

对任意基因返回尾部风险档案：
  mode ∈ {measured, knn, gnn, unavailable}
  - measured：基因在 1,300 条件尾部表中（K562 L1 实测）；
  - knn：库外基因但有扰动签名 → 5-NN 签名迁移预测（AUROC 0.904）；
  - gnn：GNN 尾部头（GO 图 + 检索增强，全数据重训的部署版；CV AUROC 0.950）；
  - unavailable：无签名、无实测 → 如实返回不可评估。

同时输出 tail_tier：高（rate95≥10% 或 hidden_risk）/ 中（对照率<rate95<10%）/
低（≤对照率 5%）。
用法（模块）：
  from s74_tail_service import TailService
  ts = TailService()           # 首次构建+训练部署版 GNN（~10 分钟），产物缓存
  ts.query("MAX")              # -> dict(mode, rate95, rate99, strength, tier, hidden)
"""
import csv
import json
import os
import pickle

import numpy as np
import torch
import torch.nn as nn

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
PRODUCT = os.path.join(ROOT, "product")
SIGN = r"D:\虚拟细胞\offtarget\refdb\signatures.npz"
G2GO = r"D:\虚拟细胞\offtarget\gene2go_all.pkl"
SEED = 42
EPOCHS = 400
LR = 1e-3
CTRL_RATE95 = 0.05  # 对照自身超阈率（阶段 B 实测）


def quantile_loss(pred, y, tau):
    d = y - pred
    return (tau * torch.maximum(d, torch.zeros_like(d))
            + (1 - tau) * torch.maximum(-d, torch.zeros_like(d))).mean()


class TailService:
    def __init__(self, train=True):
        os.makedirs(PRODUCT, exist_ok=True)
        self._load_data()
        self._load_measured()
        self._build_knn()
        if train:
            self._train_deploy_gnn()

    # ---- 数据 ----
    def _load_data(self):
        rows = list(csv.DictReader(
            open(os.path.join(RES, "tail_table.csv"), encoding="utf-8-sig")))
        rows = [r for r in rows if r["n_DEG"] not in ("", "-1", "-1.0")]
        self.genes = [r["condition"] for r in rows]
        self.rates = np.array([float(r["rate95"]) for r in rows])
        sig = np.load(SIGN, allow_pickle=True)
        scond = [str(c) for c in sig["conditions"]]
        LFC = np.asarray(sig["LFC"], dtype=float)
        top = np.argsort(-np.abs(LFC).mean(axis=0))[:500]
        F = LFC[:, top].copy()
        F = F / (np.linalg.norm(F, axis=1, keepdims=True) + 1e-9)
        self.c2f = {c: F[i] for i, c in enumerate(scond)}
        self.F500 = F
        self.F500_cond = scond
        # 检索目标空间 = 有尾部标签的 1,296 基因（rates 同序）
        self.Xtail = np.array([self.c2f[g] for g in self.genes],
                              dtype=np.float32)

    def _load_measured(self):
        rows = list(csv.DictReader(
            open(os.path.join(RES, "tail_table.csv"), encoding="utf-8-sig")))
        self.measured = {}
        for r in rows:
            self.measured[r["condition"]] = {
                "rate95": float(r["rate95"]),
                "rate99": float(r["rate99"]),
                "strength": float(r["tail_strength95"])
                if r["tail_strength95"] not in ("", "nan") else np.nan,
                "n_cells": int(r["n_cells"]),
                "n_DEG": r["n_DEG"],
            }
        self.hidden = set(r["condition"] for r in csv.DictReader(
            open(os.path.join(RES, "hidden_risk_genes.csv"),
                 encoding="utf-8-sig")))
        self.hidden_adj = set(r[0] for r in csv.reader(
            open(os.path.join(RES, "hidden_risk_after_cycle_adjust.csv"),
                 encoding="utf-8-sig")) if r and r[0] != "gene")

    def _build_knn(self):
        self.knn = {}
        y = self.rates
        X = np.array([self.c2f[g] for g in self.genes], dtype=np.float32)
        for i, g in enumerate(self.genes):
            sim = X @ X[i]
            sim[i] = -1
            nbrs = np.argsort(-sim)[:5]
            self.knn[g] = float(y[nbrs].mean())

    # ---- 部署版 GNN（全数据训练，评估指标沿用 5 折 CV 数字） ----
    def _train_deploy_gnn(self):
        cache = os.path.join(PRODUCT, "gnn_deploy.pt")
        meta_cache = os.path.join(PRODUCT, "gnn_meta.json")
        if os.path.exists(cache):
            return
        print("[s74] 训练部署版 GNN（全数据）...", flush=True)
        with open(G2GO, "rb") as f:
            g2go = pickle.load(f)
        n = len(self.genes)
        edges = []
        terms = [g2go.get(g, set()) for g in self.genes]
        for i in range(n):
            ti = terms[i]
            if not ti:
                continue
            for j in range(i + 1, n):
                ov = len(ti & terms[j])
                if ov >= 2:
                    w = ov / max(1, min(len(ti), len(terms[j])))
                    edges.append((i, j, w))
        e_i = np.array([e[0] for e in edges] + [e[1] for e in edges])
        e_j = np.array([e[1] for e in edges] + [e[0] for e in edges])
        e_w = np.array([e[2] for e in edges] + [e[2] for e in edges],
                       dtype=np.float32)
        kpred = np.array([self.knn[g] for g in self.genes], dtype=np.float32)
        X = np.array([self.c2f[g] for g in self.genes], dtype=np.float32)
        Xfeat = np.hstack([X, kpred[:, None]])
        Xt = torch.tensor(Xfeat)
        yt = torch.tensor(self.rates.astype(np.float32))

        class GNN(nn.Module):
            def __init__(self, fin, hid=128):
                super().__init__()
                self.lin1 = nn.Linear(fin, hid)
                self.lin2 = nn.Linear(hid, hid)
                self.head = nn.Sequential(nn.Linear(hid + fin, 64), nn.ReLU(),
                                          nn.Linear(64, 1))

            def forward(self, x, ei, ej, ew, deg):
                h = torch.relu(self.lin1(x))
                msg = h[ej] * ew[:, None]
                agg = torch.zeros_like(h).index_add(0, ei, msg)
                agg = agg / (deg[:, None] + 1e-6)
                h = torch.relu(self.lin2(agg)) + h
                return self.head(torch.cat([h, x], dim=1)).squeeze(-1)

        ei = torch.tensor(e_i, dtype=torch.long)
        ej = torch.tensor(e_j, dtype=torch.long)
        ew = torch.tensor(e_w)
        deg = torch.zeros(n).index_add(0, ei, torch.ones_like(ew))
        model = GNN(Xfeat.shape[1])
        opt = torch.optim.Adam(model.parameters(), lr=LR)
        for ep in range(EPOCHS):
            opt.zero_grad()
            p = model(Xt, ei, ej, ew, deg)
            loss = (quantile_loss(p, yt, 0.5) + quantile_loss(p, yt, 0.9)) / 2
            loss.backward()
            opt.step()
        model.eval()
        with torch.no_grad():
            preds = model(Xt, ei, ej, ew, deg).numpy()
        torch.save({"state": model.state_dict(), "fin": Xfeat.shape[1]},
                   cache)
        self.gnn_preds = {g: float(p) for g, p in zip(self.genes, preds)}
        with open(meta_cache, "w", encoding="utf-8") as f:
            json.dump({"cv_spearman": 0.741, "cv_auroc": 0.950,
                       "n_genes": n, "trained_on": "K562 1,296 条件"},
                      f, ensure_ascii=False, indent=2)
        print("[s74] 部署版 GNN 完成", flush=True)

    # ---- 查询 ----
    def tier_of(self, rate95, hidden):
        if hidden or rate95 >= 0.10:
            return "高"
        if rate95 > CTRL_RATE95 * 1.5:
            return "中"
        return "低"

    def query(self, gene):
        if gene in self.measured:
            m = self.measured[gene]
            return {
                "gene": gene, "mode": "measured", "rate95": m["rate95"],
                "rate99": m["rate99"], "strength": m["strength"],
                "n_cells": m["n_cells"],
                "hidden_risk": gene in self.hidden,
                "hidden_risk_cycle_adj": gene in self.hidden_adj,
                "tier": self.tier_of(m["rate95"], gene in self.hidden),
            }
        if gene in self.c2f:
            k = self.knn.get(gene)
            if k is None:
                sim = self.c2f[gene] @ self.Xtail.T
                nbrs = np.argsort(-sim)[:5]
                k = float(self.rates[nbrs].mean())
            g = getattr(self, "gnn_preds", {}).get(gene, k)
            return {
                "gene": gene, "mode": "gnn" if gene in
                getattr(self, "gnn_preds", {}) else "knn",
                "rate95": round(float(g), 4),
                "rate99": None, "strength": None, "n_cells": None,
                "hidden_risk": None,
                "hidden_risk_cycle_adj": None,
                "tier": self.tier_of(float(g), False),
            }
        return {"gene": gene, "mode": "unavailable", "rate95": None,
                "rate99": None, "strength": None, "n_cells": None,
                "hidden_risk": None, "hidden_risk_cycle_adj": None,
                "tier": "不可评估"}


if __name__ == "__main__":
    ts = TailService()
    for g in ["MAX", "PPRC1", "BCAR1", "PCNA", "TP53"]:
        print(ts.query(g))
