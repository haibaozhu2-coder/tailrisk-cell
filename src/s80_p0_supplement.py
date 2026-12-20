# -*- coding: utf-8 -*-
"""s80_p0_supplement.py — P0 补充分析：跨细胞系预测评测 + 周期敏感性分析。

④ 跨细胞系：K562 签名特征 → kNN 迁移 → 预测 RPE1 基因的尾部率 → vs RPE1 实测。
⑤ 周期敏感性：按 G2M 通路分把细胞分高/低周期相，分别重算隐藏风险清单稳定性。
输出：results/p0_crossline.csv、p0_cycle_sensitivity.csv + 控制台摘要。
"""
import csv
import os

import numpy as np
from scipy import stats
from sklearn.metrics import roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
SIGN = r"D:\虚拟细胞\offtarget\refdb\signatures.npz"

rng = np.random.default_rng(42)

# ---------- ④ 跨细胞系预测 ----------
print("[s80] === 跨细胞系预测评测（K562 训练 → RPE1 测试）===")
k562_rows = list(csv.DictReader(open(os.path.join(RES, "tail_table.csv"),
                                     encoding="utf-8-sig")))
k562_rows = [r for r in k562_rows if r["n_DEG"] not in ("", "-1", "-1.0")]
kg = [r["condition"] for r in k562_rows]
kr = np.array([float(r["rate95"]) for r in k562_rows])

sig = np.load(SIGN, allow_pickle=True)
scond = [str(c) for c in sig["conditions"]]
LFC = np.asarray(sig["LFC"], dtype=float)
top = np.argsort(-np.abs(LFC).mean(axis=0))[:500]
F = LFC[:, top].copy()
F = F / (np.linalg.norm(F, axis=1, keepdims=True) + 1e-9)
c2f = {c: F[i] for i, c in enumerate(scond)}

train_idx = [i for i, g in enumerate(kg) if g in c2f]
train_g = [kg[i] for i in train_idx]
Xtr = np.array([c2f[g] for g in train_g], dtype=np.float32)
ytr = kr[train_idx].astype(np.float32)

rpe1 = list(csv.DictReader(open(os.path.join(RES, "rpe1_tail_table.csv"),
                                 encoding="utf-8-sig")))
rpe1 = [r for r in rpe1 if r["condition"] in c2f]
rg = [r["condition"] for r in rpe1]
rr = np.array([float(r["rate95"]) for r in rpe1])
Xte = np.array([c2f[g] for g in rg], dtype=np.float32)
n_te = len(rg)
print("[s80] RPE1 测试基因（有 K562 签名）: %d" % n_te)

pred = np.zeros(n_te, dtype=np.float32)
for i in range(n_te):
    sim = Xte[i] @ Xtr.T
    nn = np.argsort(-sim)[:5]
    pred[i] = ytr[nn].mean()
rho = stats.spearmanr(pred, rr)[0]
h = (rr >= 0.10).astype(int)
auc = roc_auc_score(h, pred) if h.sum() >= 3 else np.nan
rmse = float(np.sqrt(np.mean((pred - rr) ** 2)))
print("[s80] 跨细胞系 kNN: Spearman=%.3f AUROC=%.3f RMSE=%.4f (n=%d)" %
      (rho, auc, rmse, n_te))
with open(os.path.join(RES, "p0_crossline.csv"), "w", encoding="utf-8-sig",
          newline="") as f:
    w = csv.writer(f)
    w.writerow(["gene", "rpe1_measured_rate95", "predicted_rate95"])
    for g, m, p in zip(rg, rr, pred):
        w.writerow([g, round(float(m), 4), round(float(p), 4)])
w_all = csv.writer(open(os.path.join(RES, "p0_crossline_summary.csv"), "w",
                        encoding="utf-8-sig", newline=""))
w_all.writerow(["metric", "value"])
w_all.writerow(["spearman", round(float(rho), 3)])
w_all.writerow(["auroc", round(float(auc), 3) if not np.isnan(auc) else ""])
w_all.writerow(["rmse", round(rmse, 4)])
w_all.writerow(["n_test", n_te])

# ---------- ⑤ 周期敏感性 ----------
print("[s80] === 周期敏感性分析 ===")
z = np.load(os.path.join(RES, "percell_scores.npz"), allow_pickle=True)
P = z["P"].astype(np.float32)
names = [str(n) for n in z["path_names"]]
maxz = z["maxz"].astype(float)
cond = z["cond"].astype(str)
ctrl = z["ctrl_mask"].astype(bool)
i_g2m = next(i for i, n in enumerate(names) if "HALLMARK_G2M_CHECKPOINT" in n)
g2m = P[:, i_g2m].astype(float)

meta = {}
for r in csv.DictReader(open(r"D:\虚拟细胞\offtarget\refdb\conditions_meta.csv",
                             encoding="utf-8-sig")):
    try:
        meta[r["condition"]] = int(r["n_DEG"])
    except ValueError:
        pass
orig = set(r["condition"] for r in csv.DictReader(
    open(os.path.join(RES, "hidden_risk_genes.csv"), encoding="utf-8-sig")))

for label, mask in [("高周期相(G2M>0.5)", g2m > 0.5),
                    ("低周期相(G2M<-0.5)", g2m < -0.5),
                    ("全体(参照)", np.ones_like(g2m, dtype=bool))]:
    thr95 = np.percentile(maxz[ctrl & mask], 95)
    ctrl_rate = float((maxz[ctrl & mask] > thr95).mean())
    hidden = []
    for g in sorted(set(cond)):
        m = (cond == g) & mask
        n = int(m.sum())
        if g == "ctrl" or n < 100 or meta.get(g, -1) < 0:
            continue
        rate = float((maxz[m] > thr95).mean())
        se = np.sqrt(ctrl_rate * (1 - ctrl_rate) / n)
        zs = (rate - ctrl_rate) / se if se > 0 else 0
        if meta[g] <= 100 and rate >= 2 * ctrl_rate and zs >= 2:
            hidden.append(g)
    ov = set(hidden) & orig
    print("[s80] %s: 隐藏风险 %d；与原始 71 重叠 %d（%.0f%%）" %
          (label, len(hidden), len(ov), 100.0 * len(ov) / len(orig)))
print("[s80] P0 完成")
