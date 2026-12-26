# -*- coding: utf-8 -*-
"""m02_decoupling.py — Module 02: 均值与尾部解耦（六种均值维度 + 匹配 + 稳定性）。

均值维度（每条件）：
  M1 n_DEG（refdb）；M2 mean|LFC|（signatures.npz 全基因与 |LFC|>0.5 子集）；
  M3 pseudobulk L2 = ||LFC||2；M4 平均通路扰动 = 条件平均通路 z 向量的
  max|·| 与 L2；M5 latent 质心距离（条件平均通路向量 vs 对照质心，白化）；
  M6 平均不良状态分（m01a adverse 逐细胞分条件均值）。

分析：
  A) Spearman + 分位箱均值（非线性检查）：rate95 × 各均值维度；
  B) 均值匹配基因对：隐藏基因 vs 非隐藏（n_DEG±10 且 n_cells±10% 卡尺，
     1:1 最近邻，无放回）→ 配对 rate95 差（Wilcoxon signed-rank）；
  C) 条件尾部残差：rate95 对 n_DEG 秩回归残差 → z≥2 的隐藏清单；
  D) 隐藏风险稳定性：100 次 cell 层 bootstrap → 每基因入列频率 + 列表 Jaccard。

输出：mean_tail_association.tsv、matched_gene_pairs.tsv、
      mean_tail_residuals.tsv、hidden_risk_stability.tsv。
"""
import csv
import os

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
NPZ = BASE + "/tailrisk_results/percell_scores.npz"
OUT = BASE + "/tailrisk_m01/out"
REFDB = BASE + "/offtarget/refdb/conditions_meta.csv"
SIGN = BASE + "/offtarget/refdb/signatures.npz"
SEED = 42
N_BOOT = 100


def spearman(x, y):
    x = np.argsort(np.argsort(x)).astype(float)
    y = np.argsort(np.argsort(y)).astype(float)
    return float(np.corrcoef(x, y)[0, 1])


def main():
    z = np.load(NPZ, allow_pickle=True)
    P = z["P"].astype(np.float32)
    cond = z["cond"].astype(str)
    ctrl = z["ctrl_mask"].astype(bool)
    maxz = z["maxz"].astype(float)
    adv = np.load(OUT + "/m01_percell_adverse.npz")["score"].astype(float)

    meta = {}
    for r in csv.DictReader(open(REFDB, encoding="utf-8-sig")):
        try:
            meta[r["condition"]] = int(r["n_DEG"])
        except ValueError:
            meta[r["condition"]] = -1
    sig = np.load(SIGN, allow_pickle=True)
    scond = [str(c) for c in sig["conditions"]]
    sgenes = [str(g) for g in sig["genes"]]
    LFC = sig["LFC"]
    cond2i = {c: i for i, c in enumerate(scond)}
    hidden = {r["condition"] for r in csv.DictReader(
        open(BASE + "/tailrisk_results/hidden_risk_genes.csv",
             encoding="utf-8-sig"))}

    # ---- 条件级聚合 ----
    genes, rows = [], []
    for g in sorted(set(cond)):
        if "target" in g.lower() or g.lower() in ("ctrl", "control"):
            continue
        msk = cond == g
        n = int(msk.sum())
        if n < 100:
            continue
        genes.append(g)
        meanP = P[msk].mean(axis=0)
        i = cond2i.get(g)
        if i is not None:
            lfc = LFC[i].astype(float)
            mlfc = float(np.abs(lfc).mean())
            mlfc_deg = float(np.abs(lfc[np.abs(lfc) > 0.5]).mean()) \
                if (np.abs(lfc) > 0.5).any() else 0.0
            l2 = float(np.sqrt((lfc ** 2).sum()))
        else:
            mlfc = mlfc_deg = l2 = float("nan")
        rows.append({"condition": g, "n_cells": n,
                     "rate95": float((maxz[msk] > float(z["thr95"])).mean()),
                     "n_DEG": meta.get(g, -1),
                     "mean_absLFC": round(mlfc, 4),
                     "mean_absLFC_deg": round(mlfc_deg, 4),
                     "L2_LFC": round(l2, 3),
                     "meanP_maxz": round(float(np.abs(meanP).max()), 3),
                     "meanP_L2": round(float(np.sqrt((meanP ** 2).sum())), 3),
                     "mean_adverse": round(float(adv[msk].mean()), 3)})
    # M5 latent 质心距离（对照拟合白化）
    Pc = P[ctrl].astype(np.float64)
    mu = Pc.mean(axis=0)
    from sklearn.covariance import LedoitWolf
    S = LedoitWolf().fit(Pc - mu[None, :]).covariance_
    Linv = np.linalg.inv(np.linalg.cholesky(S))
    ev, V = np.linalg.eigh(np.cov(Pc.T))
    Vpc = V[:, np.argsort(-ev)[:20]]
    pc_sd = (Pc @ Vpc).std(axis=0)
    pc_sd[pc_sd < 1e-8] = 1.0
    row2 = {}
    for r in rows:
        msk = cond == r["condition"]
        meanP = P[msk].mean(axis=0).astype(np.float64)
        Zc = (meanP - mu) @ Linv
        Spc = (meanP @ Vpc) / pc_sd
        r["latent_d"] = round(float(np.sqrt((Zc ** 2).sum())), 3)
        r["latent_d_pc"] = round(float(np.sqrt((Spc ** 2).sum())), 3)
        row2[r["condition"]] = r

    # ---- A) 关联 ----
    assoc = []
    for k in ("n_DEG", "mean_absLFC", "mean_absLFC_deg", "L2_LFC",
              "meanP_maxz", "meanP_L2", "mean_adverse", "latent_d"):
        x = np.array([r[k] for r in rows], dtype=float)
        ok = np.isfinite(x)
        rate = np.array([r["rate95"] for r in rows])
        rho = spearman(rate[ok], x[ok])
        # 分位箱均值（10 箱）
        order = np.argsort(x[ok])
        bins = np.array_split(order, 10)
        bm = [rate[ok][b].mean() for b in bins]
        assoc.append({"mean_metric": k, "spearman": round(rho, 4),
                      "bin_means_lo_to_hi": ";".join("%.3f" % v for v in bm),
                      "n": int(ok.sum())})
    with open(OUT + "/mean_tail_association.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=assoc[0].keys())
        w.writeheader()
        w.writerows(assoc)
    print("[m02] 关联表完成", flush=True)

    # ---- B) 均值匹配基因对 ----
    rng = np.random.default_rng(SEED)
    nonh = [r for r in rows if r["condition"] not in hidden
            and r["n_DEG"] >= 0]
    pairs = []
    for r in sorted(rows, key=lambda x: -x["rate95"]):
        if r["condition"] not in hidden:
            continue
        cand = [q for q in nonh if abs(q["n_DEG"] - r["n_DEG"]) <= 10
                and abs(q["n_cells"] - r["n_cells"]) <= 0.1 * r["n_cells"]]
        if not cand:
            pairs.append({"hidden_gene": r["condition"], "matched_gene": "",
                          "rate95_h": r["rate95"], "rate95_m": "",
                          "d_rate": "", "n_DEG_h": r["n_DEG"],
                          "n_DEG_m": ""})
            continue
        best = min(cand, key=lambda q: abs(q["n_DEG"] - r["n_DEG"]))
        nonh.remove(best)
        pairs.append({"hidden_gene": r["condition"],
                      "matched_gene": best["condition"],
                      "rate95_h": round(r["rate95"], 4),
                      "rate95_m": round(best["rate95"], 4),
                      "d_rate": round(r["rate95"] - best["rate95"], 4),
                      "n_DEG_h": r["n_DEG"], "n_DEG_m": best["n_DEG"]})
    dh = np.array([p["d_rate"] for p in pairs if p["d_rate"] != ""])
    from scipy.stats import wilcoxon
    w = wilcoxon(dh) if len(dh) >= 5 else None
    print("[m02] 匹配对 %d/%d；配对 rate95 差中位 %.3f；Wilcoxon p=%s" %
          (len(dh), len(pairs), float(np.median(dh)),
           "%.3g" % w.pvalue if w else "NA"), flush=True)
    with open(OUT + "/matched_gene_pairs.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w2 = csv.DictWriter(f, fieldnames=pairs[0].keys())
        w2.writeheader()
        w2.writerows(pairs)

    # ---- C) 条件尾部残差（n_DEG 秩回归） ----
    x = np.array([r["n_DEG"] for r in rows], dtype=float)
    rate = np.array([r["rate95"] for r in rows])
    ok = x >= 0
    rx = np.argsort(np.argsort(x[ok])).astype(float)
    rn = np.argsort(np.argsort(rate[ok])).astype(float)
    beta = (rn @ rx) / (rx @ rx)
    resid = rn - beta * rx
    zr = (resid - resid.mean()) / resid.std()
    res_hidden = []
    for r, rv in zip([r for r, o in zip(rows, ok) if o], zr):
        if rv >= 2 and r["n_DEG"] <= 100:
            res_hidden.append({"condition": r["condition"],
                               "resid_z": round(float(rv), 3),
                               "n_DEG": r["n_DEG"],
                               "rate95": r["rate95"]})
    res_hidden.sort(key=lambda r: -r["resid_z"])
    with open(OUT + "/mean_tail_residuals.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w3 = csv.DictWriter(f, fieldnames=res_hidden[0].keys())
        w3.writeheader()
        w3.writerows(res_hidden)
    print("[m02] 残差隐藏清单 %d；与主 71 重叠 %d" %
          (len(res_hidden),
           len({r["condition"] for r in res_hidden} & hidden)), flush=True)

    # ---- D) 稳定性 bootstrap（100 次 cell 层） ----
    idx = {r["condition"]: np.flatnonzero(cond == r["condition"])
           for r in rows}
    thr95 = float(z["thr95"])
    boot_hits = {r["condition"]: 0 for r in rows}
    for it in range(N_BOOT):
        for r in rows:
            i = idx[r["condition"]]
            n = len(i)
            s = rng.integers(0, n, size=n)
            rate_b = float((maxz[i[s]] > thr95).mean())
            se = np.sqrt(0.05 * 0.95 / n)
            if r["n_DEG"] >= 0 and r["n_DEG"] <= 100 and \
                    rate_b >= 0.10 and (rate_b - 0.05) / se >= 2:
                boot_hits[r["condition"]] += 1
        if (it + 1) % 25 == 0:
            print("[m02] bootstrap %d/%d" % (it + 1, N_BOOT), flush=True)
    stab = []
    for r in rows:
        stab.append({"condition": r["condition"], "boot_in_frac":
                     round(boot_hits[r["condition"]] / N_BOOT, 3),
                     "n_DEG": r["n_DEG"], "rate95": r["rate95"]})
    stab.sort(key=lambda x: -x["boot_in_frac"])
    hboot = {s["condition"] for s in stab if s["boot_in_frac"] >= 0.5}
    jac = len(hboot & hidden) / len(hboot | hidden)
    print("[m02] bootstrap 稳定清单 (>=50%%) %d；与 71 的 Jaccard %.3f" %
          (len(hboot), jac), flush=True)
    with open(OUT + "/hidden_risk_stability.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w4 = csv.DictWriter(f, fieldnames=stab[0].keys())
        w4.writeheader()
        w4.writerows(stab)
    print("M02_DONE")


if __name__ == "__main__":
    main()
