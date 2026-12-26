# -*- coding: utf-8 -*-
"""m01a_scoring_methods.py — Module 01: 五种评分方法矩阵 + 尾部指标。

方法（全部 control-calibrated，对照=10,691 non-targeting 细胞）：
  M1 maxz    ：max|pathway z|（s61 口径，直接取自 percell_scores.npz）
  M2 topk    ：Top-5 |z| 均值（Top-K pathway deviation，K=5）
  M3 robust  ：robust multivariate distance——对照列中位数定位 + LedoitWolf
               shrinkage 协方差 Mahalanobis 距离（305 维通路 z 向量）
  M4 latent  ：control-calibrated latent distance——PCA 仅在对照上拟合（20 PC），
               PC 分按对照均值/标准差白化后的 L2 距离
  M5 adverse ：adverse-state score——不良状态模块集合（p53/apoptosis/DNA repair/
               G2M/mitotic/TNFa/IFN/UV/UPR/ROS/hypoxia/E2F）的 mean|z|

尾部指标（每方法 × 阈值 95/97.5/99）：
  T  = 超阈细胞比例；excess = T - 对照率；RR = T / 对照率；
  ES = 超阈细胞分数超出阈值的均值（无超阈细胞 → NA）；B = T × ES（无超阈 → 0）

输出（OUT 目录）：
  m01_ctrl_scores.npz   ：对照细胞 5 方法逐细胞分（校准/自举用）
  m01_thresholds.csv    ：每方法 × 95/97.5/99 阈值与对照超阈率
  m01_percell_{m2,m3,m4,m5}.npz ：全细胞逐细胞分（float32 压缩）
  tailrisk_atlas_long.csv（本脚本生成初步版，m01d 汇合 QC 后出终版）

环境变量 SMOKE=1 → 仅 30,000 细胞 + 400 条件子集（逻辑验证）。
"""
import csv
import os
import sys

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
NPZ = BASE + "/tailrisk_results/percell_scores.npz"
REFDB = BASE + "/offtarget/refdb/conditions_meta.csv"
OUT = BASE + "/tailrisk_m01/out"
os.makedirs(OUT, exist_ok=True)
SMOKE = os.environ.get("SMOKE") == "1"
SEED = 42
CHUNK = 8000
TOPK = 5
N_PC = 20
ADV_KEYS = ("p53", "apoptosis", "dna repair", "g2m", "mitotic", "tnfa",
            "interferon", "uv response", "unfolded", "reactive oxygen",
            "hypoxia", "e2f")


def load_meta():
    meta = {}
    for r in csv.DictReader(open(REFDB, encoding="utf-8-sig")):
        try:
            meta[r["condition"]] = int(r["n_DEG"])
        except ValueError:
            meta[r["condition"]] = -1
    return meta


def main():
    z = np.load(NPZ, allow_pickle=True)
    P = z["P"].astype(np.float32)
    names = [str(n) for n in z["path_names"]]
    cond = z["cond"].astype(str)
    ctrl = z["ctrl_mask"].astype(bool)
    maxz = z["maxz"].astype(float)
    n_cells, n_path = P.shape
    print("[m01a] P %s；pathways=%d" % (str(P.shape), n_path), flush=True)

    if SMOKE:
        rng = np.random.default_rng(SEED)
        keep = rng.choice(n_cells, 30000, replace=False)
        keep = np.sort(np.union1d(np.flatnonzero(ctrl), keep))  # 对照全保留
        P = P[keep]
        cond = cond[keep]
        ctrl = ctrl[keep]
        maxz = maxz[keep]
        print("[m01a] SMOKE 子集：%d 细胞（含 %d 对照）" %
              (len(keep), int(ctrl.sum())), flush=True)

    # ---- M3/M4 的对照拟合 ----
    Pc = P[ctrl].astype(np.float64)
    nc = Pc.shape[0]
    mu_med = np.median(Pc, axis=0)
    print("[m01a] 对照拟合：median + LedoitWolf ...", flush=True)
    from sklearn.covariance import LedoitWolf
    lw = LedoitWolf().fit(Pc - mu_med[None, :])
    S = lw.covariance_          # 305x305 shrinkage
    L = np.linalg.cholesky(S)
    Linv = np.linalg.inv(L)     # 白化阵：z' = (z - mu) @ Linv
    # PCA（对照中心化协方差特征分解 → 全局投影）
    cov = np.cov(Pc.T)          # 对照协方差
    ev, V = np.linalg.eigh(cov)  # 升序
    idx = np.argsort(-ev)[:N_PC]
    Vpc = V[:, idx]             # (n_path, N_PC)
    pc_mean_ctrl = Pc @ Vpc
    pc_sd = pc_mean_ctrl.std(axis=0)
    pc_sd[pc_sd < 1e-8] = 1.0
    print("[m01a] 对照拟合完成", flush=True)

    # ---- 逐细胞计算 M2/M3/M4/M5（分块） ----
    adv_idx = [i for i, n in enumerate(names)
               if any(t in n.lower() for t in ADV_KEYS)]
    print("[m01a] 不良状态模块 %d 个: %s" % (len(adv_idx),
          ", ".join(names[i].split("_")[-1][:28] for i in adv_idx[:6])),
          flush=True)
    topk = np.zeros(len(cond), dtype=np.float32)
    robust = np.zeros(len(cond), dtype=np.float32)
    latent = np.zeros(len(cond), dtype=np.float32)
    adverse = np.zeros(len(cond), dtype=np.float32)
    for lo in range(0, len(cond), CHUNK):
        hi = min(lo + CHUNK, len(cond))
        Px = P[lo:hi].astype(np.float64)
        topk[lo:hi] = np.partition(np.abs(Px), Px.shape[1] - TOPK,
                                   axis=1)[:, -TOPK:].mean(axis=1)
        Z = (Px - mu_med[None, :]) @ Linv
        robust[lo:hi] = np.sqrt((Z ** 2).sum(axis=1))
        S_pc = (Px @ Vpc) / pc_sd[None, :]
        latent[lo:hi] = np.sqrt((S_pc ** 2).sum(axis=1))
        adverse[lo:hi] = np.abs(Px[:, adv_idx]).mean(axis=1)
        if (lo // CHUNK) % 20 == 0:
            print("[m01a] 分块 %d/%d" % (lo // CHUNK,
                  int(np.ceil(len(cond) / CHUNK))), flush=True)

    scores = {"maxz": maxz.astype(np.float32), "topk": topk,
              "robust": robust, "latent": latent, "adverse": adverse}

    # ---- 阈值 + 对照超阈率 ----
    thr_rows = []
    for m, s in scores.items():
        for q in (95, 97.5, 99):
            t = float(np.percentile(s[ctrl], q))
            rate = float((s[ctrl] > t).mean())
            thr_rows.append({"method": m, "percentile": q,
                             "threshold": round(t, 5), "ctrl_rate": rate})
    with open(OUT + "/m01_thresholds.csv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=thr_rows[0].keys())
        w.writeheader()
        w.writerows(thr_rows)
    print("[m01a] 阈值表已存", flush=True)

    # ---- 对照逐细胞分存档（校准/自举用） ----
    np.savez_compressed(OUT + "/m01_ctrl_scores.npz",
                        **{m: s[ctrl] for m, s in scores.items()})
    for m in ("topk", "robust", "latent", "adverse"):
        np.savez_compressed(OUT + "/m01_percell_%s.npz" % m,
                            score=scores[m], cond=cond, ctrl=ctrl)
    print("[m01a] 逐细胞分已存", flush=True)

    # ---- 每条件尾部指标（初步 atlas，长表） ----
    meta = load_meta()
    atlas = []
    for m, s in scores.items():
        thr = {q: float(np.percentile(s[ctrl], q)) for q in (95, 97.5, 99)}
        crate = {q: float((s[ctrl] > thr[q]).mean()) for q in (95, 97.5, 99)}
        for g in sorted(set(cond)):
            if "target" in g.lower() or g.lower() in ("ctrl", "control"):
                continue
            msk = cond == g
            n = int(msk.sum())
            if n < 100:
                continue
            for q in (95, 97.5, 99):
                exc = s[msk] > thr[q]
                T = float(exc.mean())
                k = int(exc.sum())
                if k > 0:
                    ES = float((s[msk][exc] - thr[q]).mean())
                    B = T * ES
                else:
                    ES, B = float("nan"), 0.0
                atlas.append({
                    "condition": g, "method": m, "thr": q,
                    "n_cells": n, "T": round(T, 5),
                    "excess": round(T - crate[q], 5),
                    "RR": round(T / crate[q] if crate[q] > 0 else float("nan"), 4),
                    "ES": round(ES, 4), "B": round(B, 4),
                    "n_DEG": meta.get(g, -1)})
    with open(OUT + "/tailrisk_atlas_long.csv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=atlas[0].keys())
        w.writeheader()
        w.writerows(atlas)
    print("[m01a] atlas 长表 %d 行已存" % len(atlas), flush=True)
    print("M01A_DONE")


if __name__ == "__main__":
    main()
