# -*- coding: utf-8 -*-
"""s71_cellcycle_confound.py — 细胞周期混杂排除（外部验证暴露的必做分析）。

动机（Papalexi 负结果）：严重评分尾部可能被细胞周期相位混杂
（Papalexi 严重细胞 = 增殖相；K562 严重细胞 = 增殖关闭——方向相反）。

步骤（全用已存的 percell_scores.npz 的 P 矩阵）：
 1) 周期代理 = HALLMARK_G2M_CHECKPOINT 与 HALLMARK_E2F_TARGETS 通路分；
 2) 混杂量化：对照细胞内 max|z| 与周期分的相关性；严重细胞（>99 分位）的周期分分布；
 3) 周期调整：maxz 对 (G2M, E2F, G2M², E2F²) 全局多项式回归取残差 →
    重算阈值与逐扰动尾部占比 → 与原始 71 清单比对（幸存基因数/率）；
 4) 调整后严重签名：残差超阈细胞的通路 d 向量是否仍为"增殖关闭"签名。
"""
import csv
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")


def main():
    z = np.load(os.path.join(RES, "percell_scores.npz"), allow_pickle=True)
    P = z["P"].astype(np.float32)
    names = [str(n) for n in z["path_names"]]
    maxz = z["maxz"].astype(float)
    cond = z["cond"].astype(str)
    ctrl = z["ctrl_mask"].astype(bool)
    thr95, thr99 = float(z["thr95"]), float(z["thr99"])

    def idx(key):
        for i, n in enumerate(names):
            if key in n:
                return i
        return None

    i_g2m = idx("HALLMARK_G2M_CHECKPOINT")
    i_e2f = idx("HALLMARK_E2F_TARGETS")
    g2m = P[:, i_g2m].astype(float)
    e2f = P[:, i_e2f].astype(float)
    print("[s71] 周期代理：G2M/E2F 通路分", flush=True)

    # 1) 混杂量化
    r_g = np.corrcoef(maxz[ctrl], g2m[ctrl])[0, 1]
    r_e = np.corrcoef(maxz[ctrl], e2f[ctrl])[0, 1]
    print("[s71] 对照内 maxz × G2M: r=%.3f；maxz × E2F: r=%.3f" %
          (r_g, r_e), flush=True)
    sev = maxz > thr99
    print("[s71] 严重细胞 G2M 分位 vs 全体: 中位 %.2f vs %.2f" %
          (np.median(g2m[sev]), np.median(g2m)), flush=True)

    # 2) 多项式回归残差（全局）
    Xd = np.column_stack([g2m, e2f, g2m ** 2, e2f ** 2, g2m * e2f])
    Xd = np.column_stack([np.ones(len(maxz)), Xd])
    beta, *_ = np.linalg.lstsq(Xd, maxz, rcond=None)
    resid = maxz - Xd @ beta
    thr95r, thr99r = np.percentile(resid[ctrl], [95, 99])
    ctrl_rate_r = float((resid[ctrl] > thr95r).mean())
    print("[s71] 周期调整后阈值 95/99 = %.3f/%.3f；对照率 %.4f" %
          (thr95r, thr99r, ctrl_rate_r), flush=True)

    # 3) 调整前后隐藏风险清单比对
    meta = {}
    for r in csv.DictReader(
            open(r"D:\虚拟细胞\offtarget\refdb\conditions_meta.csv",
                 encoding="utf-8-sig")):
        try:
            meta[r["condition"]] = int(r["n_DEG"])
        except ValueError:
            meta[r["condition"]] = -1
    orig = set(r["condition"] for r in csv.DictReader(
        open(os.path.join(RES, "hidden_risk_genes.csv"),
             encoding="utf-8-sig")))
    ctrl_rate0 = 0.05  # 原始对照率 5%
    hidden_r = []
    for g in sorted(set(cond)):
        m = cond == g
        n = int(m.sum())
        if g == "ctrl" or n < 100 or meta.get(g, -1) < 0:
            continue
        rate = float((resid[m] > thr95r).mean())
        se = np.sqrt(ctrl_rate_r * (1 - ctrl_rate_r) / n)
        zstat = (rate - ctrl_rate_r) / se if se > 0 else 0
        if meta[g] <= 100 and rate >= 2 * ctrl_rate_r and zstat >= 2:
            hidden_r.append((g, n, rate, meta[g]))
    hidden_r.sort(key=lambda x: -x[2])
    hset_r = set(g for g, *_ in hidden_r)
    surv = orig & hset_r
    print("[s71] 周期调整后隐藏风险基因 %d；与原始 71 清单重叠 %d（幸存率 %.0f%%）"
          % (len(hidden_r), len(surv), 100.0 * len(surv) / max(1, len(orig))),
          flush=True)
    print("[s71] 幸存基因:", sorted(surv)[:20], flush=True)
    with open(os.path.join(RES, "hidden_risk_after_cycle_adjust.csv"), "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene", "n_cells", "rate95_adj", "n_DEG"])
        for g, n, rate, nd in hidden_r:
            w.writerow([g, n, round(rate, 4), nd])

    # 4) 调整后严重签名（残差超 99 分位）
    sevr = resid > thr99r
    Ps, Po = P[sevr], P[~sevr]
    d_adj = (Ps.mean(axis=0) - Po.mean(axis=0)) / \
        (np.sqrt(Ps.std(axis=0) ** 2 + Po.std(axis=0) ** 2) / 2 + 1e-6)
    order = np.argsort(-np.abs(d_adj))
    print("[s71] 周期调整后严重签名 top12:", flush=True)
    for i in order[:12]:
        print("   %-55s d=%+.2f" % (names[i], d_adj[i]), flush=True)
    k562 = list(csv.DictReader(open(os.path.join(RES, "severe_signature.csv"),
                                    encoding="utf-8-sig")))
    kd = {r["pathway"]: float(r["cohen_d"]) for r in k562}
    common_paths = [n for n in names if n in kd]
    va = np.array([d_adj[names.index(n)] for n in common_paths])
    vk = np.array([kd[n] for n in common_paths])
    rho = np.corrcoef(va, vk)[0, 1]
    print("[s71] 调整后签名 vs 原始 K562 签名 Pearson r=%.3f" % rho,
          flush=True)
    np.savez(os.path.join(RES, "s71_cycle_adjusted.npz"),
             resid=resid, thr95r=thr95r, thr99r=thr99r, d_adj=d_adj,
             path_names=np.array(names))
    print("[s71] 完成", flush=True)


if __name__ == "__main__":
    main()
