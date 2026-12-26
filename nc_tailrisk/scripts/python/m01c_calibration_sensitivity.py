# -*- coding: utf-8 -*-
"""m01c_calibration_sensitivity.py — Module 01: 校准交叉拟合 + 阈值敏感性 + 方法比较。

 1) 对照校准交叉拟合：20 次随机对半——阈值在 A 半拟合、B 半评估超阈率
    （期望 ≈5%/2.5%/1%）→ control_calibration.tsv（每方法 × 分位 × 20 折）；
 2) 阈值敏感性：p90/95/97.5/99/99.5 下隐藏风险清单（n_DEG<=100 且 T>=2×对照率
    且经验 p 校正）数量与 Jaccard → threshold_sensitivity.tsv；
 3) 方法比较：方法间 T(95) 的 Spearman 矩阵、top100 尾部条件重叠、
    各方法隐藏风险清单与主方法（maxz）的重叠 → scoring_method_comparison.tsv。

输入：m01a 产物（对照逐细胞分 + 全细胞逐细胞分 + 阈值表 + atlas 长表）。
"""
import csv
import os

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
OUT = BASE + "/tailrisk_m01/out"
NPZ = BASE + "/tailrisk_results/percell_scores.npz"
REFDB = BASE + "/offtarget/refdb/conditions_meta.csv"
N_SPLITS = 20
SEED = 42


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
    cond = z["cond"].astype(str)
    ctrl = z["ctrl_mask"].astype(bool)
    maxz = z["maxz"].astype(float)
    cs = np.load(OUT + "/m01_ctrl_scores.npz")
    methods = ["maxz", "topk", "robust", "latent", "adverse"]
    score = {"maxz": maxz}
    for m in ("topk", "robust", "latent", "adverse"):
        score[m] = np.load(OUT + "/m01_percell_%s.npz" % m)["score"].astype(float)
    ctrl_score = {m: cs[m].astype(float) for m in methods}
    meta = load_meta()

    # ---- 1) 交叉拟合校准 ----
    rng = np.random.default_rng(SEED)
    nc = int(ctrl.sum())
    cal_rows = []
    for split in range(N_SPLITS):
        perm = rng.permutation(nc)
        A, B = perm[:nc // 2], perm[nc // 2:]
        for m in methods:
            for q in (95, 97.5, 99):
                t = float(np.percentile(ctrl_score[m][A], q))
                rate = float((ctrl_score[m][B] > t).mean())
                cal_rows.append({"split": split, "method": m,
                                 "percentile": q,
                                 "threshold_A": round(t, 4),
                                 "rate_B": round(rate, 5)})
    with open(OUT + "/control_calibration.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=cal_rows[0].keys())
        w.writeheader()
        w.writerows(cal_rows)
    print("[m01c] 校准交叉拟合完成（%d 行）" % len(cal_rows), flush=True)

    # ---- 2) 阈值敏感性（隐藏风险清单稳定性） ----
    genes = []
    for g in sorted(set(cond)):
        if "target" in g.lower() or g.lower() in ("ctrl", "control"):
            continue
        n = int((cond == g).sum())
        if n >= 100 and meta.get(g, -1) >= 0:
            genes.append(g)
    print("[m01c] 候选条件 %d（含 n_DEG）" % len(genes), flush=True)

    thr_all = {}
    with open(OUT + "/m01_thresholds.csv", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            thr_all.setdefault(r["method"], {})[float(r["percentile"])] = \
                float(r["threshold"])

    def hidden_list(method, q):
        if q in thr_all[method]:
            t = thr_all[method][q]
        else:
            t = float(np.percentile(ctrl_score[method], q))
            thr_all[method][q] = t
        crate = float((ctrl_score[method] > t).mean())
        hits = []
        for g in genes:
            msk = cond == g
            n = int(msk.sum())
            k = int((score[method][msk] > t).sum())
            rate = k / n
            se = np.sqrt(crate * (1 - crate) / n)
            zstat = (rate - crate) / se if se > 0 else 0
            if meta[g] <= 100 and rate >= 2 * crate and zstat >= 2:
                hits.append(g)
        return set(hits)

    sens_rows = []
    ref = hidden_list("maxz", 95)
    for m in methods:
        for q in (90, 95, 97.5, 99, 99.5):
            hl = hidden_list(m, q)
            jac = (len(ref & hl) / len(ref | hl)) if (ref | hl) else float("nan")
            sens_rows.append({"method": m, "percentile": q,
                              "n_hidden": len(hl),
                              "jaccard_vs_maxz95": round(jac, 4)})
    with open(OUT + "/threshold_sensitivity.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=sens_rows[0].keys())
        w.writeheader()
        w.writerows(sens_rows)
    print("[m01c] 阈值敏感性完成", flush=True)

    # ---- 3) 方法比较 ----
    t95 = {}
    for m in methods:
        t = thr_all[m][95]
        vals = {}
        for g in genes:
            msk = cond == g
            vals[g] = float((score[m][msk] > t).mean())
        t95[m] = vals
    cmat = np.zeros((len(methods), len(methods)))
    for i, m1 in enumerate(methods):
        for j, m2 in enumerate(methods):
            if i == j:
                cmat[i, j] = 1.0
                continue
            gs = sorted(set(t95[m1]) & set(t95[m2]))
            x = np.array([t95[m1][g] for g in gs])
            y = np.array([t95[m2][g] for g in gs])
            cmat[i, j] = np.corrcoef(x, y)[0, 1]
    cmp_rows = []
    for i, m1 in enumerate(methods):
        for j, m2 in enumerate(methods):
            if i < j:
                top1 = set(sorted(t95[m1], key=lambda g: -t95[m1][g])[:100])
                top2 = set(sorted(t95[m2], key=lambda g: -t95[m2][g])[:100])
                cmp_rows.append({"method_A": m1, "method_B": m2,
                                 "spearman_T95": round(float(cmat[i, j]), 4),
                                 "top100_overlap": len(top1 & top2),
                                 "hidden_overlap": len(hidden_list(m1, 95)
                                                       & hidden_list(m2, 95)),
                                 "hidden_A": len(hidden_list(m1, 95)),
                                 "hidden_B": len(hidden_list(m2, 95))})
    with open(OUT + "/scoring_method_comparison.tsv", "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cmp_rows[0].keys())
        w.writeheader()
        w.writerows(cmp_rows)
    print("[m01c] 方法比较完成", flush=True)
    print("M01C_DONE")


if __name__ == "__main__":
    main()
