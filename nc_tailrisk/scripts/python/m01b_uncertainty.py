# -*- coding: utf-8 -*-
"""m01b_uncertainty.py — Module 01: 尾部率不确定性（全方法）。

内容：
 1) beta-binomial 95% CI（Jeffreys 先验）：每条件 × 每方法 × thr95；
 2) 经验零分布：阴性伪扰动——从对照细胞有放回抽样、样本量与真实条件
    尺寸匹配（sizes 取真实分布），1,000 次 → 每条件经验单侧 p + BH-FDR；
 3) 二项 z（s62 口径）与经验 p 的一致性核对；
 4) 效力分析：每 n 的最小可检测尾部率 MDE（80% 功效、单侧 alpha=0.05、
    对照率基准），及实际对照率 5% 下各条件功效；
 5) cell 层 bootstrap（maxz 主方法，1,000 次/条件，分块向量化）；
 6) batch 层 bootstrap：48 批有放回重抽样 → 对照率与阈值的 95%CI。

输出：tailrisk_uncertainty.tsv（长表：condition×method×thr95）、
      m01_empirical_null.npz、m01_power.tsv、m01_batch_bootstrap.tsv。
"""
import csv
import os
import sys

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
NPZ = BASE + "/tailrisk_results/percell_scores.npz"
H5AD = BASE + "/scperturb_gene_ReplogleWeissman2022_K562_essential.h5ad"
OUT = BASE + "/tailrisk_m01/out"
REFDB = BASE + "/offtarget/refdb/conditions_meta.csv"
N_NULL = 1000
N_BOOT = 1000
SEED = 42


def load_meta():
    meta = {}
    for r in csv.DictReader(open(REFDB, encoding="utf-8-sig")):
        try:
            meta[r["condition"]] = int(r["n_DEG"])
        except ValueError:
            meta[r["condition"]] = -1
    return meta


def bh(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    adj = np.empty(n)
    adj[order] = np.minimum(1, p[order] * n / (np.arange(n) + 1))
    for i in range(n - 2, -1, -1):
        adj[order[i]] = min(adj[order[i]], adj[order[i + 1]])
    return adj


def main():
    z = np.load(NPZ, allow_pickle=True)
    cond = z["cond"].astype(str)
    ctrl = z["ctrl_mask"].astype(bool)
    maxz = z["maxz"].astype(float)
    import anndata as ad
    batch = ad.read_h5ad(H5AD, backed="r").obs["batch"].astype(str).values

    thr = {}
    with open(OUT + "/m01_thresholds.csv", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            if r["percentile"] == "95":
                thr[r["method"]] = float(r["threshold"])
    ctrl_scores = np.load(OUT + "/m01_ctrl_scores.npz")
    methods = sorted(thr.keys())
    print("[m01b] 方法 %s；thr95: %s" % (methods,
          {m: round(thr[m], 3) for m in methods}), flush=True)

    # 每方法逐细胞分（maxz 来自主 npz，其余来自 m01a 逐细胞 npz）
    score = {}
    score["maxz"] = maxz
    for m in ("topk", "robust", "latent", "adverse"):
        score[m] = np.load(OUT + "/m01_percell_%s.npz" % m)["score"].astype(float)
    ctrl_score = {m: ctrl_scores[m].astype(float) for m in methods}

    # ---- 条件清单（与 m01a 同口径：排除对照类、>=100 细胞） ----
    genes = []
    for g in sorted(set(cond)):
        if "target" in g.lower() or g.lower() in ("ctrl", "control"):
            continue
        n = int((cond == g).sum())
        if n >= 100:
            genes.append((g, n))
    print("[m01b] 条件数 %d" % len(genes), flush=True)

    # ---- 1) beta-binomial Jeffreys CI ----
    from scipy.stats import beta as beta_dist
    rows = []
    for g, n in genes:
        msk = cond == g
        for m in methods:
            k = int((score[m][msk] > thr[m]).sum())
            a, b = k + 0.5, n - k + 0.5
            lo, hi = beta_dist.ppf([0.025, 0.975], a, b)
            rows.append({"condition": g, "method": m, "n_cells": n,
                         "T": round(k / n, 5),
                         "T_lo95": round(float(lo), 5),
                         "T_hi95": round(float(hi), 5)})
    print("[m01b] beta-binomial CI 完成 %d 行" % len(rows), flush=True)

    # ---- 2) 经验零分布（样本量匹配伪扰动） ----
    rng = np.random.default_rng(SEED)
    sizes = np.array([n for _, n in genes])
    smax = int(sizes.max())
    ctrl_all = {m: ctrl_score[m] for m in methods}
    # 一次抽 1000 x smax 的对照分，用前缀计数求任意尺寸的尾部率
    null_rates = {}
    for m in methods:
        draw = rng.choice(ctrl_all[m], size=(N_NULL, smax), replace=True)
        over = (draw > thr[m]).cumsum(axis=1)
        null_rates[m] = over / np.arange(1, smax + 1)[None, :]
        print("[m01b] %s 伪扰动完成" % m, flush=True)

    emp_p = {}
    for m in methods:
        pp = np.empty(len(genes))
        for i, (g, n) in enumerate(genes):
            T = float((score[m][cond == g] > thr[m]).mean())
            null = null_rates[m][:, n - 1]
            pp[i] = (1 + float((null >= T).sum())) / (N_NULL + 1)
        emp_p[m] = pp
    for i, (g, n) in enumerate(genes):
        for j, m in enumerate(methods):
            rows[i * len(methods) + j]["emp_p"] = round(float(emp_p[m][i]), 6)
    # BH-FDR（按方法 × thr95 分别校正）
    fdr = {}
    for m in methods:
        fdr[m] = bh(np.array([emp_p[m][i] for i in range(len(genes))]))
    for i, (g, n) in enumerate(genes):
        for j, m in enumerate(methods):
            rows[i * len(methods) + j]["BH_FDR"] = round(float(fdr[m][i]), 6)
    print("[m01b] 经验 p + FDR 完成", flush=True)

    # ---- 3) 二项 z 对照 ----
    for i, (g, n) in enumerate(genes):
        for j, m in enumerate(methods):
            T = rows[i * len(methods) + j]["T"]
            se = np.sqrt(0.05 * 0.95 / n)
            rows[i * len(methods) + j]["binom_z"] = round((T - 0.05) / se, 3)

    # ---- 4) 效力分析 ----
    from scipy.stats import norm
    zcrit = norm.ppf(0.95)
    pow_rows = []
    for n in sorted(set(sizes)):
        p0 = 0.05
        # MDE: 找 p1 使 P(rate >= crit(p0)) = 0.8
        crit = p0 + zcrit * np.sqrt(p0 * (1 - p0) / n)
        p1 = 0.05
        while p1 < 0.99:
            sd1 = np.sqrt(p1 * (1 - p1) / n)
            pw = 1 - norm.cdf((crit - p1) / sd1)
            if pw >= 0.8:
                break
            p1 += 0.0005
        pow_rows.append({"n_cells": n, "MDE_rate": round(p1, 4),
                         "MDE_fold": round(p1 / p0, 2),
                         "power_at_2x_ctrl": round(
                             1 - norm.cdf((crit - 0.10) / np.sqrt(0.1 * 0.9 / n)), 3)})
    with open(OUT + "/m01_power.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=pow_rows[0].keys())
        w.writeheader()
        w.writerows(pow_rows)
    print("[m01b] 效力表完成", flush=True)

    # ---- 5) cell 层 bootstrap（maxz 主方法，逐条件向量化分块） ----
    cond_msk = {}
    for g, n in genes:
        cond_msk[g] = np.flatnonzero(cond == g)
    boot = []
    for g, n in genes:
        idx = cond_msk[g]
        draws = rng.integers(0, n, size=(N_BOOT, n))
        rates = (score["maxz"][idx][draws] > thr["maxz"]).mean(axis=1)
        boot.append({"condition": g, "n_cells": n,
                     "T_boot_mean": round(float(rates.mean()), 5),
                     "T_boot_lo95": round(float(np.percentile(rates, 2.5)), 5),
                     "T_boot_hi95": round(float(np.percentile(rates, 97.5)), 5)})
    for i, (g, n) in enumerate(genes):
        for j, m in enumerate(methods):
            if m == "maxz":
                rows[i * len(methods) + j].update(
                    {"T_boot_lo95": boot[i]["T_boot_lo95"],
                     "T_boot_hi95": boot[i]["T_boot_hi95"]})
            else:
                rows[i * len(methods) + j].update(
                    {"T_boot_lo95": "", "T_boot_hi95": ""})
    print("[m01b] cell bootstrap 完成", flush=True)

    # ---- 6) batch 层 bootstrap（对照率/阈值稳定性） ----
    if batch is not None:
        batches = np.unique(batch[ctrl])
        bt = {}
        for m in methods:
            sc = ctrl_score[m]
            draws = rng.integers(0, len(batches), size=(N_BOOT, len(batches)))
            q = np.empty(N_BOOT)
            r95 = np.empty(N_BOOT)
            for i in range(N_BOOT):
                sel = np.isin(batch[ctrl], batches[draws[i]])
                q[i] = np.percentile(sc[sel], 95)
                r95[i] = (sc[sel] > q[i]).mean()
            bt[m] = (np.percentile(q, [2.5, 97.5]),
                     np.percentile(r95, [2.5, 97.5]))
        with open(OUT + "/m01_batch_bootstrap.tsv", "w", encoding="utf-8-sig",
                  newline="") as f:
            w = csv.writer(f)
            w.writerow(["method", "thr95_lo", "thr95_hi",
                        "ctrl_rate_lo", "ctrl_rate_hi"])
            for m in methods:
                w.writerow([m, round(bt[m][0][0], 4), round(bt[m][0][1], 4),
                            round(bt[m][1][0], 4), round(bt[m][1][1], 4)])
        print("[m01b] batch bootstrap 完成", flush=True)

    with open(OUT + "/tailrisk_uncertainty.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    print("[m01b] tailrisk_uncertainty.tsv %d 行已存" % len(rows), flush=True)
    np.savez_compressed(OUT + "/m01_empirical_null.npz",
                        **{m: null_rates[m] for m in methods})
    print("M01B_DONE")


if __name__ == "__main__":
    main()
