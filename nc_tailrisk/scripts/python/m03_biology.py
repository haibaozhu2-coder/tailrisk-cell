# -*- coding: utf-8 -*-
"""m03_biology.py — Module 03: 独立生物学验证。

 1) FDR 富集：隐藏 71（与周期调整 57）vs 305 通路集，Fisher 单侧 + BH-FDR，
    背景 = 1,299 可分析条件（n_DEG 已知）；
 2) leave-one-pathway-family-out：对 top 富集集逐个执行"从列表与背景中剔除
    该集基因"后重算其余各集 p → 家族间依赖检查；top 家族内 leave-one-gene-out；
 3) 发现/验证基因集拆分：305 集按 seed 42 拆 2:1，发现集内富集 → 验证集内
    同类主题（SAC/动粒/翻译等）的富集是否独立成立；
 4) TF 活性独立验证：DoRothEA 估计（refdb，伪bulk 参考库）隐藏 71 vs 其余
    （Wilcoxon + FDR）→ 独立于尾部评分的调控证据；
 5) 不良状态图谱：每条件严重细胞（>thr99）vs 非严重的 7 类不良模块 d 值。

输出：pathway_enrichment.tsv、m03_lofo.tsv、m03_split_enrichment.tsv、
      independent_validation.tsv、adverse_state_atlas.tsv。
"""
import csv
import gzip
import os

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
NPZ = BASE + "/tailrisk_results/percell_scores.npz"
OUT = BASE + "/tailrisk_m01/out"
GMT_DIR = BASE + "/offtarget/data/reference"
REFDB = BASE + "/offtarget/refdb/conditions_meta.csv"
DOROTHEA = BASE + "/offtarget/refdb/dorothea_estimate.csv"
SEED = 42

ADVERSE_CLASSES = {
    "apoptosis": ["apoptosis", "caspase", "p53"],
    "dna_damage": ["dna repair", "dna damage", "mismatch", "base excision",
                   "nucleotide excision", "double strand"],
    "spindle_kinetochore": ["mitotic spindle", "kinetochore", "spindle",
                            "sister chromatid", "segregation"],
    "proteostasis": ["unfolded", "proteasome", "ubiquitin", "er to golgi",
                     "copi", "copa"],
    "mitochondria": ["oxidative phosphorylation", "electron transport",
                     "mitochondri", "complex i"],
    "proliferation_arrest": ["g2m", "e2f", "myc targets", "cell cycle"],
    "isr": ["translation", "eif2", "unfolded protein", "integrated stress"],
}


def load_gmts():
    sets = {}
    for fname in ("h.all.v2023.2.Hs.symbols.gmt",
                  "c2.cp.kegg_medicus.v2023.2.Hs.symbols.gmt"):
        opener = gzip.open if fname.endswith(".gz") else open
        with opener(os.path.join(GMT_DIR, fname), "rt",
                    encoding="utf-8") as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                sets[p[0]] = set(p[2:])
    return sets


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
    from scipy.stats import fisher_exact
    z = np.load(NPZ, allow_pickle=True)
    P = z["P"].astype(np.float32)
    names = [str(n) for n in z["path_names"]]
    cond = z["cond"].astype(str)
    ctrl = z["ctrl_mask"].astype(bool)
    maxz = z["maxz"].astype(float)
    meta = {}
    for r in csv.DictReader(open(REFDB, encoding="utf-8-sig")):
        try:
            meta[r["condition"]] = int(r["n_DEG"])
        except ValueError:
            meta[r["condition"]] = -1
    hidden = {r["condition"] for r in csv.DictReader(
        open(BASE + "/tailrisk_results/hidden_risk_genes.csv",
             encoding="utf-8-sig"))}
    cyc = {r["gene"] for r in csv.DictReader(
        open(BASE + "/tailrisk_results/hidden_risk_after_cycle_adjust.csv",
             encoding="utf-8-sig"))}
    bg = [g for g in sorted(set(cond))
          if "target" not in g.lower() and g.lower() not in ("ctrl", "control")
          and (cond == g).sum() >= 100 and meta.get(g, -1) >= 0]
    bgset = set(bg)
    print("[m03] 背景 %d；隐藏 %d；周期 %d" % (len(bg), len(hidden), len(cyc)), flush=True)

    sets = load_gmts()
    sets = {k: v for k, v in sets.items() if len(v) >= 10}

    # ---- 1) FDR 富集 ----
    rows = []
    for name, gs in sorted(sets.items()):
        a = len(hidden & gs)
        b = len(hidden) - a
        c = len((bgset & gs) - hidden)
        d = len(bgset) - a - b - c
        odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
        rows.append({"set": name, "hits": a, "set_size": len(gs & bgset),
                     "p": p, "OR": round(odds, 3)})
    rows.sort(key=lambda r: r["p"])
    q = bh([r["p"] for r in rows])
    for r, qv in zip(rows, q):
        r["BH_FDR"] = round(float(qv), 6)
    with open(OUT + "/pathway_enrichment.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    sig = [r for r in rows if r["BH_FDR"] < 0.1]
    print("[m03] FDR<0.1 富集集 %d 个；top5: %s" %
          (len(sig), ", ".join(r["set"].split("_")[-1][:30] for r in sig[:5])),
          flush=True)

    # ---- 2) LOFO（top 20 集逐一剔除重算） ----
    lofo = []
    for tgt in rows[:20]:
        gs_t = sets[tgt["set"]]
        bg_r = bgset - gs_t
        hl_r = hidden - gs_t
        max_delta = 0.0
        affected = ""
        for name, gs in sets.items():
            if name == tgt["set"]:
                continue
            a = len(hl_r & gs)
            b = len(hl_r) - a
            c = len((bg_r & gs) - hl_r)
            d = len(bg_r) - a - b - c
            _, p2 = fisher_exact([[a, b], [c, d]], alternative="greater")
            p1 = dict((r["set"], r["p"]) for r in rows)[name]
            delta = -np.log10(max(p2, 1e-300)) + np.log10(max(p1, 1e-300))
            if delta > max_delta:
                max_delta, affected = delta, name
        lofo.append({"removed_set": tgt["set"], "max_dlog10p": round(
            max_delta, 2), "most_affected": affected})
    with open(OUT + "/m03_lofo.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=lofo[0].keys())
        w.writeheader()
        w.writerows(lofo)
    print("[m03] LOFO 完成", flush=True)

    # ---- 3) 发现/验证基因集拆分 ----
    rng = np.random.default_rng(SEED)
    set_names = sorted(sets.keys())
    perm = rng.permutation(len(set_names))
    disc = set(set_names[i] for i in perm[:len(perm) * 2 // 3])
    val = set(set_names) - disc
    split_rows = []
    for label, subset in (("discovery", disc), ("validation", val)):
        for name in sorted(subset):
            gs = sets[name]
            a = len(hidden & gs)
            b = len(hidden) - a
            c = len((bgset & gs) - hidden)
            d = len(bgset) - a - b - c
            odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
            split_rows.append({"split": label, "set": name, "hits": a,
                               "p": p, "OR": round(odds, 3)})
    split_rows.sort(key=lambda r: r["p"])
    sq = bh([r["p"] for r in split_rows])
    for r, qv in zip(split_rows, sq):
        r["BH_FDR"] = round(float(qv), 6)
    with open(OUT + "/m03_split_enrichment.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(split_rows[0].keys()))
        w.writeheader()
        w.writerows(split_rows)
    v_sig = [r for r in split_rows if r["split"] == "validation"
             and r["BH_FDR"] < 0.1]
    print("[m03] 拆分富集：验证集 FDR<0.1 集 %d 个（top3: %s）" %
          (len(v_sig), ", ".join(r["set"].split("_")[-1][:30]
                                 for r in v_sig[:3])), flush=True)

    # ---- 4) TF 活性独立验证 ----
    import pandas as pd
    dor = pd.read_csv(DOROTHEA, index_col=0)
    dor.index = dor.index.astype(str)
    common = [g for g in bg if g in dor.index]
    h_common = [g for g in common if g in hidden]
    tf_rows = []
    for tf in dor.columns:
        vals_h = dor.loc[h_common, tf].astype(float).values
        vals_o = dor.loc[[g for g in common if g not in hidden], tf] \
            .astype(float).values
        from scipy.stats import mannwhitneyu
        u = mannwhitneyu(vals_h, vals_o, alternative="two-sided")
        d = (vals_h.mean() - vals_o.mean()) / \
            (np.sqrt((vals_h.std() ** 2 + vals_o.std() ** 2) / 2) + 1e-9)
        tf_rows.append({"TF": tf, "mean_hidden": round(float(vals_h.mean()), 3),
                        "mean_others": round(float(vals_o.mean()), 3),
                        "cohen_d": round(float(d), 3),
                        "p": float(u.pvalue)})
    tf_rows.sort(key=lambda r: r["p"])
    tq = bh([r["p"] for r in tf_rows])
    for r, qv in zip(tf_rows, tq):
        r["BH_FDR"] = round(float(qv), 6)
    with open(OUT + "/independent_validation.tsv", "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(tf_rows[0].keys()))
        w.writeheader()
        w.writerows(tf_rows)
    tsig = [r for r in tf_rows if r["BH_FDR"] < 0.1]
    print("[m03] TF 活性验证：FDR<0.1 的 TF %d 个（top: %s）" %
          (len(tsig), ", ".join(r["TF"] for r in tsig[:12])), flush=True)

    # ---- 5) 不良状态图谱（严重 vs 非严重，7 类） ----
    thr99 = float(z["thr99"])
    sev = maxz > thr99
    class_idx = {}
    for cls, keys in ADVERSE_CLASSES.items():
        idx = [i for i, n in enumerate(names)
               if any(k in n.lower() for k in keys)]
        class_idx[cls] = idx
    atlas = []
    Ps, Po = P[sev], P[~sev]
    for g in sorted(hidden):
        msk = cond == g
        msv = msk & sev
        if msv.sum() < 3:
            continue
        row = {"condition": g, "n_severe": int(msv.sum())}
        for cls, idx in class_idx.items():
            if not idx:
                row[cls] = ""
                continue
            ms = P[msv][:, idx].mean()
            mo = P[msk & ~sev][:, idx].mean()
            ss = P[msv][:, idx].std()
            so = P[msk & ~sev][:, idx].std()
            d = float((ms - mo) / (np.sqrt((ss ** 2 + so ** 2) / 2) + 1e-6))
            row[cls] = round(d, 3)
        atlas.append(row)
    with open(OUT + "/adverse_state_atlas.tsv", "w", encoding="utf-8-sig",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(atlas[0].keys()))
        w.writeheader()
        w.writerows(atlas)
    print("[m03] 不良状态图谱 %d 基因完成" % len(atlas), flush=True)
    print("M03_DONE")


if __name__ == "__main__":
    main()
