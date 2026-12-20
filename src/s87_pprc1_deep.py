# -*- coding: utf-8 -*-
"""s87_pprc1_deep.py — PPRC1 旗舰案例深度分析（核心四项）。

数据全在本地：
  results/percell_scores.npz（310,385×230 逐细胞通路 z、cond、thr95、umi）
  data/scperturb_gene_ReplogleWeissman2022_K562_essential.h5ad（backed，读 PPRC1 122 行）
四项：
  ① 细胞周期状态：PPRC1 严重 vs 非严重细胞的 G2M/E2F 模块分与分层构成；
  ② 凋亡/DDR/染色体分离评分：四个损伤组（凋亡、DNA损伤修复、有丝分裂/动粒/
     染色体分离、翻译关闭）的 severe-vs-non-severe 组内差异（Cohen's d + MW p）；
  ③ 严重 vs 普通转录组：230 模块 d 谱 + 基因级火山（log1p(CP10K) ranksum+BH）
     + GSEA（基因秩 KS 富集，Hallmark+KEGG）；
  ④（独立验证另脚本 s88）gwps PPRC1 损伤程序比对。
输出：results/pprc1_*.csv + figures/fig1c_pprc1_deep.png
"""
import gzip
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import mannwhitneyu

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")
DATA = os.path.join(ROOT, "data",
                    "scperturb_gene_ReplogleWeissman2022_K562_essential.h5ad")
GMT_DIR = r"D:\虚拟细胞\offtarget\data\reference"


def load_gmts():
    sets = {}
    for fname in ("h.all.v2023.2.Hs.symbols.gmt",
                  "c2.cp.kegg_medicus.v2023.2.Hs.symbols.gmt"):
        p = os.path.join(GMT_DIR, fname)
        opener = gzip.open if fname.endswith(".gz") else open
        with opener(p, "rt", encoding="utf-8") as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                sets[parts[0]] = [g for g in parts[2:] if g]
    return sets


def cohen_d(a, b):
    na, nb = len(a), len(b)
    sp = np.sqrt(((na - 1) * a.var(ddof=1) + (nb - 1) * b.var(ddof=1)) /
                 (na + nb - 2))
    return float((a.mean() - b.mean()) / sp) if sp > 0 else 0.0


def group_score(P, names, keys):
    idx = [names.index(k) for k in names if any(t in k for t in keys)]
    return idx, P[:, idx].mean(axis=1) if idx else None


def main():
    d = np.load(os.path.join(RES, "percell_scores.npz"), allow_pickle=True)
    P = d["P"].astype(np.float32)
    names = [str(n) for n in d["path_names"]]
    cond = np.array([str(c) for c in d["cond"]])
    maxz = d["maxz"]
    thr95 = float(d["thr95"])
    umi = d["umi"]

    pr = cond == "PPRC1"
    n_pr = int(pr.sum())
    sev = (maxz > thr95) & pr
    print("[s87] PPRC1 细胞 %d，严重 %d（%.1f%%）" %
          (n_pr, int(sev.sum()), 100.0 * sev[pr].mean()))

    Ps, Pn = P[sev], P[pr & ~sev]
    rows_out = []

    # ---- ① 细胞周期 ----
    g2m_idx, g2m = group_score(P, names, ("G2M_CHECKPOINT", "E2F_TARGETS"))
    e2f_idx = [names.index(k) for k in names if "E2F_TARGETS" in k]
    g2m_i = [names.index(k) for k in names if "G2M_CHECKPOINT" in k]
    for tag, idx in [("G2M_CHECKPOINT", g2m_i), ("E2F_TARGETS", e2f_idx)]:
        if not idx:
            continue
        a = P[sev][:, idx].mean(axis=1)
        b = P[pr & ~sev][:, idx].mean(axis=1)
        _, p = mannwhitneyu(a, b, alternative="two-sided")
        rows_out.append(dict(panel="cycle", feature=tag,
                             severe_median=float(np.median(a)),
                             nonsevere_median=float(np.median(b)),
                             cohen_d=cohen_d(a, b), p=float(p)))
        print("[s87] %s: severe %.2f vs non-severe %.2f (d=%.2f, p=%.3g)" %
              (tag, np.median(a), np.median(b), cohen_d(a, b), p))

    # ---- ② 损伤程序组 ----
    groups = [
        ("apoptosis", ("APOPTOSIS",)),
        ("dna_damage_repair", ("DAMAGE", "REPAIR", "P53")),
        ("mitotic_segregation", ("MITOTIC", "SPINDLE", "KINETOCHORE", "MCC",
                                 "DYNEIN", "SEGREGATION", "G2M", "ANAPHASE",
                                 "CENPE", "NDC80")),
        ("translation", ("TRANSLATION", "EIF2", "EIF4", "RIBOSOME")),
    ]
    for tag, keys in groups:
        idx, _ = group_score(P, names, keys)
        if not idx:
            continue
        a = P[sev][:, idx].mean(axis=1)
        b = P[pr & ~sev][:, idx].mean(axis=1)
        _, p = mannwhitneyu(a, b, alternative="two-sided")
        rows_out.append(dict(panel="damage", feature=tag,
                             severe_median=float(np.median(a)),
                             nonsevere_median=float(np.median(b)),
                             cohen_d=cohen_d(a, b), p=float(p)))
        print("[s87] %-22s severe %.3f vs non-severe %.3f (d=%+.2f, p=%.3g)" %
              (tag, np.median(a), np.median(b), cohen_d(a, b), p))

    # ---- ③ 230 模块 d 谱 ----
    dmod = []
    for j, nm in enumerate(names):
        dmod.append((nm, cohen_d(Ps[:, j], Pn[:, j])))
    dmod.sort(key=lambda x: -x[1])
    with open(os.path.join(RES, "pprc1_module_d.csv"), "w",
              newline="", encoding="utf-8-sig") as f:
        f.write("module,cohen_d\n")
        for nm, dv in dmod:
            f.write("%s,%.4f\n" % (nm, dv))
    print("[s87] 模块 d 谱前 5 上调: %s" %
          [m for m, _ in dmod[:5]])
    print("[s87] 模块 d 谱前 5 下调: %s" %
          [m for m, _ in dmod[-5:]])

    # ---- ③b 基因级（backed 读 PPRC1 122 行） ----
    import anndata as ad
    A = ad.read_h5ad(DATA, backed="r")
    gidx = np.flatnonzero(pr)
    Xpr = np.asarray(A.X[gidx], dtype=np.float32)
    umi_pr = umi[gidx]
    Xn = np.log1p(Xpr / umi_pr[:, None] * 1e4)
    genes = [str(g) for g in A.var_names]
    sev_m = sev[pr]
    from scipy.stats import rankdata
    gene_rows = []
    for j, g in enumerate(genes):
        a = Xn[sev_m, j]
        b = Xn[~sev_m, j]
        if a.std() + b.std() < 1e-6:
            continue
        _, p = mannwhitneyu(a, b, alternative="two-sided")
        gene_rows.append((g, cohen_d(a, b), p,
                          float(np.median(a)), float(np.median(b))))
    gene_rows.sort(key=lambda x: -x[1])
    # BH 校正
    ps = np.array([r[2] for r in gene_rows])
    order = np.argsort(ps)
    bh = np.empty_like(ps)
    m = len(ps)
    bh[order] = np.minimum.accumulate(ps[order] * m / np.arange(1, m + 1))[::-1]
    with open(os.path.join(RES, "pprc1_severe_vs_norm_genes.csv"), "w",
              newline="", encoding="utf-8-sig") as f:
        f.write("gene,cohen_d,p,padj,severe_med,non_med\n")
        for (g, dv, p, a, b), padj in zip(gene_rows, bh):
            f.write("%s,%.4f,%.4g,%.4g,%.3f,%.3f\n" %
                    (g, dv, p, padj, a, b))
    top_up = [g for g, dv, p, a, b in gene_rows[:15]]
    top_dn = [g for g, dv, p, a, b in gene_rows[-15:]]
    print("[s87] 基因级上调 top15: %s" % top_up)
    print("[s87] 基因级下调 top15: %s" % top_dn)

    # ---- ③c GSEA（基因秩 KS 富集） ----
    ranks = {g: i for i, (g, dv, p, a, b) in enumerate(gene_rows)}
    sets = load_gmts()
    universe = set(genes)
    gsea = []
    N = len(gene_rows)
    for nm, gs in sets.items():
        hit = sorted(ranks[g] for g in gs if g in ranks)
        if len(hit) < 10:
            continue
        hit_set = set(hit)
        es, cur, mx = 0.0, 0.0, 0.0
        for i in range(N):
            cur += (1.0 if i in hit_set else
                    -len(hit) / (N - len(hit)))
            if abs(cur) > abs(mx):
                mx = cur
        gsea.append((abs(mx), nm, len(hit), mx))
    gsea.sort(reverse=True)
    with open(os.path.join(RES, "pprc1_gsea.csv"), "w",
              newline="", encoding="utf-8-sig") as f:
        f.write("set,abs_ES,ES,n_genes\n")
        for es_abs, nm, nh, es in gsea[:40]:
            f.write("%s,%.4f,%.4f,%d\n" % (nm, es_abs, es, nh))
    print("[s87] GSEA top10: %s" % [nm for _, nm, _, _ in gsea[:10]])

    # ---- 图 ----
    fig, axes = plt.subplots(2, 2, figsize=(11, 5.6))
    # a 周期
    ax = axes[0, 0]
    for i, (tag, idx) in enumerate([("G2M", g2m_i), ("E2F", e2f_idx)]):
        if not idx:
            continue
        data = [P[sev][:, idx].mean(axis=1), P[pr & ~sev][:, idx].mean(axis=1)]
        bp = ax.boxplot(data, positions=[i * 2, i * 2 + 1], widths=0.7,
                        patch_artist=True)
        bp["boxes"][0].set_facecolor("#C0392B")
        bp["boxes"][1].set_facecolor("#BDC3C7")
    ax.set_xticks([0.5, 2.5])
    ax.set_xticklabels(["G2M", "E2F"])
    ax.set_title("a  Cell-cycle modules: PPRC1 severe vs non-severe",
                 fontsize=9)
    # b 损伤组
    ax = axes[0, 1]
    lab = ["apoptosis", "DDR", "mitotic/segreg.", "translation"]
    vals, cols = [], []
    for tag, keys in groups:
        idx, _ = group_score(P, names, keys)
        if not idx:
            continue
        a = P[sev][:, idx].mean(axis=1)
        b = P[pr & ~sev][:, idx].mean(axis=1)
        _, p = mannwhitneyu(a, b, alternative="two-sided")
        ax.scatter(len(vals) * 2, np.median(a), s=60, color="#C0392B",
                   zorder=3)
        ax.scatter(len(vals) * 2 + 1, np.median(b), s=60, color="#BDC3C7",
                   zorder=3)
        ax.plot([len(vals) * 2, len(vals) * 2 + 1], [np.median(a), np.median(b)],
                color="gray", lw=0.8)
        ax.annotate("p=%.2g" % p, (len(vals) * 2 + 0.5,
                                   max(np.median(a), np.median(b)) + 0.1),
                    fontsize=6, ha="center")
        vals.append(tag)
    ax.set_xticks([2 * i + 0.5 for i in range(len(vals))])
    ax.set_xticklabels(["apoptosis", "DDR/p53", "mitotic", "translation"],
                       fontsize=8)
    ax.axhline(0, color="gray", lw=0.5)
    ax.set_title("b  Damage-program module z (red=severe)", fontsize=9)
    # c 火山
    ax = axes[1, 0]
    dv = np.array([r[1] for r in gene_rows])
    pv = np.array([r[2] for r in gene_rows])
    ax.scatter(dv, -np.log10(pv), s=6, color="#95A5A6", alpha=0.6)
    sig = np.array([r[2] < 0.01 for r in gene_rows]) | (bh < 0.05)
    ax.scatter(dv[sig], -np.log10(pv[sig]), s=8, color="#C0392B")
    ax.set_xlabel("Cohen's d (severe vs non-severe)")
    ax.set_ylabel("-log10 p")
    ax.set_title("c  Gene-level differential (PPRC1-internal)", fontsize=9)
    # d GSEA（名称截断前缀，避免与 c 面板重叠）
    def short_set(nm):
        for pfx in ("KEGG_MEDICUS_REFERENCE_", "KEGG_MEDICUS_VARIANT_",
                    "KEGG_MEDICUS_PATHOGEN_", "HALLMARK_"):
            if nm.startswith(pfx):
                nm = nm[len(pfx):]
                break
        return nm.replace("_", " ").lower()[:38]

    ax = axes[1, 1]
    top = gsea[:10]
    ax.barh([short_set(t[1]) for t in top][::-1], [t[0] for t in top][::-1],
            color="#4C72B0")
    ax.set_xlabel("|ES|")
    ax.set_title("d  GSEA top sets (ranked by severe effect)", fontsize=9)
    ax.tick_params(labelsize=6.5)
    fig.subplots_adjust(wspace=0.45, hspace=0.42)
    fig.tight_layout()
    out = os.path.join(FIG, "fig1c_pprc1_deep.png")
    fig.savefig(out, dpi=300)
    print("[s87] ->", out)
    plt.close(fig)

    with open(os.path.join(RES, "pprc1_deep_summary.csv"), "w",
              newline="", encoding="utf-8-sig") as f:
        import csv
        w = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()))
        w.writeheader()
        w.writerows(rows_out)


if __name__ == "__main__":
    main()
