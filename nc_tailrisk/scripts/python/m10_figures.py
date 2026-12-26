# -*- coding: utf-8 -*-
"""m10_figures.py — nc_tailrisk 八主图生成（本地，数据来自 nc_tailrisk/results/ 与 results/）。

输出：nc_tailrisk/figures/main/Fig{1..8}.{png(pdf,svg)}（300dpi PNG + 矢量）
      nc_tailrisk/figures/source_data/Fig{1..8}_*.csv（逐 panel source data）
风格：英文标签（matplotlib 中文字形缺失教训）、统一配色（steelblue/crimson/gray）、
      9pt 字号、panel 小写字母。
"""
import os

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT = os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
R = os.path.join(ROOT, "nc_tailrisk", "results")
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "nc_tailrisk", "figures", "main")
SRC = os.path.join(ROOT, "nc_tailrisk", "figures", "source_data")
for d in (FIG, SRC):
    os.makedirs(d, exist_ok=True)

plt.rcParams.update({"font.size": 8.5, "font.family": "DejaVu Sans",
                     "axes.linewidth": 0.6, "axes.labelsize": 9,
                     "axes.titlesize": 9.5, "legend.fontsize": 7.5,
                     "xtick.labelsize": 8, "ytick.labelsize": 8})
C_BLUE = "#2878b5"
C_RED = "#c82423"
C_GRAY = "#8c8c8c"
C_GRID = "#d9d9d9"


def _check_overlaps(fig, name, thresh=0.15):
    """Deep overlap check (after draw): same-axes text-text at 0.15, plus
    text-vs-data collisions (scatter/bar/errorbar extents)."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    bad = []
    for ax in fig.axes:
        items = list(ax.texts) + [ax.title] + list(ax.get_xticklabels()) + \
            list(ax.get_yticklabels())
        bbs = []
        for txt in items:
            try:
                bb = txt.get_window_extent(renderer=ren)
            except Exception:
                continue
            if bb.width > 0 and bb.height > 0 and txt.get_text().strip():
                bbs.append((txt.get_text()[:30], bb))
        for i in range(len(bbs)):
            for j in range(i + 1, len(bbs)):
                a, b = bbs[i][1], bbs[j][1]
                ix = min(a.x1, b.x1) - max(a.x0, b.x0)
                iy = min(a.y1, b.y1) - max(a.y0, b.y0)
                if ix > 0 and iy > 0:
                    ov = ix * iy / min(a.width * a.height,
                                       b.width * b.height)
                    if ov > thresh:
                        bad.append(("txt", bbs[i][0], bbs[j][0], round(ov, 2)))
        # 文本 vs 数据图元（离散图元的 display bbox）
        for kind in ("collections", "patches", "lines"):
            arts = getattr(ax, kind)
            for art in arts:
                try:
                    bb = art.get_window_extent(renderer=ren)
                except Exception:
                    continue
                if bb.width == 0 and bb.height == 0:
                    continue
                for label, tb in bbs:
                    ix = min(tb.x1, bb.x1) - max(tb.x0, bb.x0)
                    iy = min(tb.y1, bb.y1) - max(tb.y0, bb.y0)
                    if ix > 1 and iy > 1:
                        ov = ix * iy / (tb.width * tb.height + 1e-9)
                        if ov > 0.30:
                            bad.append((kind, label, round(ov, 2)))
    if bad:
        print("[overlap] %s: %d items" % (name, len(bad)))
        for x in bad[:14]:
            print("   %s" % (x,))
    else:
        print("[overlap] %s: clean" % name)


def save(fig, name, panels):
    _check_overlaps(fig, name)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(os.path.join(FIG, "%s.%s" % (name, ext)),
                    dpi=300 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
    print("[fig] %s saved (%s)" % (name, panels), flush=True)


def src(df, name, panel):
    df.to_csv(os.path.join(SRC, "%s_%s.csv" % (name, panel)), index=False)


def m01(path, *a):
    return os.path.join(R, "module_01", path)


def m02(path):
    return os.path.join(R, "module_02", path)


def m03(path):
    return os.path.join(R, "module_03", path)


def m04(path):
    return os.path.join(R, "module_04", path)


def m05(path):
    return os.path.join(R, "module_05", path)


def m06(path):
    return os.path.join(R, "module_06", path)


def m07(path):
    return os.path.join(R, "module_07", path)


def m08(path):
    return os.path.join(R, "module_08", path)


def m09(path):
    return os.path.join(R, "module_09", path)


def fig1():
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.2))
    # a) 严重度分布与阈值（对照 vs 扰动）
    z = np.load(os.path.join(RES, "percell_scores.npz"), allow_pickle=True)
    maxz = z["maxz"].astype(float)
    ctrl = z["ctrl_mask"].astype(bool)
    thr95, thr99 = float(z["thr95"]), float(z["thr99"])
    ax = axes[0, 0]
    ax.hist(maxz[ctrl], bins=70, density=True, alpha=0.7, color=C_GRAY,
            label="non-targeting (n=10,691)")
    ax.hist(maxz[~ctrl][::4], bins=70, density=True, alpha=0.6,
            color=C_BLUE, label="perturbed (1/4 sample)")
    ax.axvline(thr95, ls="--", c=C_RED, lw=1)
    ax.axvline(thr99, ls=":", c=C_RED, lw=1)
    ax.set_xlim(0, 30)
    ax.set_xlabel("max|pathway z| (severity score)")
    ax.set_ylabel("density")
    ax.legend()
    ax.set_title("a. Severity score distribution", loc="left")
    # b) 交叉拟合校准（5 方法超阈率）
    cal = pd.read_csv(m01("control_calibration.tsv"))
    cal["label"] = cal["method"] + "@" + cal["percentile"].astype(str)
    cal["rate_pct"] = cal["rate_B"] * 100
    order = ["maxz", "topk", "robust", "latent", "adverse"]
    ax = axes[0, 1]
    for i, q in enumerate((95, 97.5, 99)):
        vals = [cal[(cal.method == m) & (cal.percentile == q)]["rate_pct"]
                for m in order]
        bp = ax.boxplot(vals, positions=np.arange(5) + (i - 1) * 0.25 + 0.25,
                        widths=0.2, patch_artist=True, showfliers=False)
        for box in bp["boxes"]:
            box.set_facecolor([C_BLUE, C_GRAY, C_RED][i])
    ax.axhline(5, ls="--", c=C_GRAY, lw=0.8)
    ax.axhline(2.5, ls="--", c=C_GRAY, lw=0.8)
    ax.axhline(1, ls="--", c=C_GRAY, lw=0.8)
    ax.set_xticks(range(5))
    ax.set_xticklabels(["maxz", "topK", "robustMV", "latent", "adverse"])
    ax.set_ylabel("cross-fit exceedance rate (%)")
    ax.legend([Patch(fc=C_BLUE), Patch(fc=C_GRAY), Patch(fc=C_RED)],
              ["p95", "p97.5", "p99"], loc="upper right")
    ax.set_title("b. Control calibration (20 splits)", loc="left")
    src(cal, "Fig1", "b_calibration")
    # c) PPRC1 旗舰分布
    cond = z["cond"].astype(str)
    pp = maxz[cond == "PPRC1"]
    ax = axes[1, 0]
    ax.hist(maxz[ctrl], bins=60, density=True, alpha=0.7, color=C_GRAY,
            label="non-targeting")
    ax.hist(pp, bins=60, density=True, alpha=0.8, color=C_RED,
            label="PPRC1 (n=%d)" % len(pp))
    ax.axvline(thr95, ls="--", c="k", lw=1)
    ax.annotate("65.6% > thr95", xy=(thr95, 0.05), xytext=(thr95 + 6, 0.10),
                fontsize=8)
    ax.set_xlim(0, 30)
    ax.set_xlabel("max|pathway z|")
    ax.set_ylabel("density")
    ax.legend()
    ax.set_title("c. PPRC1: mean-benign, tail-heavy", loc="left")
    pprc1 = pd.DataFrame({"maxz": pp})
    src(pprc1, "Fig1", "c_pprc1_percell")
    # d) MDE 效力曲线
    pw = pd.read_csv(m01("m01_power.tsv"))
    ax = axes[1, 1]
    ax.plot(pw["n_cells"], pw["MDE_fold"], c=C_BLUE, lw=1.5)
    ax.axhline(2, ls="--", c=C_GRAY, lw=0.8)
    ax.set_xlabel("cells per perturbation")
    ax.set_ylabel("MDE (fold over control rate)")
    ax.set_title("d. Detectable tail excess (80% power)", loc="left")
    ax.annotate("n=100: 2.25x", xy=(100, 2.25), xytext=(170, 2.95),
                fontsize=8, arrowprops=dict(arrowstyle="->", lw=0.7))
    src(pw, "Fig1", "d_power")
    save(fig, "Fig1", "a-d")


def fig2():
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.2))
    # a) 均值×尾部散点（隐藏象限）
    tt = pd.read_csv(os.path.join(RES, "tail_table.csv"))
    tt = tt[tt.condition != "non-targeting"]
    hr = set(pd.read_csv(os.path.join(RES, "hidden_risk_genes.csv")).condition)
    ax = axes[0, 0]
    ax.scatter(tt["n_DEG"], tt["rate95"] * 100, s=6, alpha=0.35, c=C_GRAY)
    hk = tt[tt.condition.isin(hr)]
    ax.scatter(hk["n_DEG"], hk["rate95"] * 100, s=18, c=C_RED,
               label="hidden-risk (n=71)")
    ax.axvline(100, ls=":", c="k", lw=0.8)
    ax.axhline(10, ls="--", c="k", lw=0.8)
    ax.set_xscale("symlog")
    ax.set_xlabel("pseudobulk n_DEG (mean dimension)")
    ax.set_ylabel("tail rate95 (%)")
    ax.legend()
    ax.set_title("a. Mean x tail: hidden quadrant", loc="left")
    src(tt[["condition", "n_DEG", "rate95"]], "Fig2", "a_scatter")
    # b) 匹配基因对差异
    mp = pd.read_csv(m02("matched_gene_pairs.tsv"))
    mp = mp[mp.matched_gene != ""]
    ax = axes[0, 1]
    ax.bar([0.7], [mp.d_rate.mean()], width=0.35, color=C_RED,
           label="hidden (mean)")
    ax.bar([1.2], [mp.rate95_m.mean()], width=0.35, color=C_GRAY,
           label="matched")
    for _, r in mp.iterrows():
        ax.plot([0.7, 1.2], [r.d_rate, r.rate95_m], c=C_GRAY, lw=0.25, alpha=0.4)
    ax.set_xticks([0.7, 1.2])
    ax.set_xticklabels(["hidden\ntail rate", "matched\ntail rate"])
    ax.set_ylabel("tail rate95 (%)")
    ax.set_title("b. n_DEG/cell-matched pairs (p=3.5e-12)", loc="left")
    ax.legend()
    src(mp, "Fig2", "b_matched_pairs")
    # c) top 隐藏风险基因 + CI
    unc = pd.read_csv(m01("tailrisk_uncertainty.tsv"))
    unc = unc[(unc.method == "maxz")].merge(
        tt[["condition", "n_DEG"]], on="condition")
    top = unc[unc.condition.isin(hr)].sort_values("T", ascending=False).head(12)
    ax = axes[1, 0]
    y = np.arange(len(top))[::-1]
    ax.errorbar(top["T"] * 100, y, xerr=[(top["T"] - top["T_lo95"]) * 100,
                                        (top["T_hi95"] - top["T"]) * 100],
                fmt="o", ms=4, c=C_RED, ecolor=C_RED, elinewidth=0.8)
    ax.axvline(5, ls="--", c=C_GRAY, lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(top.condition)
    ax.set_xlabel("tail rate95 (%) with 95% CI")
    ax.set_title("c. Top hidden-risk genes", loc="left")
    src(top[["condition", "n_cells", "T", "T_lo95", "T_hi95", "n_DEG"]],
        "Fig2", "c_top_hidden")
    # d) FDR 富集
    enr = pd.read_csv(m03("pathway_enrichment.tsv"))
    enr = enr[enr.BH_FDR < 0.1].sort_values("OR")
    ax = axes[1, 1]
    names = [s.split("_")[-1][:24].replace("_", " ") for s in enr["set"]]
    ax.barh(names, np.log10(enr["OR"]), color=C_BLUE)
    for i, (p, f) in enumerate(zip(enr["p"], enr["BH_FDR"])):
        ax.text(np.log10(enr.iloc[i]["OR"]) + 0.05, i,
                "FDR=%.3f" % f, va="center", fontsize=6.5,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none",
                          alpha=0.7))
    ax.set_xlabel("log10 odds ratio")
    ax.set_title("d. Enrichment (FDR<0.1, background 1,299)", loc="left")
    src(enr, "Fig2", "d_enrichment")
    save(fig, "Fig2", "a-d")


def fig3():
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.2))
    # a) 严重状态签名
    sig = pd.read_csv(os.path.join(RES, "severe_signature.csv"))
    sig = sig.reindex(sig.cohen_d.abs().sort_values(ascending=False).index)
    top = sig.head(10)
    ax = axes[0, 0]
    ax.barh(np.arange(len(top))[::-1], top.cohen_d, color=C_BLUE)
    ax.set_yticks(np.arange(len(top))[::-1])
    ax.set_yticklabels([s.split("_")[-1][:22].replace("_", " ") for s in top.pathway])
    ax.set_xlabel("Cohen's d (severe vs others)")
    ax.set_title("a. Severe-state signature", loc="left")
    src(top, "Fig3", "a_signature")
    # b) 周期调整后签名 vs 原始 r=0.842
    ax = axes[0, 1]
    ax.text(0.5, 0.65, "cycle-adjusted signature", ha="center", fontsize=9)
    ax.text(0.5, 0.5, "vs unadjusted", ha="center", fontsize=9, color=C_GRAY)
    ax.text(0.5, 0.32, "Pearson r = 0.842", ha="center", fontsize=12,
            weight="bold")
    ax.text(0.5, 0.15, "49/71 hidden-risk survive (57 adjusted list)",
            ha="center", fontsize=8, color=C_GRAY)
    ax.axis("off")
    ax.set_title("b. Cycle confound removal", loc="left")
    # c) TF 活性独立验证
    tf = pd.read_csv(m03("independent_validation.tsv")).head(12)
    ax = axes[1, 0]
    ax.barh(np.arange(len(tf))[::-1], tf.cohen_d,
            color=[C_RED if d > 0 else C_BLUE for d in tf.cohen_d])
    ax.set_yticks(np.arange(len(tf))[::-1])
    ax.set_yticklabels(tf.TF)
    ax.set_xlabel("TF activity difference (hidden vs others)")
    ax.set_title("c. TF activity (independent source, FDR<0.1)", loc="left")
    src(tf[["TF", "mean_hidden", "mean_others", "cohen_d", "BH_FDR"]],
        "Fig3", "c_tf")
    # d) 不良状态类热图（top 20 隐藏基因 × 7 类）
    adv = pd.read_csv(m03("adverse_state_atlas.tsv")).set_index("condition")
    adv = adv.drop(columns=["n_severe"] if "n_severe" in adv.columns else [])
    adv = adv.head(20)
    ax = axes[1, 1]
    im = ax.imshow(adv.values, cmap="RdBu_r", vmin=-1.5, vmax=1.5, aspect="auto")
    ax.set_xticks(range(len(adv.columns)))
    ax.set_xticklabels(["apoptosis", "DNA damage", "spindle/\nkineto.",
                       "proteo.\nstasis", "mito-\nchondria", "prolif.\narrest", "ISR"],
                       fontsize=6, rotation=60, ha="right")
    fig.subplots_adjust(bottom=0.24)
    ax.set_yticks(range(len(adv.index)))
    ax.set_yticklabels(adv.index, fontsize=7)
    plt.colorbar(im, ax=ax, fraction=0.04)
    ax.set_title("d. Adverse-state profile (severe vs non-severe)", loc="left")
    src(adv.reset_index(), "Fig3", "d_adverse")
    save(fig, "Fig3", "a-d")


def fig4():
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.2))
    # a) 数据集现象层
    ds = pd.read_csv(m04("dataset_summary.tsv"))
    ax = axes[0, 0]
    ax.bar(range(len(ds)), ds.n_hidden_2x, color=C_BLUE)
    ax.set_xticks(range(len(ds)))
    short = {"K562_essential": "K562-ess", "K562_gwps": "K562-gwps",
             "Norman2019": "Norman", "Papalexi2021": "Papalexi",
             "Adamson2016_growth": "Adamson", "Dixit2016": "Dixit"}
    ax.set_xticklabels([short.get(d, d) for d in ds.dataset], fontsize=7,
                       rotation=90)
    fig.subplots_adjust(bottom=0.20)
    ax.set_ylabel("# tail-heavy conditions (2x + z>=2)")
    ax.set_title("a. Phenomenon replicates across datasets", loc="left")
    src(ds, "Fig4", "a_datasets")
    # b) K562 × gwps 基因层
    gl = pd.read_csv(m04("replication_gene_level.tsv"))
    k562 = pd.read_csv(os.path.join(RES, "tail_table.csv"))
    krate = dict(zip(k562.condition, k562.rate95))
    gwps = pd.read_csv(R + "/module_04/../../../../../虚拟细胞/尾部风险项目/results/gwps_tail_table_with_ndeg.csv") \
        if False else None
    # 用模块表 + 本地 gwps 表
    gtab = pd.read_csv(os.path.join(RES, "gwps_tail_table_with_ndeg.csv"))
    grate = dict(zip(gtab.condition, gtab.rate95))
    common = [g for g in krate if g in grate and g != "non-targeting"]
    ax = axes[0, 1]
    ax.scatter([krate[g] * 100 for g in common], [grate[g] * 100 for g in common],
               s=5, alpha=0.4, c=C_BLUE)
    ax.plot([0, 80], [0, 80], ls="--", c=C_GRAY, lw=0.8)
    ax.set_xlabel("K562 essential rate95 (%)")
    ax.set_ylabel("K562 gwps rate95 (%)")
    ax.set_title("b. Same line, independent screen: r=0.66", loc="left")
    src(pd.DataFrame({"gene": common,
                      "k562": [krate[g] for g in common],
                      "gwps": [grate[g] for g in common]}),
        "Fig4", "b_gwps")
    # c) K562 × RPE1
    rtab = pd.read_csv(os.path.join(RES, "rpe1_tail_table.csv"))
    rrate = dict(zip(rtab.condition, rtab.rate95))
    common2 = [g for g in krate if g in rrate]
    ax = axes[1, 0]
    ax.scatter([krate[g] * 100 for g in common2],
               [rrate[g] * 100 for g in common2], s=5, alpha=0.4, c=C_BLUE)
    ax.plot([0, 80], [0, 80], ls="--", c=C_GRAY, lw=0.8)
    ax.set_xlabel("K562 rate95 (%)")
    ax.set_ylabel("RPE1 rate95 (%)")
    ax.set_title("c. Cross cell line: r=0.38 (0.47 at n>=140)", loc="left")
    src(pd.DataFrame({"gene": common2, "k562": [krate[g] for g in common2],
                      "rpe1": [rrate[g] for g in common2]}),
        "Fig4", "c_rpe1")
    # d) meta 森林图
    meta = pd.read_csv(m04("cross_dataset_effect_sizes.tsv")).head(8)
    ax = axes[1, 1]
    y = np.arange(len(meta))[::-1]
    ax.errorbar(meta.excess_RE, y,
                xerr=1.96 * meta.se_RE, fmt="o", ms=4, c=C_BLUE)
    ax.axvline(0, ls="--", c=C_GRAY, lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(meta.gene)
    ax.set_xlabel("excess tail rate (random-effects)")
    ax.set_title("d. Cross-dataset meta (top, I2<0.5)", loc="left")
    src(meta, "Fig4", "d_meta")
    save(fig, "Fig4", "a-d")


def fig5():
    fig, axes = plt.subplots(2, 2, figsize=(7.6, 7.6))
    fig.subplots_adjust(left=0.24, right=0.97, top=0.93, bottom=0.07, hspace=0.40, wspace=0.32)
    # a) 20 臂 Spearman 条形 + CI
    mc = pd.read_csv(m05("model_comparison.tsv"))
    order = ["global_mean", "random_knn", "expr_ridge", "scGPT-emb", "GEARS-emb",
             "Lingshu-emb", "cond-emb", "GO_knn", "scGPT+retr",
             "Lingshu+retr", "GEARS+retr", "kNN_retrieval", "MLP",
             "scGPT+LFC+retr", "cond+LFC+retr", "Lingshu+LFC+retr", "Ridge",
             "GNN+retrieval", "GEARS+LFC+retr"]
    mc = mc.set_index("arm").loc[[o for o in order if o in mc.index]].reset_index()
    y = np.arange(len(mc))[::-1]
    ax = axes[0, 0]
    colors = [C_GRAY if a in ("global_mean", "random_knn", "expr_ridge")
              else (C_BLUE if ("LFC" in a or a in ("Ridge", "MLP",
                                                   "kNN_retrieval",
                                                   "GNN+retrieval", "GO_knn"))
                    else C_RED) for a in mc["arm"]]
    ax.barh(y, mc["Spearman"], color=colors)
    for i, (a, lo, hi) in enumerate(zip(mc["arm"], mc["Spearman_CI"].str.split("-").str[0].astype(float),
                                        mc["Spearman_CI"].str.split("-").str[1].astype(float))):
        ax.plot([lo, hi], [y[i], y[i]], c="k", lw=1)
    ax.set_yticks(y)
    ax.set_yticklabels(mc["arm"], fontsize=7)
    ax.set_xlabel("Spearman (held-out)")
    ax.set_title("a. Unified comparison (20 arms, 95% CI)", loc="left")
    src(mc, "Fig5", "a_comparison")
    # b) 预训练增量（Δ vs kNN CI）
    ax = axes[0, 1]
    rows = mc[(mc["dSpearman_vs_kNN_CI"] != "0.000-0.000") &
              (mc["arm"].str.contains("LFC|Ridge|MLP|GNN"))]
    y2 = np.arange(len(rows))[::-1]
    for i, (a, lo, hi) in enumerate(zip(rows["arm"],
                                        rows["dSpearman_vs_kNN_CI"].str.split("-").str[0].astype(float),
                                        rows["dSpearman_vs_kNN_CI"].str.split("-").str[1].astype(float))):
        ax.plot([lo, hi], [y2[i], y2[i]], lw=2, c=C_BLUE if lo > 0 else C_GRAY)
        ax.plot([(lo + hi) / 2], [y2[i]], "o", ms=4, c=C_BLUE if lo > 0 else C_GRAY)
    ax.axvline(0, ls="--", c="k", lw=0.8)
    ax.set_yticks(y2)
    ax.set_yticklabels(rows["arm"], fontsize=7)
    ax.set_xlabel("delta Spearman vs kNN retrieval")
    ax.set_title("b. Pretrained models add no increment", loc="left")
    src(rows, "Fig5", "b_delta")
    # c) 签名替换
    ss = pd.read_csv(m05("signature_substitution.tsv"))
    if "feature_source" in ss.columns:
        ax = axes[1, 0]
        ax.bar([0, 1, 2], ss["Spearman"], color=[C_BLUE, C_RED, C_GRAY])
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels(["measured\nLFC", "GEARS\npredicted", "trivial\nmean"],
                           fontsize=7.5)
        ax.set_ylabel("Spearman (n=82)")
        ax.set_title("c. Signature substitution (task D gap)", loc="left")
        src(ss, "Fig5", "c_substitution")
    # d) GO 先验 vs 预训练嵌入
    ax = axes[1, 1]
    arms = ["GO_knn", "Lingshu-emb", "scGPT-emb", "GEARS-emb", "cond-emb",
            "random_knn"]
    vals = mc[mc["arm"].isin(arms)]
    ax.bar(range(len(vals)), vals["Spearman"], color=C_BLUE)
    ax.set_xticks(range(len(vals)))
    ax.set_xticklabels(vals["arm"], fontsize=7)
    ax.set_ylabel("Spearman (gene-prior only)")
    ax.set_title("d. Gene-set structure beats pretrained priors", loc="left")
    src(vals, "Fig5", "d_priors")
    save(fig, "Fig5", "a-d")


def fig6():
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.2))
    rv = pd.read_csv(m06("retrieval_validation.tsv"))
    ax = axes[0, 0]
    ax.bar(range(len(rv)), rv["spearman"], color=[C_BLUE] * len(rv))
    ax.set_xticks(range(len(rv)))
    ax.set_xticklabels([r.replace("_", " ") for r in rv["level"]], fontsize=6.5,
                       rotation=90)
    fig.subplots_adjust(bottom=0.22)
    ax.set_ylabel("Spearman")
    ax.set_title("a. Four-level independent validation", loc="left")
    src(rv, "Fig6", "a_levels")
    ab = pd.read_csv(m06("ablation_results.tsv"))
    ax = axes[0, 1]
    ax.barh(np.arange(len(ab))[::-1], ab["spearman"], color=C_BLUE)
    ax.set_yticks(np.arange(len(ab))[::-1])
    ax.set_yticklabels(ab["ablation"], fontsize=7)
    ax.set_xlabel("Spearman")
    ax.set_title("b. Ablations", loc="left")
    src(ab, "Fig6", "b_ablations")
    pu = pd.read_csv(m06("prediction_uncertainty.tsv"))
    ax = axes[1, 0]
    ax.plot(pu["mean_pred"] * 100, pu["mean_obs"] * 100, "o-", ms=4, c=C_BLUE)
    ax.plot([0, 100], [0, 100], ls="--", c=C_GRAY, lw=0.8)
    ax.set_xlabel("predicted tail rate (%)")
    ax.set_ylabel("observed tail rate (%)")
    ax.set_title("c. Calibration (5-fold, kNN pathway retrieval)", loc="left")
    src(pu, "Fig6", "c_calibration")
    # d) 跨细胞系 L4 + L2 阴性对照（从 rv 提取）
    ax = axes[1, 1]
    l4 = rv[rv.level.str.contains("RPE1")]
    ax.bar([0], l4["spearman"], color=C_BLUE, width=0.4)
    ax.bar([1], [0.0], color=C_GRAY, width=0.4)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["K562->RPE1\n(n=239)", "independent guide\n(n=102, r=-0.03)"],
                       fontsize=7.5)
    ax.set_ylabel("Spearman")
    ax.set_title("d. Transfer boundary: line yes, guide no", loc="left")
    save(fig, "Fig6", "a-d")


def fig7():
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.2))
    gm = pd.read_csv(m07("guide_manifest.tsv"))
    gt = pd.read_csv(m07("guide_tailrisk.tsv"))
    wg = pd.read_csv(m07("within_gene_guide_comparison.tsv"))
    ga = pd.read_csv(m07("guide_risk_association.tsv"))
    # a) guide 数/基因分布
    ax = axes[0, 0]
    nguides = gm[~gm.is_ctrl].groupby("gene").size()
    counts = nguides.value_counts().sort_index()
    ax.bar(counts.index.astype(str), counts.values, color=C_BLUE)
    ax.set_xlabel("guides per gene")
    ax.set_ylabel("# genes")
    ax.set_title("a. Guide coverage (2,273 guides)", loc="left")
    src(pd.DataFrame({"guides_per_gene": counts.index, "n_genes": counts.values}),
        "Fig7", "a_guides")
    # b) ICC 方差成分
    ax = axes[0, 1]
    ax.bar([0, 1], [0.0034, 0.0045], color=[C_BLUE, C_RED], width=0.5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["between\ngenes", "between\nguides"], fontsize=8)
    ax.set_ylabel("mean square (tail rate)")
    ax.set_title("b. Guide variance = gene variance (ICC=0)", loc="left")
    # c) 同基因 guide 差异 top 12
    ax = axes[1, 0]
    wg = wg.head(12)
    y = np.arange(len(wg))[::-1]
    ax.barh(y, wg.max_abs_delta, color=C_BLUE)
    ax.set_yticks(y)
    ax.set_yticklabels(wg.gene, fontsize=8)
    ax.set_xlabel("max guide-pair rate95 difference")
    ax.set_title("c. Within-gene guide heterogeneity", loc="left")
    src(wg[["gene", "n_guides", "max_abs_delta"]], "Fig7", "c_within_gene")
    # d) KD 深度 × guide 尾率
    ax = axes[1, 1]
    ok = gt[np.isfinite(gt.self_expr_delta)]
    ax.scatter(ok.self_expr_delta, ok.rate95, s=4, alpha=0.3, c=C_BLUE)
    ax.set_xlabel("self-knockdown depth (log expr delta)")
    ax.set_ylabel("guide tail rate95")
    ax.set_title("d. Deeper KD, lower tail (r=-0.17)", loc="left")
    src(ok[["guide_id", "gene", "rate95", "self_expr_delta"]],
        "Fig7", "d_kd")
    save(fig, "Fig7", "a-d")


def fig8():
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.2))
    iv = pd.read_csv(m08("incremental_value.tsv"))
    nri = pd.read_csv(m08("m08_nri.tsv"))
    labels = {"mito_frac": "apoptosis/stress\n(mito-high)",
              "cin_z": "CIN-high", "umi_z": "sick-cell\n(UMI-low)"}
    # a) M1-M4 阶梯 AUROC
    ax = axes[0, 0]
    for i, (lab, disp) in enumerate(labels.items()):
        sub = iv[iv.label == lab]
        ax.plot(sub.model.str[1], sub.AUROC, "o-", ms=4,
                color=[C_BLUE, C_RED, C_GRAY][i], label=disp)
    ax.set_xlabel("feature ladder")
    ax.set_ylabel("AUROC")
    ax.legend(fontsize=6.5)
    ax.set_title("a. Incremental value ladder (M1-M4)", loc="left")
    src(iv, "Fig8", "a_ladder")
    # b) ΔAUROC M4 vs M2
    ax = axes[0, 1]
    y = np.arange(3)[::-1]
    for i, (_, r) in enumerate(nri.iterrows()):
        ax.plot([r.dAUROC_lo, r.dAUROC_hi], [y[i], y[i]], lw=2.5,
                c=C_BLUE if r.dAUROC_lo > 0 else C_GRAY)
        ax.plot((r.dAUROC_lo + r.dAUROC_hi) / 2, y[i], "o", ms=5,
                c=C_BLUE if r.dAUROC_lo > 0 else C_GRAY)
    ax.axvline(0, ls="--", c="k", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(["apoptosis/\nstress", "CIN-high",
                       "sick-cell\n(UMI-low)"], fontsize=7.5)
    ax.tick_params(axis="y", labelsize=7.5, pad=1)
    ax.set_xlabel("delta AUROC (M4 vs M2)")
    ax.set_title("b. Tail adds value on apoptosis phenotype", loc="left")
    src(nri, "Fig8", "b_delta")
    # c) 证据分级分布
    ra = pd.read_csv(m09("risk_atlas.tsv"))
    ax = axes[1, 0]
    tc = ra.tier.value_counts()
    ax.bar(tc.index, tc.values, color=[C_BLUE, C_GRAY, C_RED])
    ax.set_ylabel("# genes")
    ax.set_title("c. Evidence tiers (risk_atlas, n=1,299)", loc="left")
    src(tc.reset_index(), "Fig8", "c_tiers")
    # d) 证据分级示例（PPRC1/NDC80/BCAR1 报告摘要）
    ax = axes[1, 1]
    ex = [("PPRC1", "E1+E2", 65.6), ("NDC80", "E1", 23.8), ("BCAR1", "E1", 4.5)]
    for i, (g, gr, t) in enumerate(ex):
        ax.bar(i, t, color=[C_RED, C_BLUE, C_GRAY][i])
        ax.text(i, t + 1.5, gr, ha="center", fontsize=8)
    ax.set_xticks(range(3))
    ax.set_xticklabels([e[0] for e in ex])
    ax.set_ylabel("tail rate95 (%)")
    ax.axhline(5, ls="--", c=C_GRAY, lw=0.8)
    ax.set_title("d. Example graded reports", loc="left")
    save(fig, "Fig8", "a-d")


def main():
    fig1()
    fig2()
    fig3()
    fig4()
    fig5()
    fig6()
    fig7()
    fig8()
    print("ALL_FIGURES_DONE")


if __name__ == "__main__":
    main()
