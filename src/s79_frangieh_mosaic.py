# -*- coding: utf-8 -*-
"""s79_frangieh_mosaic.py — Frangieh 2021 Cas9 镶嵌分析（外部验证路线③，杀手锏）。

数据：D:\\虚拟细胞\\尾部风险项目\\Perturb-CITE-Seq\\（用户从 SCP1064 下载）
  RNA_expression.csv.gz（基因×细胞，已 log 归一化，3.5GB）
  RNA_metadata.csv（逐细胞 sgRNA 分配：GENE_# = 靶向；NO_SITE_#/ONE_NON-GENE_SITE_# = 无位点对照）

设计（预注册于 00_项目设计 §三 扩展）：
  1) 对照 guide 细胞（NO_SITE/ONE_NON-GENE_SITE，同条件内）校准逐基因 z；
  2) 逐细胞严重评分（230 通路，与主管线同口径；流式两遍：均值/sd → 通路分）；
  3) 镶嵌检验：靶向 guide 阳性细胞的严重分布 vs 对照 guide 细胞——尾部是否归因于切割本身；
  4) 基因级：Cas9 编辑细胞的尾部占比 vs K562 CRISPRi 尾部图谱对应基因（跨体系验证）。
内存：逐基因行流式，峰值 ~1GB。
"""
import csv
import gzip
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")
DATA = r"D:\虚拟细胞\尾部风险项目\Perturb-CITE-Seq"
GMT_DIR = r"D:\虚拟细胞\offtarget\data\reference"
EXPR = os.path.join(DATA, "RNA_expression.csv.gz")
META = os.path.join(DATA, "RNA_metadata.csv")


def load_gmts():
    sets = {}
    for fname in ("h.all.v2023.2.Hs.symbols.gmt",
                  "c2.cp.kegg_medicus.v2023.2.Hs.symbols.gmt"):
        p = os.path.join(GMT_DIR, fname)
        opener = gzip.open if fname.endswith(".gz") else open
        with opener(p, "rt", encoding="utf-8") as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if parts[0] not in sets:
                    sets[parts[0]] = set(parts[2:])
    return sets


def main():
    os.makedirs(RES, exist_ok=True)
    # ---- 元数据与分组 ----
    m = {}
    with open(META, encoding="utf-8") as f:
        rd = csv.DictReader((l for i, l in enumerate(f) if i != 1))
        for r in rd:
            m[r["NAME"]] = (r["condition"], r["sgRNA"] if r["sgRNA"] else "")
    f = gzip.open(EXPR, "rt")
    header = f.readline().strip().split(",")
    cells = header[1:]
    n_cells = len(cells)
    cond = np.array([m.get(c, ("?", ""))[0] for c in cells])
    sgr = np.array([m.get(c, ("?", ""))[1] for c in cells])
    def gene_of(s):
        if not s:
            return ""
        if s.startswith(("NO_SITE", "ONE_NON-GENE_SITE")):
            return "CTRL_GUIDE"
        return re.sub(r"_\d+$", "", s)
    gcol = np.array([gene_of(s) for s in sgr])
    is_ctrl = gcol == "CTRL_GUIDE"
    print("[s79] 细胞 %d；对照 guide 细胞 %d；靶向基因 %d" %
          (n_cells, int(is_ctrl.sum()),
           len(set(gcol) - {"", "CTRL_GUIDE"})), flush=True)

    sets = load_gmts()
    gene_rows = {}   # 通路集合的基因需求（先收集行名索引）
    # ---- 第一遍：读取全部基因行名 + 对照均值/方差 ----
    print("[s79] 第一遍：基因行 + 对照统计...", flush=True)
    gene_pos = {}
    mean = {}
    var = {}
    n_ctrl = int(is_ctrl.sum())
    row_idx = 0
    for line in f:
        parts = line.rstrip("\n").split(",")
        g = parts[0]
        if not g:
            continue
        gene_pos[g] = row_idx
        vals = np.fromiter((float(x) if x else 0.0 for x in parts[1:]),
                           dtype=np.float64, count=n_cells)
        vc = vals[is_ctrl]
        mean[g] = vc.mean()
        var[g] = vc.var()
        row_idx += 1
        if row_idx % 5000 == 0:
            print("[s79] 第一遍 %d 基因" % row_idx, flush=True)
    f.close()
    print("[s79] 基因总数 %d" % row_idx, flush=True)

    # 通路集合 → 基因索引（只保留矩阵里有的基因）
    names = []
    rows_i, cols_j, vals_w = [], [], []
    for name, gset in sorted(sets.items()):
        idx = [g for g in gset if g in gene_pos]
        if len(idx) < 10:
            continue
        w = 1.0 / np.sqrt(len(idx))
        rows_i.extend([gene_pos[g] for g in idx])
        cols_j.extend([len(names)] * len(idx))
        vals_w.extend([w] * len(idx))
        names.append(name)
    n_path = len(names)
    print("[s79] 可用通路集 %d" % n_path, flush=True)

    # ---- 第二遍：逐基因 z 累积通路分 ----
    P = np.zeros((n_cells, n_path), dtype=np.float32)
    acc = np.zeros((n_path,), dtype=np.float32)  # 临时
    f = gzip.open(EXPR, "rt")
    f.readline()
    row_idx = 0
    # 基因→通路映射
    g2p = {}
    for p, name in enumerate(names):
        for g in sets[name]:
            if g in gene_pos:
                g2p.setdefault(g, []).append((p, 1.0 / np.sqrt(len(
                    [x for x in sets[name] if x in gene_pos]))))
    for line in f:
        parts = line.rstrip("\n").split(",")
        g = parts[0]
        if not g or g not in g2p:
            row_idx += 1
            continue
        vals = np.fromiter((float(x) if x else 0.0 for x in parts[1:]),
                           dtype=np.float32, count=n_cells)
        sd = np.sqrt(max(var[g], 0.0))
        if sd < 1e-8:
            sd = 1.0
        z = (vals - mean[g]) / sd
        for p, w in g2p[g]:
            P[:, p] += z * w
        row_idx += 1
        if row_idx % 5000 == 0:
            print("[s79] 第二遍 %d 基因" % row_idx, flush=True)
    f.close()
    maxz = np.abs(P).max(axis=1)
    np.savez_compressed(os.path.join(RES, "frangieh_percell.npz"),
                        cells=np.array(cells), cond=cond, gcol=gcol,
                        maxz=maxz, path_names=np.array(names))
    print("[s79] 逐细胞评分完成", flush=True)

    # ---- 镶嵌检验 ----
    thr95 = np.percentile(maxz[is_ctrl], 95)
    ctrl_rate = float((maxz[is_ctrl] > thr95).mean())
    print("[s79] 对照 guide 阈值95=%.3f 对照率 %.4f" % (thr95, ctrl_rate),
          flush=True)
    rows = []
    for g in sorted(set(gcol) - {"", "CTRL_GUIDE"}):
        for cname in ("Control", "IFNγ", "Co-culture"):
            sel = (gcol == g) & (cond == cname)
            n = int(sel.sum())
            if n < 50:
                continue
            rate = float((maxz[sel] > thr95).mean())
            ctrl_sel = is_ctrl & (cond == cname)
            rate_c = float((maxz[ctrl_sel] > thr95).mean())
            rows.append({"gene": g, "condition": cname, "n_cells": n,
                         "edited_rate95": round(rate, 4),
                         "ctrl_rate95": round(rate_c, 4),
                         "ratio": round(rate / max(rate_c, 1e-6), 2)})
    rows.sort(key=lambda x: -x["ratio"])
    with open(os.path.join(RES, "frangieh_mosaic.csv"), "w",
              encoding="utf-8-sig", newline="") as fw:
        w = csv.DictWriter(fw, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("[s79] 镶嵌表 %d 行；top10:" % len(rows), flush=True)
    for r in rows[:10]:
        print("   %-12s %-11s n=%d 编辑尾部=%.1f%% 对照=%.1f%% 比值=%.2f" %
              (r["gene"], r["condition"], r["n_cells"],
               100 * r["edited_rate95"], 100 * r["ctrl_rate95"],
               r["ratio"]), flush=True)
    # 汇总（基因级，全部条件合并）
    agg = {}
    for r in rows:
        a = agg.setdefault(r["gene"], {"n": 0, "w": 0.0, "wc": 0.0})
        a["n"] += r["n_cells"]
        a["w"] += r["edited_rate95"] * r["n_cells"]
        a["wc"] += r["ctrl_rate95"] * r["n_cells"]
    print("[s79] 基因级（合并条件）:", flush=True)
    for g, a in sorted(agg.items(), key=lambda x: -x[1]["w"] / max(x[1]["n"], 1)):
        print("   %-12s n=%d 编辑尾部=%.1f%% 对照=%.1f%%" %
              (g, a["n"], 100 * a["w"] / a["n"], 100 * a["wc"] / a["n"]),
              flush=True)
    print("[s79] 完成", flush=True)


if __name__ == "__main__":
    main()
