# -*- coding: utf-8 -*-
"""s69b_adamson_scp.py — Adamson 2016 SCP31 验证（独立实验室第二家，基因名完整版）。

数据：D:\\虚拟细胞\\尾部风险项目\\data\\external\\adamson2016_scp\\SCP31\\
  expression/k562_both_filt.txt（基因×细胞，SCP 过滤表达）
  metadata/k562_metadata.txt（NAME/pool/perturbation：sgGENE_# / INTERGENIC# 对照）
验证两层（与 s70 Papalexi 同口径）：
 1) 现象复现：对照 guide 校准阈值 + 逐扰动尾部占比；
 2) 签名迁移：Adamson 严重细胞通路 d 向量 vs K562 严重签名相关（跨实验室检验）。
流式：逐基因行扫描，内存峰值 <1GB。
"""
import csv
import gzip
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
EXT = r"D:\虚拟细胞\尾部风险项目\data\external\adamson2016_scp\SCP31"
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
                if parts[0] not in sets:
                    sets[parts[0]] = set(parts[2:])
    return sets


def main():
    # ---- 元数据 ----
    meta = {}
    with open(os.path.join(EXT, "metadata", "k562_metadata.txt"),
              encoding="utf-8") as f:
        rd = csv.DictReader((l for i, l in enumerate(f) if i != 1),
                            delimiter="\t")
        for r in rd:
            meta[r["NAME"]] = r["perturbation"]
    print("[s69b] 元数据细胞数:", len(meta))

    # ---- 表达矩阵头（基因×细胞） ----
    f = open(os.path.join(EXT, "expression", "k562_both_filt.txt"),
             encoding="utf-8")
    header = f.readline().rstrip("\n").split("\t")
    cells = header[1:]
    n_cells = len(cells)
    print("[s69b] 表达矩阵: %d 细胞" % n_cells)

    def gene_of(p):
        if not p or p.startswith("INTERGENIC") or p.startswith("NEG"):
            return "CTRL_GUIDE"
        return re.sub(r"_\d+$", "", p.replace("sg", ""))

    cond = np.array([gene_of(meta.get(c, "")) for c in cells])
    is_ctrl = cond == "CTRL_GUIDE"
    print("[s69b] 对照 guide 细胞 %d；靶向基因 %d" %
          (int(is_ctrl.sum()), len(set(cond) - {"CTRL_GUIDE"})))

    sets = load_gmts()
    gene_pos = {}
    mean = {}
    var = {}
    n_ctrl = int(is_ctrl.sum())
    row_idx = 0
    print("[s69b] 第一遍：对照统计...")
    for line in f:
        parts = line.rstrip("\n").split("\t")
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
            print("[s69b]   基因 %d" % row_idx)
    f.close()
    print("[s69b] 基因总数 %d" % row_idx)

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
    print("[s69b] 通路集 %d" % n_path)

    g2p = {}
    for p, name in enumerate(names):
        for g in sets[name]:
            if g in gene_pos:
                g2p.setdefault(g, []).append(
                    (p, 1.0 / np.sqrt(len([x for x in sets[name]
                                           if x in gene_pos]))))

    P = np.zeros((n_cells, n_path), dtype=np.float32)
    f = open(os.path.join(EXT, "expression", "k562_both_filt.txt"),
             encoding="utf-8")
    f.readline()
    row_idx = 0
    print("[s69b] 第二遍：通路评分...")
    for line in f:
        parts = line.rstrip("\n").split("\t")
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
            print("[s69b]   基因 %d" % row_idx)
    f.close()
    maxz = np.abs(P).max(axis=1)
    thr95, thr99 = np.percentile(maxz[is_ctrl], [95, 99])
    ctrl_rate = float((maxz[is_ctrl] > thr95).mean())
    print("[s69b] 阈值 95/99 = %.3f/%.3f；对照率 %.4f" %
          (thr95, thr99, ctrl_rate))

    rows = []
    for g in sorted(set(cond)):
        m = cond == g
        n = int(m.sum())
        if g == "CTRL_GUIDE" or n < 50:
            continue
        rows.append((g, n, float((maxz[m] > thr95).mean())))
    rows.sort(key=lambda x: -x[2])
    print("[s69b] 可分析扰动 %d；top10:" % len(rows))
    for g, n, r in rows[:10]:
        print("   %-14s n=%d 尾部=%.1f%%" % (g, n, 100 * r))
    with open(os.path.join(RES, "adamson_tail_table.csv"), "w",
              encoding="utf-8-sig", newline="") as fw:
        w = csv.writer(fw)
        w.writerow(["gene", "n_cells", "rate95"])
        for g, n, r in rows:
            w.writerow([g, n, round(r, 4)])

    # ---- 签名迁移 ----
    sev = maxz > thr99
    Ps, Po = P[sev], P[~sev]
    d_a = (Ps.mean(axis=0) - Po.mean(axis=0)) / \
        (np.sqrt(Ps.std(axis=0) ** 2 + Po.std(axis=0) ** 2) / 2 + 1e-6)
    k562 = list(csv.DictReader(open(os.path.join(RES, "severe_signature.csv"),
                                    encoding="utf-8-sig")))
    kd = {r["pathway"]: float(r["cohen_d"]) for r in k562}
    common_paths = [n for n in names if n in kd]
    va = np.array([d_a[names.index(n)] for n in common_paths])
    vk = np.array([kd[n] for n in common_paths])
    rho = np.corrcoef(va, vk)[0, 1]
    print("[s69b] 签名迁移：Adamson vs K562（%d 通路）Pearson r=%.3f" %
          (len(common_paths), rho))
    order = np.argsort(-np.abs(d_a))
    print("[s69b] Adamson 严重签名 top8:")
    for i in order[:8]:
        print("   %-52s d=%+.2f（K562=%s）" %
              (names[i], d_a[i],
               "%.2f" % kd[names[i]] if names[i] in kd else "无"))
    np.savez(os.path.join(RES, "adamson_severe_d.npz"),
             path_names=np.array(names), d_adamson=d_a)
    print("[s69b] 完成")


if __name__ == "__main__":
    main()
