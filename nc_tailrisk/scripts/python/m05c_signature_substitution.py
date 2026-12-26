# -*- coding: utf-8 -*-
"""m05c_signature_substitution.py — Module 05 实验 5.4：实测→预测签名替换。

固定检索库与 kNN 参数（k=5 余弦、LOO）、固定标签（rate95），仅替换特征来源：
  A 独立实测 LFC 签名（refdb signatures.npz，top-500 空间）；
  B 虚拟细胞预测 LFC（GEARS 旧项目正式训练 middle 预测，3 种子取均值）；
  C 平凡基线预测 LFC（训练基因实测签名的全局均值向量——"无信息预测"）。
宇宙 = GEARS middle 预测基因 ∩ 1,296 标签基因（预计 ~100，如实力效如实报告）。
输出：signature_substitution.tsv（特征来源 × Spearman/RMSE/AUROC）。
"""
import csv
import json
import os

import numpy as np

BASE = "/root/autodl-tmp/_incoming"
OUT = BASE + "/tailrisk_m01/out"
SIGN = BASE + "/offtarget/refdb/signatures.npz"
GRES = "/root/autodl-tmp/results"
TAIL = BASE + "/tailrisk_results/tail_table.csv"
SEED = 42


def spearman(a, b):
    return np.corrcoef(np.argsort(np.argsort(a)).astype(float),
                       np.argsort(np.argsort(b)).astype(float))[0, 1]


def main():
    rng = np.random.default_rng(SEED)
    rows = [r for r in csv.DictReader(open(TAIL, encoding="utf-8-sig"))
            if r["n_DEG"] not in ("", "-1", "-1.0") and int(r["n_DEG"]) >= 0]
    genes_all = [r["condition"] for r in rows]
    rates_all = np.array([float(r["rate95"]) for r in rows])
    rate = dict(zip(genes_all, rates_all))

    sig = np.load(SIGN, allow_pickle=True)
    scond = [str(c) for c in sig["conditions"]]
    sgenes = [str(g) for g in sig["genes"]]
    LFC = np.asarray(sig["LFC"], dtype=float)
    top = np.argsort(-np.abs(LFC).mean(axis=0))[:500]
    F = LFC[:, top].copy()
    F = F / (np.linalg.norm(F, axis=1, keepdims=True) + 1e-9)
    cond2f = {c: F[i] for i, c in enumerate(scond)}
    print("[m05c] 参考库签名 %d 条件" % len(scond), flush=True)

    # ---- GEARS middle 预测 ----
    preds_by_seed = {}
    universe = None
    for s in ("seed11", "seed202", "seed3003"):
        p = GRES + "/k562/" + s
        mg = json.load(open(p + "/middle_genes.json", encoding="utf-8"))
        gl = json.load(open(p + "/model_gene_list.json", encoding="utf-8"))
        order = [str(g) for g in mg["predicted_order"]]
        if isinstance(gl, dict):
            gl = gl.get("genes", gl.get("gene_list", list(gl.values())[0]))
        gl = [str(g) for g in gl]
        pred = np.load(p + "/pred_lfc_middle.npy")
        print("[m05c] %s: pred %s，middle 基因 %d，模型基因 %d" %
              (s, str(pred.shape), len(order), len(gl)), flush=True)
        if pred.shape[0] == len(order):
            d = {g: pred[i] for i, g in enumerate(order)}
        elif pred.shape[1] == len(order):
            d = {g: pred[:, i] for i, g in enumerate(order)}
        else:
            print("[m05c] %s 形状不匹配，跳过" % s, flush=True)
            continue
        preds_by_seed[s] = (d, gl)
        universe = sorted(d.keys()) if universe is None else universe
    # 三种子共有基因
    common = [g for g in universe
              if all(g in d for d, _ in preds_by_seed.values())]
    print("[m05c] 三种子共有 middle 基因 %d" % len(common), flush=True)
    # 与标签宇宙交集
    lab_genes = [g for g in common if g in rate and g in cond2f]
    print("[m05c] 标签交集 %d 基因" % len(lab_genes), flush=True)
    if len(lab_genes) < 20:
        print("[m05c] 样本不足（<20），如实标注不可判定", flush=True)
        with open(OUT + "/signature_substitution.tsv", "w",
                  encoding="utf-8-sig") as f:
            f.write("note\nunderpowered_n=%d\n" % len(lab_genes))
        print("M05C_DONE")
        return

    # GEARS 平均预测（3 种子）
    gears_f = {}
    for g in lab_genes:
        arr = np.array([preds_by_seed[s][0][g] for s in preds_by_seed])
        gears_f[g] = arr.mean(axis=0)
    model_genes = sorted(set.intersection(
        *[set(gl) for _, gl in preds_by_seed.values()]))
    model_genes = [g for g in model_genes if g in sgenes]
    gi = {g: i for i, g in enumerate(sgenes)}
    midx = [gi[g] for g in model_genes]
    top_m = [i for i in top if sgenes[i] in model_genes][:500]
    # 在模型基因空间内取 top500（尽量与实测口径一致）
    if len(top_m) < 100:
        top_m = midx[:500]
    print("[m05c] GEARS 模型空间与参考库交集 %d；top500 特征 %d" %
          (len(model_genes), len(top_m)), flush=True)

    # 平凡基线：训练签名全局均值（无信息预测）
    gmean = F.mean(axis=0)

    feats = {"A_measured_LFC": [], "B_gears_predLFC": [], "C_trivial_mean": []}
    for g in lab_genes:
        feats["A_measured_LFC"].append(cond2f[g])
        fv = gears_f[g]
        fv = np.array([fv[model_genes.index(sgenes[i])] for i in top_m])
        feats["B_gears_predLFC"].append(fv)
        feats["C_trivial_mean"].append(gmean)
    y = np.array([rate[g] for g in lab_genes])
    h = (y >= 0.10).astype(int)
    n = len(lab_genes)

    from sklearn.metrics import roc_auc_score
    rows = []
    for name, Fs in feats.items():
        Fs = np.array(Fs, dtype=float)
        Fs = Fs / (np.linalg.norm(Fs, axis=1, keepdims=True) + 1e-9)
        preds = np.zeros(n)
        for i in range(n):
            sim = Fs @ Fs[i]
            nn = np.argsort(-sim)[1:6]  # LOO
            preds[i] = y[nn].mean()
        rho = spearman(preds, y)
        rmse = float(np.sqrt(np.mean((preds - y) ** 2)))
        auc = float(roc_auc_score(h, preds)) if h.sum() > 0 else float("nan")
        rows.append({"feature_source": name, "n": n,
                     "Spearman": round(rho, 3), "RMSE": round(rmse, 4),
                     "AUROC": round(auc, 3)})
    with open(OUT + "/signature_substitution.tsv", "w",
              encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    print("[m05c] 完成", flush=True)
    print("M05C_DONE")


if __name__ == "__main__":
    main()
