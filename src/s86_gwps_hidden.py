# -*- coding: utf-8 -*-
"""s86_gwps_hidden.py — gwps 隐藏风险基因识别（与 s62 完全同口径）。

hidden-risk = n_DEG ≤ 100 且 rate95 ≥ 2×对照 且 二项 z ≥ 2。
n_DEG 来自 refdb conditions_meta.csv（与主图谱同一参考库）。
输出：results/gwps_tail_table_with_ndeg.csv（全量双轨）、
     results/gwps_hidden_risk.csv（隐藏风险）、控制台摘要。
"""
import csv
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
META = r"D:\虚拟细胞\offtarget\refdb\conditions_meta.csv"


def main():
    gw = pd.read_csv(os.path.join(RES, "gwps_tail_table.csv"))
    ctrl = gw.loc[gw["condition"] == "non-targeting", "rate95"].iloc[0]
    meta = pd.read_csv(META, encoding="utf-8-sig")
    nd = {r["condition"]: int(r["n_DEG"]) for _, r in meta.iterrows()}
    gw["n_DEG"] = gw["condition"].map(nd)
    gw["has_ndeg"] = gw["n_DEG"].notna()
    print("[s86] gwps 条件 %d，命中 refdb n_DEG %d" %
          (len(gw), int(gw["has_ndeg"].sum())))

    cond = gw[(gw["condition"] != "non-targeting") &
              (gw["n_cells"] >= 100)]
    hidden = []
    for _, r in cond.iterrows():
        if r["n_DEG"] != r["n_DEG"]:  # NaN
            continue
        p_hat = r["rate95"]
        n = r["n_cells"]
        se = np.sqrt(ctrl * (1 - ctrl) / n)
        zstat = (p_hat - ctrl) / se if se > 0 else 0
        if r["n_DEG"] <= 100 and p_hat >= 2 * ctrl and zstat >= 2:
            hidden.append(r)
    hd = pd.DataFrame(hidden).sort_values("tail_strength95", ascending=False)
    print("[s86] hidden-risk（n_DEG≤100, rate95≥2×, z≥2）: %d 个" % len(hd))

    out1 = os.path.join(RES, "gwps_tail_table_with_ndeg.csv")
    gw.to_csv(out1, index=False, encoding="utf-8-sig")
    out2 = os.path.join(RES, "gwps_hidden_risk.csv")
    hd.to_csv(out2, index=False, encoding="utf-8-sig")
    print("[s86] ->", out1, "|", out2)

    # 与主图谱 71 个 hidden-risk 的对照（同一参考库口径，不同筛选）
    hr71 = pd.read_csv(os.path.join(RES, "hidden_risk_genes.csv"))
    overlap = set(hr71["condition"]) & set(hd["condition"])
    print("[s86] 与主图谱 71 hidden-risk 重叠: %d -> %s" %
          (len(overlap), sorted(overlap)[:12]))
    # 主图谱 71 个在 gwps 的 rate95（n>=100 子集）
    sub = gw[gw["condition"].isin(set(hr71["condition"])) & (gw["n_cells"] >= 100)]
    print("[s86] 主图谱 71 个中 gwps 可测 %d 个；rate95>2× 对照者 %d 个" %
          (len(sub), int((sub["rate95"] > 2 * ctrl).sum())))

    # 头部隐藏风险基因
    print(hd[["condition", "n_cells", "rate95", "tail_strength95",
              "n_DEG"]].head(20).to_string(index=False))


if __name__ == "__main__":
    main()
