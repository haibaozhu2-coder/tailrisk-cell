# -*- coding: utf-8 -*-
"""check_npz_paths.py — 核对 npz 通路清单与 P 形状。"""
import numpy as np
from collections import Counter

z = np.load("/root/autodl-tmp/_incoming/tailrisk_results/percell_scores.npz",
            allow_pickle=True)
pn = [str(n) for n in z["path_names"]]
print("npz path_names count:", len(pn))
print("P shape:", z["P"].shape)
c = Counter(n.split("_")[0] for n in pn)
print("prefix counts:", dict(c))
print("first 3:", pn[:3])
print("last 3:", pn[-3:])
