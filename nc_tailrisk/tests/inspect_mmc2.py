# -*- coding: utf-8 -*-
"""inspect_mmc2.py — 查看 Replogle 2022 附表结构与 gwps 生长表型可用性。"""
import pandas as pd

xl = pd.ExcelFile("/root/autodl-tmp/_incoming/replogle2022_mmc2.xlsx")
print("sheets:", xl.sheet_names[:14])
for sn in xl.sheet_names[:6]:
    try:
        df = xl.parse(sn, nrows=3)
        print("---", sn, "| shape(first3):", list(df.columns)[:12])
        print(df.head(2).to_string()[:500])
    except Exception as e:
        print(sn, "ERR", e)
