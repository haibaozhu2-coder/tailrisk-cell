# -*- coding: utf-8 -*-
"""smoke_gate0.py — Gate 0 冒烟复现（GPU vcell env 运行）。

原则：不修改 s62/s63/s64/s71 源码逻辑，仅替换硬编码 Windows 路径与 HERE 定位
（exec 注入），输出写入隔离目录 smoke_out/，再与已发布 tailrisk_results/ 逐行
精确 diff，打印每张表的复现判定。同时输出 K02 裁决所需的 npz 条件计数。
"""
import csv
import io
import os
import shutil
import sys
from contextlib import redirect_stdout

BASE = "/root/autodl-tmp/_incoming"
SRC = BASE + "/tailrisk_src"
SHIPPED = BASE + "/tailrisk_results"
OUT = BASE + "/smoke_out"
os.makedirs(OUT + "/results", exist_ok=True)
os.makedirs(OUT + "/figures", exist_ok=True)
os.makedirs(OUT + "/tmp_scripts", exist_ok=True)
# 链式脚本从 RES 读 percell_scores.npz：复制进隔离目录
if not os.path.exists(OUT + "/results/percell_scores.npz"):
    shutil.copyfile(SHIPPED + "/percell_scores.npz",
                    OUT + "/results/percell_scores.npz")

REPL = {
    r"D:\虚拟细胞\offtarget\refdb\conditions_meta.csv":
        BASE + "/offtarget/refdb/conditions_meta.csv",
    r"D:\虚拟细胞\offtarget\refdb\signatures.npz":
        BASE + "/offtarget/refdb/signatures.npz",
    r"D:\虚拟细胞\offtarget\data\reference":
        BASE + "/offtarget/data/reference",
    r"D:\虚拟细胞\offtarget\category_analysis.csv":
        BASE + "/offtarget/category_analysis.csv",
}

HERE_LINE = "HERE = os.path.dirname(os.path.abspath(__file__))"
HERE_NEW = 'HERE = "%s/tmp_scripts"' % OUT  # ROOT -> OUT -> RES/FIG 隔离


def run_script(name):
    """执行脚本源码（路径替换后），返回捕获的 stdout 日志。"""
    src = open(os.path.join(SRC, name), encoding="utf-8").read()
    for k, v in REPL.items():
        src = src.replace(k, v)
    assert HERE_LINE in src, name + ": HERE line not found"
    src = src.replace(HERE_LINE, HERE_NEW)
    ns = {"__name__": "__main__",
          "__file__": os.path.join(SRC, name)}
    buf = io.StringIO()
    with redirect_stdout(buf):
        exec(compile(src, name, "exec"), ns)
    return buf.getvalue()


def read_rows(path):
    with open(path, encoding="utf-8-sig") as f:
        return [r for r in csv.reader(f)]


def diff_csv(rel):
    """精确 diff：行数 + 逐行逐字段。返回 (identical, 信息)。"""
    a = read_rows(os.path.join(OUT, "results", rel))
    b = read_rows(os.path.join(SHIPPED, rel))
    if a == b:
        return True, "identical (%d rows)" % len(a)
    info = ["row counts: new=%d shipped=%d" % (len(a), len(b))]
    for i in range(max(len(a), len(b))):
        ra = a[i] if i < len(a) else None
        rb = b[i] if i < len(b) else None
        if ra != rb:
            info.append("first diff at row %d:\n  new:     %r\n  shipped: %r"
                        % (i, ra, rb))
            break
    return False, "; ".join(info)


def main():
    import numpy as np
    print("=== Gate 0 smoke: 环境 ===")
    import platform, anndata, scipy, pandas
    print("python %s | anndata %s | numpy %s | scipy %s | pandas %s"
          % (platform.python_version(), anndata.__version__, np.__version__,
             scipy.__version__, pandas.__version__), flush=True)

    print("\n=== K02 裁决：percell_scores.npz 条件计数 ===", flush=True)
    z = np.load(os.path.join(SHIPPED, "percell_scores.npz"), allow_pickle=True)
    cond = z["cond"].astype(str)
    ctrl = z["ctrl_mask"].astype(bool)
    uniq, counts = np.unique(cond, return_counts=True)
    ctrl_like = [x for x in uniq if "target" in x.lower()
                 or x.lower() in ("ctrl", "control")]
    print("npz unique conditions: %d" % len(uniq))
    print("ctrl-like labels: %s" % ctrl_like)
    ge100_all = [(x, int(n)) for x, n in zip(uniq, counts) if int(n) >= 100]
    ge100_genes = [x for x, n in ge100_all
                   if not ("target" in x.lower()
                           or x.lower() in ("ctrl", "control"))]
    print("conditions>=100 cells (全部): %d" % len(ge100_all))
    print("conditions>=100 cells (排除对照类): %d" % len(ge100_genes))
    print("ctrl cells: %d" % int(ctrl.sum()))
    print("npz 内含 thr95/thr99: %.3f / %.3f"
          % (float(z["thr95"]), float(z["thr99"])), flush=True)

    chain = [("s64_h2_severe_signature.py",
              ["severe_signature.csv"]),
             ("s62_tail_stageBC.py",
              ["tail_table.csv", "hidden_risk_genes.csv"]),
             ("s63_tail_stageD.py",
              ["tail_atlas.csv", "enrichment_hidden.csv",
               "dose_response.csv", "report_data.json"]),
             ("s71_cellcycle_confound.py",
              ["hidden_risk_after_cycle_adjust.csv"])]
    results = {}
    for name, outs in chain:
        print("\n=== 运行 %s ===" % name, flush=True)
        log = run_script(name)
        print(log, flush=True)
        for rel in outs:
            if os.path.exists(os.path.join(OUT, "results", rel)):
                ok, info = diff_csv(rel)
                results[rel] = ok
                print("[DIFF] %s -> %s" % (rel, info), flush=True)
            else:
                print("[DIFF] %s -> MISSING in new run" % rel, flush=True)
    print("\n=== 汇总 ===")
    for rel, ok in results.items():
        print("%-45s %s" % (rel, "REPRODUCED" if ok else "DIFFERS"))
    print("\nSMOKE_DONE")


if __name__ == "__main__":
    main()
