# -*- coding: utf-8 -*-
"""smoke_s71.py — 仅复跑 s71（周期校正），与已发布表精确 diff。"""
import csv
import io
import os
import shutil
from contextlib import redirect_stdout

BASE = "/root/autodl-tmp/_incoming"
SRC = BASE + "/tailrisk_src"
SHIPPED = BASE + "/tailrisk_results"
OUT = BASE + "/smoke_out"
os.makedirs(OUT + "/results", exist_ok=True)
os.makedirs(OUT + "/figures", exist_ok=True)
os.makedirs(OUT + "/tmp_scripts", exist_ok=True)
if not os.path.exists(OUT + "/results/percell_scores.npz"):
    shutil.copyfile(SHIPPED + "/percell_scores.npz",
                    OUT + "/results/percell_scores.npz")

REPL = {
    r"D:\虚拟细胞\offtarget\refdb\conditions_meta.csv":
        BASE + "/offtarget/refdb/conditions_meta.csv",
}
HERE_LINE = "HERE = os.path.dirname(os.path.abspath(__file__))"
HERE_NEW = 'HERE = "%s/tmp_scripts"' % OUT

src = open(os.path.join(SRC, "s71_cellcycle_confound.py"),
           encoding="utf-8").read()
for k, v in REPL.items():
    src = src.replace(k, v)
assert HERE_LINE in src
src = src.replace(HERE_LINE, HERE_NEW)
buf = io.StringIO()
with redirect_stdout(buf):
    exec(compile(src, "s71_cellcycle_confound.py", "exec"),
         {"__name__": "__main__",
          "__file__": os.path.join(SRC, "s71_cellcycle_confound.py")})
print(buf.getvalue(), flush=True)

rel = "hidden_risk_after_cycle_adjust.csv"


def read_rows(p):
    with open(p, encoding="utf-8-sig") as f:
        return [r for r in csv.reader(f)]


a = read_rows(os.path.join(OUT, "results", rel))
b = read_rows(os.path.join(SHIPPED, rel))
if a == b:
    print("[DIFF] %s -> identical (%d rows incl header)" % (rel, len(a)))
else:
    print("[DIFF] %s -> DIFFERS: new=%d shipped=%d" % (rel, len(a), len(b)))
    sa, sb = set(map(tuple, a)), set(map(tuple, b))
    print("  rows only in new:", sorted(sa - sb)[:10])
    print("  rows only in shipped:", sorted(sb - sa)[:10])
    for i in range(min(len(a), len(b))):
        if a[i] != b[i]:
            print("  first positional diff at row %d: %r vs %r" % (i, a[i], b[i]))
            break
print("S71_SMOKE_DONE")
