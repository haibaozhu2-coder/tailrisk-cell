# -*- coding: utf-8 -*-
"""s75_warning_report.py — 尾部风险预警报告（产品入口）。

输入 sgRNA spacer → 全流程：
  ① 全基因组 ≤5 错配扫描（s42，NGG 严格、双链）；
  ② 位点→基因映射（s40 GTF）；
  ③ 均值后果（refdb L1-L4/n_DEG）+ 尾部风险（s74 TailService）；
  ④ 预警报告（markdown + JSON）。

用法：python -X utf8 src/s75_warning_report.py --spacer GGTGAGTGAGTGTGTGCGTG
      [--max-mm 5] [--out-dir product/reports]
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PRODUCT = os.path.join(ROOT, "product")
OFFT = r"D:\虚拟细胞\offtarget"
sys.path.insert(0, OFFT)
from s40_event_gene_mapper import GTFMapper
from s42_offtarget_scan import scan_seq

FA = OFFT + r"\hg38_noalt.fa.gz"
GTF = OFFT + r"\gencode.v47.basic.annotation.gtf.gz"
RC = str.maketrans("ACGT", "TGCA")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spacer", required=True)
    ap.add_argument("--max-mm", type=int, default=5)
    ap.add_argument("--out-dir", default=os.path.join(PRODUCT, "reports"))
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    from s74_tail_service import TailService
    ts = TailService(train=False)
    mapper = GTFMapper(GTF)
    meta = {}
    for r in csv.DictReader(
            open(OFFT + r"\refdb\conditions_meta.csv", encoding="utf-8-sig")):
        try:
            meta[r["condition"]] = int(r["n_DEG"])
        except ValueError:
            pass

    # ① 扫描（双链）
    sp = args.spacer.upper().encode()
    sp_rc = sp.translate(bytes.maketrans(b"ACGT", b"TGCA"))[::-1]
    sites = []
    import gzip
    chrom = None
    buf = bytearray()
    with gzip.open(FA, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if chrom and buf:
                    seq = bytes(buf)
                    for pos, mm in scan_seq(seq, sp, max_mm=args.max_mm,
                                            pam_mode="after"):
                        sites.append((chrom, pos + 1, mm, "+"))
                    for pos, mm in scan_seq(seq, sp_rc, max_mm=args.max_mm,
                                            pam_mode="before"):
                        sites.append((chrom, pos + 1 - 3, mm, "-"))
                chrom = line.strip()[1:].split()[0].replace("chr", "")
                buf = bytearray()
            else:
                buf += line.strip().upper().encode()
    if chrom and buf:
        seq = bytes(buf)
        for pos, mm in scan_seq(seq, sp, max_mm=args.max_mm, pam_mode="after"):
            sites.append((chrom, pos + 1, mm, "+"))
        for pos, mm in scan_seq(seq, sp_rc, max_mm=args.max_mm,
                                pam_mode="before"):
            sites.append((chrom, pos + 1 - 3, mm, "-"))
    sites.sort(key=lambda x: (x[2], x[0]))
    print("[s75] 脱靶位点 %d 个" % len(sites), flush=True)

    # ②③ 映射 + 双维档案
    rows = []
    for chrom, pos1, mm, strand in sites:
        maps = mapper.map_site("chr" + chrom, pos1 + 9)
        genes = [m["gene"] for m in maps if m["gene"] is not None]
        region = maps[0]["region"] if maps else "intergenic"
        if not genes:
            rows.append({"site": "chr%s:%d" % (chrom, pos1), "mm": mm,
                         "strand": strand, "gene": "", "region": region,
                         "n_DEG": "", "grade": "L4",
                         "tail_mode": "unavailable", "tail_rate95": "",
                         "tail_tier": "不可评估", "warning": ""})
            continue
        for g in genes:
            nd = meta.get(g)
            t = ts.query(g)
            warn = ""
            if nd is not None and nd >= 100 and \
                    t["tier"] in ("高",):
                warn = "⚠ 高危：强均值后果 + 重尾部"
            elif t["hidden_risk"]:
                warn = "⚠ 隐藏风险：均值温和但尾部重"
            elif nd is not None and nd >= 100:
                warn = "高危：强均值后果"
            rows.append({"site": "chr%s:%d" % (chrom, pos1), "mm": mm,
                         "strand": strand, "gene": g, "region": region,
                         "n_DEG": nd if nd is not None else "",
                         "grade": "L1" if nd is not None else "L4",
                         "tail_mode": t["mode"],
                         "tail_rate95": t["rate95"] if t["rate95"] is not None
                         else "",
                         "tail_tier": t["tier"], "warning": warn})

    # ④ 报告
    slug = "".join(chr(c) for c in sp if 32 < c < 127)
    md = os.path.join(args.out_dir, "warning_%s.md" % slug)
    js = os.path.join(args.out_dir, "warning_%s.json" % slug)
    with open(js, "w", encoding="utf-8") as f:
        json.dump({"spacer": args.spacer.upper(), "sites": rows}, f,
                  ensure_ascii=False, indent=2)
    with open(md, "w", encoding="utf-8") as f:
        f.write("# sgRNA 脱靶预警报告\n\n")
        f.write("**spacer**: `%s`　**扫描口径**: ≤%d 错配，NGG 严格，双链\n\n"
                % (args.spacer.upper(), args.max_mm))
        f.write("| 位点 | mm | 链 | 基因 | 区域 | 均值后果(n_DEG) | "
                "尾部风险(rate95) | 尾部层级 | 预警 |\n|---|---|---|---|---|---|---|---|---|\n")
        for r in rows:
            rate = ("%.1f%%" % (100 * r["tail_rate95"])) \
                if r["tail_rate95"] != "" else "—"
            f.write("| %s | %d | %s | %s | %s | %s | %s | %s | %s |\n" %
                    (r["site"], r["mm"], r["strand"], r["gene"] or "基因间",
                     r["region"], r["n_DEG"] if r["n_DEG"] != "" else "L4",
                     rate, r["tail_tier"], r["warning"]))
        f.write("\n> 尾部风险口径：rate95 = 逐细胞严重评分超对照 95 分位的细胞占比"
                "（对照自身 5.0%）；高 = ≥10% 或隐藏风险；中 = 5–10%；"
                "低 = ≤5%。实测=K562 L1 查表；knn/gnn=签名检索迁移预测"
                "（留出验证 AUROC 0.904/0.950）。本报告为风险排序与机制线索，"
                "不构成监管级安全结论。\n")
    print("[s75] 报告已生成: %s / %s" % (md, js), flush=True)
    nwarn = sum(1 for r in rows if r["warning"])
    print("[s75] 预警条目 %d/%d" % (nwarn, len(rows)), flush=True)


if __name__ == "__main__":
    main()
