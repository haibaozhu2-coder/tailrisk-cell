# -*- coding: utf-8 -*-
"""s81_panel_driver.py — 15 条已发表 sgRNA 面板批量预警报告（可断点续跑）。

面板序列全部来自已发表文献（零凭记忆）：
  - Fu 2013 Nat Biotechnol（VEGFA T1/T2/T3、EMX1、FANCF、RNF2）
  - Fu 2014 Nat Biotechnol（tru_ 截短 guide：tru_EMX1/tru_VEGFA_site1/tru_VEGFA_site3）
  - Frangoul 2021 NEJM（BCL11A 增强子，Casgevy）
  - Kleinstiver 2016 / Vakulskas 2018（HEK site 4 ≡ Tsai 2015 HEK293_sgRNA4）
  - Tsai 2015 Nat Biotechnol（HEK293_sgRNA1/2/3，序列取自 Table S4 Targetsite 列）
  - Zuccaro 2020 Cell（EYS 外显子34 等位特异 guide）

已完成的报告（warning_*.json 存在）自动跳过。
"""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
REPORTS = os.path.join(ROOT, "product", "reports")
LOG = os.path.join(ROOT, "results", "s81_panel_progress.log")

PANEL = [
    # (key, spacer, 名称, 文献)
    ("bcl11a",        "CTAACAGTTGCTTTTATCAC", "BCL11A enhancer", "Frangoul 2021 NEJM (Casgevy)"),
    ("vegfa_t1",      "GGGTGGGGGGAGTTTGCTCC", "VEGFA site 1", "Fu 2013 Nat Biotechnol"),
    ("vegfa_t2",      "GACCCCCTCCACCCCGCCTCC", "VEGFA site 2 (21nt)", "Fu 2013 Nat Biotechnol"),
    ("vegfa_t3",      "GGTGAGTGAGTGTGTGCGTG", "VEGFA site 3", "Fu 2013 Nat Biotechnol"),
    ("emx1",          "GAGTCCGAGCAGAAGAAGAA", "EMX1", "Fu 2013 / Cong 2013"),
    ("fancf",         "GGAATCCCTTCTGCAGCACC", "FANCF", "Fu 2013 / Tsai 2015"),
    ("rnf2",          "GTCATCTTAGTCATTACCTG", "RNF2", "Fu 2013 / Tsai 2015"),
    ("heksite4",      "GGCACTGCGGCTGGAGGTGG", "HEK site 4", "Kleinstiver 2016 / Vakulskas 2018"),
    ("eys",           "GTGTGTCTTTCTTCTGTACTG", "EYS ex34 (allele-specific)", "Zuccaro 2020 Cell"),
    ("hek293_sgrna1", "GGGAAAGACCCAGCATCCGT", "HEK293_sgRNA1", "Tsai 2015 Table S4"),
    ("hek293_sgrna2", "GAACACAAAGCATAGACTGC", "HEK293_sgRNA2", "Tsai 2015 Table S4"),
    ("hek293_sgrna3", "GGCCCAGACTGAGCACGTGA", "HEK293_sgRNA3", "Tsai 2015 Table S4"),
    ("tru_emx1",      "GTCCGAGCAGAAGAAGAA", "tru_EMX1 (18nt)", "Fu 2014 Nat Biotechnol"),
    ("tru_vegfa1",    "GTGGGGGGAGTTTGCTCC", "tru_VEGFA_site1 (18nt)", "Fu 2014 Nat Biotechnol"),
    ("tru_vegfa3",    "GAGTGAGTGTGTGCGTG", "tru_VEGFA_site3 (18nt)", "Fu 2014 Nat Biotechnol"),
]


def log(msg):
    line = "[%s] %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")
    print(line, flush=True)


def main():
    os.makedirs(REPORTS, exist_ok=True)
    log("s81 panel driver start, %d sgRNAs" % len(PANEL))
    done = 0
    for i, (key, spacer, name, ref) in enumerate(PANEL):
        out_json = os.path.join(REPORTS, "warning_%s.json" % spacer)
        if os.path.exists(out_json):
            log("[%02d/%02d] %-22s %s  SKIP (exists)" % (i + 1, len(PANEL), name, spacer))
            done += 1
            continue
        log("[%02d/%02d] %-22s %s  RUN" % (i + 1, len(PANEL), name, spacer))
        t0 = time.time()
        r = subprocess.run(
            [sys.executable, "-X", "utf8", os.path.join("src", "s75_warning_report.py"),
             "--spacer", spacer, "--out-dir", "product/reports"],
            cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace")
        dt = time.time() - t0
        if r.returncode == 0 and os.path.exists(out_json):
            log("[%02d/%02d] %-22s OK  %.1f min" % (i + 1, len(PANEL), name, dt / 60))
            done += 1
        else:
            log("[%02d/%02d] %-22s FAIL rc=%d  %.1f min" % (i + 1, len(PANEL), name, r.returncode, dt / 60))
            log("    stderr tail: " + r.stderr.strip()[-300:])
    log("panel driver done: %d/%d reports present" % (done, len(PANEL)))


if __name__ == "__main__":
    main()
