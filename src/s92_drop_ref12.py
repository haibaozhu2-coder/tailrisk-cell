# -*- coding: utf-8 -*-
"""s92_drop_ref12.py — 移除占位引用 [12]（论文二未上线），稿件自包含化并重编号。

步骤：
 1) 文中 "[12,14]"（占位+已发表）→ 仅留已发表文献（重编号后为 [13]）；
 2) Methods 中 "ref. 12" 改为内部参考库自述；
 3) 引用 13-23 整体降号为 12-22（含 07 的 "ref. 16"→"ref. 15"）；
 4) 文献表删除占位条目并重编号。
"""
import re
import os

REP = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                    "..", "reports"))

PAIRS = [
    # 1) [12,14] 组合先处理（降号后 Ahlmann-Eltze 为 [13]）
    ("[12,14]", "[13]"),
    # 2) Methods 自述
    ("n_DEG \u2264 100 (from the mean-profile reference of ref. 12) AND tail rate",
     "n_DEG \u2264 100 (mean-dimension differentially expressed gene count from "
     "our reference library of measured perturbation profiles, released with "
     "the atlas) AND tail rate"),
    ("RPE1 mean profiles from its own reference (ref. 12, L2)",
     "RPE1 mean profiles from our reference library (L2)"),
    ("GEARS trained gene-embedding table from our formal training runs [12]",
     "GEARS trained gene-embedding table from our own training runs"),
    ("ref. 16", "ref. 15"),
]


def renumber_refs(text):
    # 引用 13-23 → 12-22（从大到小避免碰撞）
    for n in range(23, 12, -1):
        text = text.replace("[%d]" % n, "[%d]" % (n - 1))
    return text


def fix_ref_list(text):
    # 删除占位条目 12，并把 13-23 条降号
    old_entries = []
    for n in range(13, 24):
        old_entries.append("%d." % n)
    lines = text.splitlines()
    out = []
    for line in lines:
        m = re.match(r"^(\d+)\.\s", line)
        if m and 13 <= int(m.group(1)) <= 23:
            num = int(m.group(1)) - 1
            line = re.sub(r"^\d+\.", "%d." % num, line)
            out.append(line)
        elif m and int(m.group(1)) == 12 and "Our preprint" in line:
            continue  # 删除占位
        else:
            out.append(line)
    return "\n".join(out)


def main():
    for f in ["06_研究文章_manuscript_EN.md", "07_NC_manuscript_EN.md"]:
        p = os.path.join(REP, f)
        t = open(p, encoding="utf-8").read()
        for a, b in PAIRS:
            if a not in t:
                print("[%s] MISS: %s" % (f, a[:60]))
            t = t.replace(a, b)
        # 引用区重编号（仅正文，不碰文献表）
        body, refs = t.split("## References")
        body = renumber_refs(body)
        t = body + "## References" + refs
        # 文献表处理
        head, lst = t.split("## References")
        lst = fix_ref_list(lst)
        t = head + "## References" + lst
        open(p, "w", encoding="utf-8").write(t)
        # 校验
        leftover = re.findall(r"\[1[2-9]\]|\[2[0-3]\]", t)
        print(f, "done | 高号引用残留:", sorted(set(leftover)) or "无")


if __name__ == "__main__":
    main()
