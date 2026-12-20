# -*- coding: utf-8 -*-
"""_md2docx.py — 本会话 md → docx 转换器（标题/正文/加粗/行内代码/管道表/引用块/列表）。

用法: python -X utf8 _md2docx.py 输入.md [输出.docx]
"""
import re
import sys

from docx import Document
from docx.shared import Pt

doc = Document()
style = doc.styles["Normal"]
style.font.name = "Calibri"
style.font.size = Pt(10.5)

INLINE = re.compile(r"(\*\*.+?\*\*|`[^`]+`)")


def add_rich(par, text):
    for part in INLINE.split(text):
        if not part:
            continue
        if part.startswith("**") and part.endswith("**"):
            r = par.add_run(part[2:-2])
            r.bold = True
        elif part.startswith("`") and part.endswith("`"):
            r = par.add_run(part[1:-1])
            r.font.name = "Consolas"
            r.font.size = Pt(9.5)
        else:
            par.add_run(part)


def add_table(rows):
    ncol = max(len(r) for r in rows)
    t = doc.add_table(rows=len(rows), cols=ncol)
    t.style = "Table Grid"
    for i, row in enumerate(rows):
        for j, cell in enumerate(row):
            c = t.cell(i, j)
            c.text = ""
            p = c.paragraphs[0]
            add_rich(p, cell.strip())
            for r in p.runs:
                r.font.size = Pt(8.5)


lines = open(sys.argv[1], encoding="utf-8").read().splitlines()
i = 0
while i < len(lines):
    line = lines[i].rstrip()
    if not line.strip():
        i += 1
        continue
    if line.startswith("# "):
        h = doc.add_heading(line[2:], level=1)
        i += 1
    elif line.startswith("## "):
        doc.add_heading(line[3:], level=2)
        i += 1
    elif line.startswith("### "):
        doc.add_heading(line[4:], level=3)
        i += 1
    elif line.startswith("|"):
        rows = []
        while i < len(lines) and lines[i].strip().startswith("|"):
            t = lines[i].strip()
            if not re.match(r"^\|[\s:\-|]+\|$", t):
                rows.append([c.strip() for c in t.strip("|").split("|")])
            i += 1
        add_table(rows)
    elif line.startswith(">"):
        p = doc.add_paragraph()
        add_rich(p, line.lstrip("> ").strip())
        p.paragraph_format.left_indent = Pt(18)
        for r in p.runs:
            r.font.size = Pt(9.5)
            r.font.color.rgb = None
        i += 1
    elif re.match(r"^\s*[-*] ", line):
        p = doc.add_paragraph(style="List Bullet")
        add_rich(p, re.sub(r"^\s*[-*] ", "", line))
        i += 1
    elif re.match(r"^\s*\d+\. ", line):
        p = doc.add_paragraph(style="List Number")
        add_rich(p, re.sub(r"^\s*\d+\. ", "", line))
        i += 1
    else:
        p = doc.add_paragraph()
        add_rich(p, line.strip())
        i += 1

out = sys.argv[2] if len(sys.argv) > 2 else sys.argv[1].replace(".md", ".docx")
doc.save(out)
print("saved:", out)
