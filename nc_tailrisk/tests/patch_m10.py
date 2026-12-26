# -*- coding: utf-8 -*-
"""patch_m10.py — m10_figures.py 补丁：文字重叠检测 + 中文臂名英化 + 布局修复。"""
import os

p = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))), "nc_tailrisk", "scripts", "python", "m10_figures.py")
t = open(p, encoding="utf-8").read()

# 1) 重叠检测函数 + save 钩子
old_save = "def save(fig, name, panels):"
new_block = '''def _check_overlaps(fig, name, thresh=0.35):
    """Detect pairwise Text bbox overlaps (intersection / smaller > thresh)."""
    ren = fig.canvas.get_renderer()
    texts = []
    for ax in fig.axes:
        items = list(ax.texts) + [ax.title] + list(ax.get_xticklabels()) + \
            list(ax.get_yticklabels())
        leg = ax.get_legend()
        if leg is not None:
            items += list(leg.get_texts())
        for txt in items:
            try:
                bb = txt.get_window_extent(renderer=ren)
            except Exception:
                continue
            if bb.width > 0 and bb.height > 0 and txt.get_text().strip():
                texts.append((txt.get_text()[:30], bb))
    bad = []
    for i in range(len(texts)):
        for j in range(i + 1, len(texts)):
            a, b = texts[i][1], texts[j][1]
            inter = a.intersection(b.x0, b.y0, b.x1, b.y1)
            if inter is not None and inter.width > 0 and inter.height > 0:
                ov = inter.width * inter.height / min(
                    a.width * a.height, b.width * b.height)
                if ov > thresh:
                    bad.append((texts[i][0], texts[j][0], round(ov, 2)))
    if bad:
        print("[overlap] %s: %d pairs" % (name, len(bad)))
        for x in bad[:12]:
            print("   %r <-> %r (%.2f)" % x)
    else:
        print("[overlap] %s: clean" % name)


def save(fig, name, panels):
    _check_overlaps(fig, name)'''
t = t.replace(old_save, new_block)

# 2) 中文臂名 → 英文
for cn, en in [("scGPT嵌入", "scGPT-emb"), ("GEARS嵌入", "GEARS-emb"),
               ("Lingshu嵌入", "Lingshu-emb"), ("条件嵌入", "cond-emb"),
               ("scGPT嵌入+检索", "scGPT+retr"),
               ("Lingshu嵌入+检索", "Lingshu+retr"),
               ("GEARS嵌入+检索", "GEARS+retr"),
               ("scGPT+LFC+检索", "scGPT+LFC+retr"),
               ("条件嵌入+LFC+检索", "cond+LFC+retr"),
               ("Lingshu+LFC+检索", "Lingshu+LFC+retr"),
               ("GEARS+LFC+检索", "GEARS+LFC+retr")]:
    t = t.replace('"%s"' % cn, '"%s"' % en)

# 3) fig5 尺寸/边距/字号
t = t.replace("fig, axes = plt.subplots(2, 2, figsize=(7.4, 6.4))",
              "fig, axes = plt.subplots(2, 2, figsize=(7.6, 7.6))\n"
              "    fig.subplots_adjust(left=0.24, right=0.97, top=0.93,"
              " bottom=0.07, hspace=0.40, wspace=0.32)")
t = t.replace('ax.set_yticklabels(mc["arm"], fontsize=6.5)',
              'ax.set_yticklabels(mc["arm"], fontsize=7)')
t = t.replace('ax.set_yticklabels(rows["arm"], fontsize=6.5)',
              'ax.set_yticklabels(rows["arm"], fontsize=7)')

# 4) fig1 注解安全位置
t = t.replace('ax.annotate("65.6% > thr95", xy=(thr95, 0.5), xytext=(thr95 + 4, 0.52),\n                fontsize=8)',
              'ax.annotate("65.6% > thr95", xy=(thr95, 0.05), xytext=(thr95 + 6, 0.10),\n                fontsize=8)')
t = t.replace('ax.annotate("n=100: 2.25x", xy=(100, 2.25), xytext=(180, 2.5),\n                fontsize=8, arrowprops=dict(arrowstyle="->", lw=0.7))',
              'ax.annotate("n=100: 2.25x", xy=(100, 2.25), xytext=(170, 2.95),\n                fontsize=8, arrowprops=dict(arrowstyle="->", lw=0.7))')

# 5) fig3d x 标签
t = t.replace('ax.set_xticklabels([c.replace("_", "\\n") for c in adv.columns],\n                       fontsize=6.5)',
              'ax.set_xticklabels(["apoptosis", "DNA damage", "spindle/\\nkineto.",\n                       "proteo.\\nstasis", "mito-\\nchondria", "prolif.\\narrest", "ISR"],\n                       fontsize=6.5)')

# 6) fig4a 标签旋转
t = t.replace('ax.set_xticklabels([d.split("_")[0] for d in ds.dataset], fontsize=7,\n                       rotation=25)',
              'ax.set_xticklabels([d.split("_")[0] for d in ds.dataset], fontsize=7,\n                       rotation=45, ha="right")')

# 7) fig8b y 标签
t = t.replace('ax.set_yticklabels([labels[l] for l in labels])',
              'ax.set_yticklabels(["apoptosis/\\nstress", "CIN-high",\n                       "sick-cell\\n(UMI-low)"], fontsize=7.5)')

# 8) fig2d FDR 文本位置（贴条末端，避免与相邻条重叠）
t = t.replace('''        ax.text(np.log10(enr.iloc[i]["OR"]) + 0.03, i,
                "FDR=%.3f" % f, va="center", fontsize=7)''',
'''        ax.text(np.log10(enr.iloc[i]["OR"]) + 0.05, i,
                "FDR=%.3f" % f, va="center", fontsize=6.5,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none",
                          alpha=0.7))''')

open(p, "w", encoding="utf-8").write(t)
print("patched m10:", p)
