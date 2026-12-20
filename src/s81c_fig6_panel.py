# -*- coding: utf-8 -*-
"""s81c_fig6_panel.py — Fig 6 扩展重绘：15 条已发表 sgRNA 的序列×均值×尾部×实验四维面板。

输入：results/panel15_validation_table.csv（s81b 产出，实验列=文献实测）。
输出：figures/fig6_warning_panel.png（a: 序列位点条形；b: 均值×尾部散点，
点大小=GUIDE-seq 实测脱靶数，颜色=实验类别）。
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
FIG = os.path.join(ROOT, "figures")

CAT_COLOR = {  # 实验类别 → 颜色（来自文献实测，独立于预测）
    "Low risk": "#2E8B57",
    "Mid": "#E8A33D",
    "Severe": "#C0392B",
}


def cat_of(r):
    lab = str(r["exp_label"])
    if lab.startswith("低损伤"):
        return "Low risk"
    if lab.startswith("严重"):
        return "Severe"
    return "Mid"


def short(name):
    return {"BCL11A enhancer": "BCL11A", "VEGFA site 1": "VEGFA-T1",
            "VEGFA site 2 (21nt)": "VEGFA-T2", "VEGFA site 3": "VEGFA-T3",
            "HEK site 4": "HEK-site4", "HEK293_sgRNA1": "HEK-sg1",
            "HEK293_sgRNA2": "HEK-sg2", "HEK293_sgRNA3": "HEK-sg3",
            "tru_EMX1 (18nt)": "truEMX1", "tru_VEGFA_site1 (18nt)": "truVEGFA1",
            "tru_VEGFA_site3 (18nt)": "truVEGFA3",
            "EYS ex34 等位特异": "EYS"}.get(name, name.replace(" enhancer", ""))


def main():
    df = pd.read_csv(os.path.join(ROOT, "results", "panel15_validation_table.csv"))
    df["cat"] = df.apply(cat_of, axis=1)
    df["short"] = df["sgRNA"].map(short)
    order = ["BCL11A", "RNF2", "FANCF", "truEMX1", "truVEGFA1", "truVEGFA3",
             "EMX1", "HEK-sg1", "HEK-sg2", "HEK-sg3", "HEK-site4",
             "VEGFA-T1", "VEGFA-T2", "VEGFA-T3", "EYS"]
    df["rank"] = df["short"].map({s: i for i, s in enumerate(order)})
    df = df.sort_values("rank").reset_index(drop=True)

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6),
                             gridspec_kw={"width_ratios": [1.15, 1]})

    # ---- a: 序列预测位点（≤3mm 深色 / 3-5mm 浅色，堆叠） ----
    ax = axes[0]
    x = np.arange(len(df))
    n3 = df["n_sites3"].values
    n35 = (df["n_sites5"] - df["n_sites3"]).values
    colors = [CAT_COLOR[c] for c in df["cat"]]
    ax.bar(x, n3, 0.62, color=colors, edgecolor="black", linewidth=0.4,
           label="$\leq$3 mm")
    ax.bar(x, n35, 0.62, bottom=n3, color=[c + "66" for c in colors],
           edgecolor="black", linewidth=0.3, label="4-5 mm")
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(df["short"], rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("Predicted sites (hg38, strict NGG)")
    ax.set_title("a  Sequence prediction (all panels, log scale)", fontsize=9)
    # 两条图例合并放左上角（左柱矮，无重叠）
    from matplotlib.patches import Patch
    handles = [
        Patch(facecolor="#2E8B57", edgecolor="black", label="$\leq$3 mm"),
        Patch(facecolor="#2E8B5766", edgecolor="black", label="4-5 mm"),
    ] + [Patch(facecolor=c, label=k) for k, c in CAT_COLOR.items()]
    ax.legend(handles=handles, fontsize=7, loc="upper left",
              ncol=1, framealpha=0.95)
    ax.tick_params(axis="y", labelsize=7)

    # ---- b: 均值 × 尾部（点大小 = GUIDE-seq 实测脱靶数） ----
    ax = axes[1]
    sizes = df["guide_seq_ot"].fillna(0).values
    s_map = np.where(sizes <= 0, 18, 18 + 34 * np.log1p(sizes))
    mx = df["max_nDEG"].values
    ty = df["n_tail_hits"].values
    for i, r in df.iterrows():
        ax.scatter(mx[i], ty[i], s=s_map[i], color=CAT_COLOR[r["cat"]],
                   edgecolor="black", linewidth=0.5, alpha=0.9, zorder=4)
    ax.set_xlabel("Mean-risk (max n_DEG of mapped off-target genes)")
    ax.set_ylabel("Tail-risk (# tail-heavy off-target genes)")
    ax.set_title("b  Mean vs tail risk (dot size = GUIDE-seq sites)", fontsize=9)
    ax.tick_params(labelsize=7)
    # 四象限参考线
    ax.axvline(100, color="gray", lw=0.7, ls="--")
    ax.axhline(1, color="gray", lw=0.7, ls="--")
    # 标签：初始位置 = 定向规则（最上点=下、中间三点=上、左下三点=扇形散开，
    # 其余背离聚簇中心），随后 adjustText 斥力迭代避让：
    #   文字互斥 + 文字避开散点 + 灰细引线指向点 + 白色半透明底框
    from adjustText import adjust_text
    xmax = mx.max()
    dx = 0.17 * xmax
    dy = 0.42
    centroid = np.array([mx.mean(), ty.mean()])
    OVERRIDE = {
        "truVEGFA3": (0.0, -1.0, 1.6),          # 最上点：文字在点下方
        "VEGFA-T3": (0.0, 1.0, 1.3),            # 中间三点：文字在点上方
        "HEK-site4": (0.0, 1.0, 1.3),
        "HEK-sg2": (0.0, 1.0, 1.3),
        "EYS": (-0.85, 1.55, 1.7),              # 左下三点：扇形散开
        "BCL11A": (-1.0, -0.85, 1.7),
        "RNF2": (-1.0, 0.5, 1.7),
    }
    fan = iter([150, 210, 120, 240, 90, 270, 60, 300])
    texts = []
    for i in range(len(df)):
        s = df["short"].iloc[i]
        if s in OVERRIDE:
            vx, vy, rad = OVERRIDE[s]
            xy = (mx[i] + vx * dx * rad, ty[i] + vy * dy * rad)
        else:
            v = np.array([mx[i], ty[i]]) - centroid
            n = np.linalg.norm(v)
            if n < 1e-6:
                a = np.radians(next(fan, 180))
                v = np.array([np.cos(a), np.sin(a)])
            else:
                v = v / n
            xy = (mx[i] + v[0] * dx, ty[i] + v[1] * dy)
        texts.append(ax.text(xy[0], xy[1], s, fontsize=7,
                             ha="center", va="center",
                             bbox=dict(boxstyle="round,pad=0.18",
                                       fc="white", ec="gray",
                                       lw=0.3, alpha=0.75)))
    adjust_text(texts, x=mx.tolist(), y=ty.tolist(), ax=ax,
                expand_text=(1.45, 1.60), expand_points=(1.50, 1.60),
                force_text=(0.30, 0.50), force_points=(0.30, 0.50),
                only_move={"text": "xy", "points": "xy", "objects": "xy"},
                lim=1000)
    # 左下方标签二次散开：仅对 x < 0.35*xmax 的标签逐对推开（x/y 双向，
    # 上下各半），右上方标签不受影响
    thr_x = 0.35 * xmax
    min_dx = 0.16 * xmax
    min_dy = 0.46
    for _ in range(400):
        moved = False
        pos = [np.array(t.get_position()) for t in texts]
        for i in range(len(texts)):
            if pos[i][0] > thr_x:
                continue
            for j in range(i + 1, len(texts)):
                if pos[j][0] > thr_x:
                    continue
                d = pos[j] - pos[i]
                push_y = max(0.0, min_dy - abs(d[1]))
                push_x = max(0.0, min_dx - abs(d[0]))
                if push_y > 0 or push_x > 0:
                    sy = 1 if d[1] >= 0 else -1
                    sx = 1 if d[0] >= 0 else -1
                    if pos[i][1] >= pos[j][1]:
                        pos[i][1] += push_y / 2
                        pos[j][1] -= push_y / 2
                    else:
                        pos[i][1] -= push_y / 2
                        pos[j][1] += push_y / 2
                    pos[i][0] -= sx * push_x / 2
                    pos[j][0] += sx * push_x / 2
                    moved = True
        for t, p in zip(texts, pos):
            t.set_position(p)
        if not moved:
            break
    # 定向强拉开 RNF2 / HEK-sg1 / HEK-sg2 三个标签（更大最小间距）
    wide = {"RNF2", "HEK-sg1", "HEK-sg2"}
    min_dx3 = 0.26 * xmax
    min_dy3 = 0.62
    for _ in range(300):
        moved = False
        pos = [np.array(t.get_position()) for t in texts]
        idxs = [i for i, t in enumerate(texts) if t.get_text() in wide]
        for a in range(len(idxs)):
            for b in range(a + 1, len(idxs)):
                i, j = idxs[a], idxs[b]
                d = pos[j] - pos[i]
                py = max(0.0, min_dy3 - abs(d[1]))
                px = max(0.0, min_dx3 - abs(d[0]))
                if py <= 0 and px <= 0:
                    continue
                sy = 1 if d[1] >= 0 else -1
                sx = 1 if d[0] >= 0 else -1
                pos[i][1] -= sy * py / 2
                pos[j][1] += sy * py / 2
                pos[i][0] -= sx * px / 2
                pos[j][0] += sx * px / 2
                moved = True
        for t, p in zip(texts, pos):
            t.set_position(p)
        if not moved:
            break
    # 最后保证：任何标签不得压在散点上（含自身锚点，小号排除框），
    # 压上即沿背离该点方向推出
    for _ in range(200):
        moved = False
        for i, t in enumerate(texts):
            p = np.array(t.get_position())
            for j in range(len(df)):
                d = np.array([mx[j], ty[j]]) - p
                ox = 0.08 * xmax - abs(d[0])
                oy = 0.24 - abs(d[1])
                if ox > 0 and oy > 0:
                    sx = -1 if d[0] >= 0 else 1
                    sy = -1 if d[1] >= 0 else 1
                    p = p + np.array([sx * ox, sy * oy])
                    moved = True
            t.set_position(p)
        if not moved:
            break
    # 用户定向指令：HEK-sg3 置其点下方；BCL11A 向右平移；HEK-sg1 移到 HEK-sg2 上方
    pos_map = {t.get_text(): t for t in texts}
    for i in range(len(df)):
        s = df["short"].iloc[i]
        if s == "HEK-sg3":
            pos_map[s].set_position((mx[i], ty[i] - 0.55))
        elif s == "BCL11A":
            px, py = pos_map[s].get_position()
            pos_map[s].set_position((px + 0.35 * xmax, py))
    if "HEK-sg2" in pos_map and "HEK-sg1" in pos_map:
        hx, hy = pos_map["HEK-sg2"].get_position()
        pos_map["HEK-sg1"].set_position((hx, hy + 0.75))
    # 指令后复检：新位置不得压点
    for _ in range(100):
        moved = False
        for i, t in enumerate(texts):
            p = np.array(t.get_position())
            for j in range(len(df)):
                d = np.array([mx[j], ty[j]]) - p
                ox = 0.08 * xmax - abs(d[0])
                oy = 0.24 - abs(d[1])
                if ox > 0 and oy > 0:
                    sx = -1 if d[0] >= 0 else 1
                    sy = -1 if d[1] >= 0 else 1
                    p = p + np.array([sx * ox, sy * oy])
                    moved = True
            t.set_position(p)
        if not moved:
            break
    # 自绘引线：从散点中心连到标签最终位置（adjustText 的箭头回退路径会锚错，
    # 故弃用其 arrowprops，改由我们逐条精确连线）
    for t, px, py in zip(texts, mx, ty):
        tx_, ty_ = t.get_position()
        ax.plot([px, tx_], [py, ty_], color="#7F8C8D", lw=0.6,
                zorder=3, solid_capstyle="round")
    for t in texts:
        t.set_zorder(6)
    # 按最终标签位置扩展坐标范围，保证边缘标签完整
    xs = [t.get_position()[0] for t in texts]
    ys = [t.get_position()[1] for t in texts]
    lo_x = min(min(mx), min(xs))
    hi_x = max(max(mx), max(xs))
    lo_y = min(min(ty), min(ys))
    hi_y = max(max(ty), max(ys))
    pad_x = 0.10 * (hi_x - lo_x)
    pad_y = 0.16 * (hi_y - lo_y)
    ax.set_xlim(lo_x - pad_x, hi_x + pad_x)
    ax.set_ylim(lo_y - pad_y, hi_y + pad_y)

    fig.tight_layout()
    out = os.path.join(FIG, "fig6_warning_panel.png")
    fig.savefig(out, dpi=300)
    print("[s81c] ->", out)
    plt.close(fig)


if __name__ == "__main__":
    main()
