# -*- coding: utf-8 -*-
"""s94_make_colab.py — 生成 TailRisk-Cell Colab 演示笔记本。"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "product", "TailRisk_Colab_Demo.ipynb")


def md(src):
    return {"cell_type": "markdown", "metadata": {}, "source": src.splitlines(True)}


def code(src):
    return {"cell_type": "code", "metadata": {}, "execution_count": None,
            "outputs": [], "source": src.splitlines(True)}


CELLS = [
    md("""# TailRisk-Cell: sgRNA phenotypic safety readout — interactive demo

**What this notebook demonstrates.** For a candidate sgRNA, where DNA-level assays (GUIDE-seq / CIRCLE-seq / Digenome-seq) report *where* a guide cuts, TailRisk-Cell adds the phenotypic layer: *what the cut does*. We score every cell of single-cell CRISPR perturbation atlases for functional damage and read the tail of the severity distribution — the rare severely damaged cells that the pseudobulk mean hides.

This demo runs entirely on precomputed results (no genome scan, instant):

1. **The 15-sgRNA benchmark** — pick any published sgRNA and inspect its literature-fixed experimental label versus the predicted sequence / mean / tail columns, with its top warning sites.
2. **Gene query** — look up the dual-track profile (mean consequence n_DEG + severe-cell tail) of any gene in the K562 essential atlas (1,300 genes) or the genome-wide screen (7,991 conditions).
3. **Run your own spacer** — the full scan requires the 1 GB hg38 reference and takes 10–15 min; instructions are in Section 3.

**Data.** Released with the manuscript (Zenodo DOI; repository URL at submission).
"""),
    code("""# @title 1. Setup (run once)
import os, io, zipfile, urllib.request
import pandas as pd

DATA_URL = ("https://raw.githubusercontent.com/REPLACE_WITH_REPO_ORG/"
            "tailrisk-cell/main/product/demo_bundle.zip")   # ← set after repository release

if not os.path.exists("demo_bundle"):
    try:
        urllib.request.urlretrieve(DATA_URL, "demo_bundle.zip")
        with zipfile.ZipFile("demo_bundle.zip") as z:
            z.extractall(".")
    except Exception as e:
        print("Automatic download failed (%s)." % e)
        print("Please upload demo_bundle.zip manually (left panel → upload), then rerun this cell.")

panel = pd.read_csv("demo_bundle/panel15_validation_table.csv", encoding="utf-8-sig")
topw = pd.read_csv("demo_bundle/top_warnings.csv", encoding="utf-8-sig")
atlas = pd.read_csv("demo_bundle/tail_atlas.csv", encoding="utf-8-sig")
gwps = pd.read_csv("demo_bundle/gwps_tail_table_with_ndeg.csv", encoding="utf-8-sig")
hr = pd.read_csv("demo_bundle/hidden_risk_genes.csv", encoding="utf-8-sig")
print("Demo data loaded:", len(panel), "sgRNAs |", len(atlas), "atlas genes |",
      len(gwps), "genome-wide conditions")"""),
    md("""## 2. The 15-sgRNA benchmark

Choose a published sgRNA from the dropdown. The **experimental label was fixed from the literature before any prediction was computed** — the predicted columns (sequence / mean / tail) were filled in afterwards, so the comparison is a genuine independent benchmark.

Tier rules — mean-risk and tail-risk are counted among ≤3-mismatch sites only:
- **sequence**: low ≤10 / mid 11–50 / high >50 sites with ≤3 mismatches
- **mean-risk**: sites whose mapped gene has n_DEG ≥ 100
- **tail-risk**: sites whose mapped gene is tail-heavy (rate95 ≥ 10% or hidden-risk gene)

Known boundaries: 18-nt truncated guides are scored under full-length energetics (sequence similarity over-predicts relative to their measured cleavage, Fu 2014); the EYS guide is allele-specific and its on-target site is absent from the WT reference by design.
"""),
    code("""# @title Pick an sgRNA
import ipywidgets as widgets
from IPython.display import display, HTML

sg = widgets.Dropdown(options=list(panel["sgRNA"]), description="sgRNA:")
out = widgets.Output()

def render(change):
    name = change["new"] if isinstance(change, dict) else change
    r = panel[panel["sgRNA"] == name].iloc[0]
    with out:
        out.clear_output()
        display(HTML("<h4>%s</h4>" % r["sgRNA"]))
        display(HTML("<b>Spacer:</b> <code>%s</code> &nbsp; <b>Source:</b> %s" %
                     (r["spacer"], r["source"])))
        display(HTML("<b>Experimental label (literature, fixed first):</b> %s<br>%s "
                     "(PMID %s)" % (r["exp_label"], r["exp_evidence"], r["pmid"])))
        display(HTML("<b>Predicted:</b> sequence %s (%d sites ≤3mm of %d ≤5mm) | "
                     "mean-risk %s (%d hits, max n_DEG %d) | tail-risk %s (%d hits, "
                     "max rate %s)" %
                     (r["seq_lab"], r["n_sites3"], r["n_sites5"], r["mean_lab"],
                      r["n_mean_hits"], r["max_nDEG"], r["tail_lab"],
                      r["n_tail_hits"], r["max_rate95"])))
        w = topw[topw["sgRNA"] == name]
        if len(w):
            display(HTML("<b>Top warning sites:</b>"))
            display(w[["site", "mm", "gene", "region", "n_DEG",
                       "tail_rate95", "tail_tier", "warning"]].head(20))

sg.observe(render, names="value")
display(sg, out)
render(sg.value)"""),
    md("""## 3. Gene query — dual-track profile

Type any gene symbol. The atlas returns its **mean consequence** (n_DEG) and its **severe-cell tail** (rate95, measured in the same screen), plus the hidden-risk flag. Unmeasured genes in the essential atlas may still appear in the genome-wide (gwps) screen.
"""),
    code("""# @title Query a gene
gene = widgets.Text(description="Gene:", placeholder="e.g. MAX or PPRC1")
btn = widgets.Button(description="Query")
out2 = widgets.Output()

def query(_):
    g = gene.value.strip().upper()
    with out2:
        out2.clear_output()
        if not g:
            print("Enter a gene symbol first.")
            return
        hit = atlas[atlas["gene"] == g]
        if len(hit):
            r = hit.iloc[0]
            print("%s (K562 essential, n=%d cells): rate95 = %.3f | n_DEG = %s | "
                  "hidden-risk = %s" % (g, r["n_cells"], r["tail_rate95"],
                                        r["mean_dim_nDEG"], r["hidden_risk"]))
        else:
            print("%s: not measured in the K562 essential atlas" % g)
        h2 = gwps[gwps["condition"] == g]
        if len(h2):
            r2 = h2.iloc[0]
            print("%s (gwps genome-wide, n=%d cells): rate95 = %.3f" %
                  (g, r2["n_cells"], r2["rate95"]))
        if g in set(hr["condition"]):
            print("→ %s is on the hidden-risk list (benign mean, heavy tail)." % g)

btn.on_click(query)
display(gene, btn, out2)"""),
    md("""## 4. Interpretation guide

- **⚠ 高危 (high warning)** = strong mean consequence (n_DEG ≥ 100) **and** heavy tail: a cut in this gene is expected to damage many cells, some severely (e.g., MAX, 707 DEG, 35.6% severe cells).
- **⚠ 隐藏风险 (hidden risk)** = benign mean but heavy tail: the pseudobulk mean grades it "moderate or lower" while a minority of cells are severely disrupted (e.g., PPRC1: 97 DEG, 65.6% severe cells).
- **No warning** = the mapped genes have neither strong mean nor tail profiles (e.g., the clinically deployed Casgevy BCL11A spacer).

A high warning is a **ranking and mechanistic lead, not a regulatory safety conclusion**. Cell-type-matched references are recommended where available (gene-level tail rates transfer across laboratories within a cell line, Spearman 0.60, but not across cell lines).
"""),
    md("""## 5. Run your own sgRNA (full scan, local)

The complete pipeline (genome-wide ≤5-mismatch scan, strict NGG, both strands, against hg38; gene mapping; dual-track profiles) takes 10–15 min per spacer and needs the 1 GB reference genome, so it runs locally rather than in this demo notebook:

```bash
git clone https://github.com/REPLACE_WITH_REPO_ORG/tailrisk-cell.git   # ← after repository release
cd tailrisk-cell
# one-time: download hg38_noalt.fa.gz and gencode.v47.basic.annotation.gtf.gz
python -X utf8 src/s75_warning_report.py --spacer GGTGAGTGAGTGTGTGCGTG
# outputs: product/reports/warning_GGTGAGTGAGTGTGTGCGTG.md (+ .json)
```

The precomputed results shown in this demo are in `product/reports/` of the same repository.
"""),
]

nb = {"cells": CELLS,
      "metadata": {"colab": {"provenance": []},
                   "kernelspec": {"display_name": "Python 3",
                                  "name": "python3"},
                   "language_info": {"name": "python"}},
      "nbformat": 4, "nbformat_minor": 0}

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(nb, f, ensure_ascii=False, indent=1)
print("[s94] ->", OUT)
