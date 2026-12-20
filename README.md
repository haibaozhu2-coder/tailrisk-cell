# TailRisk-Cell: a phenotypic safety readout for sgRNAs

Tail-risk statistics from single-cell perturbation atlases for sgRNA safety
prediction.

DNA-level assays (GUIDE-seq, CIRCLE-seq, Digenome-seq) report *where* a guide
cuts. TailRisk-Cell adds the phenotypic layer: *what the cut does*. We score
every cell of single-cell CRISPR perturbation atlases for functional damage
and read the tail of the severity distribution — the rare severely damaged
cells that the pseudobulk mean hides.

## Repository contents

- `src/` — the full pipeline:
  - `s61/s62/s63/s64` — stage A-D scoring, hidden-risk identification,
    enrichment, severe-state signature
  - `s65/s70/s79/s82/s85/s86` — cross-dataset replications (RPE1, Papalexi,
    Frangieh mosaic, Adamson 2016, Dixit 2016, genome-wide gwps)
  - `s67/s68/s72/s73` — prediction baselines (retrieval, GNN, GEARS/scGPT/
    Lingshu representations)
  - `s74/s75/s81*` — TailService and the sgRNA warning-report tool
  - `s81b/s81c/s81d` — the fifteen-sgRNA benchmark (table, Fig. 6, report)
  - `s87/s88` — PPRC1 flagship deep dive and cross-screen validation
  - `s78/s79` — submission packaging (md → PDF/docx)
- `product/` — released artifacts: the dual-track atlas (`atlas/`), the
  fifteen-sgRNA warning reports (`reports/warning_*.md/.json`), the deployed
  GNN model (`gnn_deploy.pt`), the Colab demo (`TailRisk_Colab_Demo.ipynb`,
  `demo_bundle.zip`)
- `results/` — key result tables (CSV) behind every figure and table in the
  manuscript (large per-cell arrays are regenerable via `src/s61` and are
  excluded from the repository)
- `figures/` — all main and supplementary figures
- `reports/` — the manuscripts

## Quick start (command line)

```bash
# one-time: download hg38_noalt.fa.gz and gencode.v47.basic.annotation.gtf.gz
# into a reference directory (paths at the top of src/s75_warning_report.py)

python -X utf8 src/s75_warning_report.py --spacer GGTGAGTGAGTGTGTGCGTG
# -> product/reports/warning_GGTGAGTGAGTGTGTGCGTG.md (+ .json)
```

The report lists every off-target site (≤5 mismatches, strict NGG, both
strands), its mapped gene, the gene's mean consequence (n_DEG) and tail
profile (measured, or retrieval/GNN-predicted), and a warning tier:

- **high warning** — strong mean consequence (n_DEG ≥ 100) and heavy tail
- **hidden risk** — benign mean but heavy tail (severe-cell fraction ≥ 2×
  control): the class of genes that motivated this work
- no warning — mapped genes carry neither strong mean nor tail profiles

## Interactive demo (Colab)

Open `product/TailRisk_Colab_Demo.ipynb` in Colab (or via the "Open in Colab"
badge once the repository is public): a no-install, instant demo of the
fifteen-sgRNA benchmark and gene lookup, backed by `product/demo_bundle.zip`.

## Data

- Dual-track atlas and all result tables: Zenodo DOI 10.5281/zenodo.25455801.
- Raw single-cell data: Replogle 2022 (Dataverse doi:10.7910/DVN/21LKWG),
  Papalexi 2021 (GEO GSE153056), Norman 2019, Adamson 2016 / Dixit 2016
  (scPerturb harmonized h5ad, Zenodo record 7041849), Frangieh 2021
  (SCP1064).

## Citation

Zhu H, Cai W, et al. Tail-risk statistics from single-cell perturbation atlases: a phenotypic safety readout for sgRNAs. (bioRxiv/journal DOI to be added)

## License

Code: MIT. Data tables: CC-BY 4.0.
