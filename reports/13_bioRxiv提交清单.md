# bioRxiv 提交清单（逐字段照填即可，2026-12-20 定稿）

> 提交入口：https://submit.biorxiv.org/
> 上传文件：`D:\虚拟细胞\尾部风险项目\投稿包\01_bioRxiv预印本\manuscript\preprint_main.pdf`
> 预计审核 1-2 天，通过后 48 小时内获得 DOI。

## 一、基本信息

| 字段 | 填写内容 |
|---|---|
| Title | Tail-risk statistics from single-cell perturbation atlases: a phenotypic safety readout for sgRNAs |
| Running title | Tail-risk readout for sgRNAs |
| Subject area | Bioinformatics |
| Type | New Results |
| License | CC-BY 4.0 |
| DOI of related data | 10.5281/zenodo.25455801 |

## 二、作者（按顺序，标记共同一作与通讯）

1. Wenjie Cai — Department of Radiation Oncology, First Hospital of Quanzhou Affiliated to Fujian Medical University, Quanzhou, Fujian, China — 共同一作
2. Lu Zeng — Department of Biology, College of Science, Shantou University, Shantou, Guangdong, China — 共同一作
3. Wenjing Yang — 同上 — 共同一作
4. Bing Xiao — 同上
5. Yumei Huang — 同上
6. Tingting Huang — 同上
7. Xinyue Yu — 同上
8. Guangbiao Zhou — Shantou Customs Technology Center, Shantou, Guangdong, China
9. Li Chen — Shantou International Travel Health Center, Shantou, Guangdong, China
10. Haibao Zhu（通讯）— Department of Biology, College of Science, Shantou University + Guangdong Provincial Key Laboratory of Marine Biotechnology + Shantou Key Laboratory of Marine Microbial Resources and Interactions with Environment；邮箱 zhuhaibao@stu.edu.cn

## 三、摘要（147 词，已定稿，直接粘贴）

Assessing the functional consequence of an off-target cut remains central to sgRNA safety evaluation. DNA-level assays (GUIDE-seq, CIRCLE-seq, Digenome-seq) catalog where a guide cuts, not what a cut does. We shift from the mean to the tail, testing whether functionally damaged cell subpopulations can serve as a phenotypic safety readout. In the Replogle 2022 K562 essential screen, 71 hidden-risk genes had benign means (n_DEG no more than 100) but at least twice the control severe-cell fraction, enriched in spindle assembly checkpoint machinery (P = 4.2 × 10⁻⁶). The flagship PPRC1 is graded moderate by its mean (97 DEG) yet 65.6% of its cells are severely disrupted; its program re-emerges in a genome-wide screen (Spearman 0.43). The severe-cell signature survives cell-cycle confound removal and replicates across cell lines. Four virtual-cell models carry little tail information (Spearman at most 0.27); retrieval over measured signatures predicts tail risk (AUROC 0.90-0.95). We integrate these profiles with sequence scanning in a warning tool benchmarked on fifteen published sgRNAs.

## 四、关键词与声明

- Keywords: CRISPR off-target; sgRNA safety; single-cell perturbation; severe-response tail; phenotypic readout; hidden-risk genes
- Competing interests: The authors declare no competing interests.
- Funding: Quanzhou Science and Technology Program Project (2025QZC02DW); Scientific Research Project of the General Administration of Customs of China (2025HK012, 2025HK040)
- Data availability statement（正文 PDF 内已有，无需另传）

## 五、上传顺序

1. 正文 PDF：`preprint_main.pdf`（13 图内嵌）
2. Supplementary（可选，单 PDF）：将 S1-S9 表 + Fig S1-S3 合并为一个 PDF 上传（若暂不合并，正文已含全部图，补充表可留待 GitHub/Zenodo 链接）

## 六、提交前必办（阻塞项）

1. **GitHub 仓库公开**（gh 安装后执行）→ 拿到 URL
2. **Zenodo 上传** TailRisk_Atlas_v1.1.zip → 拿到 DOI
3. 把 URL/DOI 回填稿件 Code/Data availability 段并重打 PDF（我来做，约 5 分钟）
4. 再提交 bioRxiv
