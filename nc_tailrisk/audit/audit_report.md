# Module 00 审计报告 — TailRisk-Cell → nc_tailrisk（Nature Communications 目标）

**审计日期**：2026-12-26　**执行模式**：AUTO（先审计→小规模测试→再全量）　**审计人**：Claude Code（科研 Agent）

---

## 0. 一句话结论

已有工程（TailRisk-Cell）的**代码、数据、结果、投稿包全部齐备且可复跑**（s61–s95 共 35 个脚本、git 6 次提交、Zenodo v1.1 已发布），手稿 v0.8（2026-12-20）核心数字与落盘表格**基本一致**。但按新 Master Prompt（10 模块 / 8 主图 / H1–H4）的验收标准，存在 **6 类差距**：① 评分方法单一（仅 max|z|）；② 统计严谨性不足（无 beta-binomial CI/负伪扰动/匹配基因对）；③ guide 层分析完全缺失；④ 模型比较缺少任务 A–D 区分与公平基线（Ridge/MLP/GO 特征等）；⑤ 增量价值无正式 ΔAUROC 检验；⑥ 图件无矢量版、source data 不完整。审计发现的数字冲突 2 处（周期校正 49 vs 57、1300 vs 1299），需在复现中裁决。

---

## 1. 目录结构审计（两处镜像）

| 位置 | 内容 | 状态 |
|---|---|---|
| **`C:\Users\祝海宝\Desktop\vscode\虚拟细胞\尾部风险项目\`（本目录，canonical）** | git 仓库（6 commits）+ src s61–s95 全套 + results 50 文件 + reports 00–14/99 + figures 13 张 + product/ + github_repo/ + zenodo_package/ | ✅ 完整工程 |
| `D:\虚拟细胞\尾部风险项目\`（数据镜像 + 投稿包） | 大文件（gwps 8.8GB、Perturb-CITE-Seq 7.1GB、harmonized h5ad、scGPT 权重）+ 投稿包三件套（01_bioRxiv/02_NC投稿/03_Zenodo） | ⚠️ **src 只有 s61–s68，非完整副本**；数据与投稿包以 D 盘为准 |

**裁决**：代码/结果/报告的 canonical 位置 = C 盘工程目录；大数据与投稿包 canonical 位置 = D 盘镜像目录。后续所有分析以 C 盘 src 为代码源，数据路径指向两处实际文件位置（见 data_manifest.tsv）。

## 2. 数据资产审计（已逐文件核实）

### 2.1 主数据集（h5ad 元数据 + MD5 已实检）

| 数据集 | 文件 | 尺寸 | 细胞×基因 | 关键 obs 列 | MD5 vs 手稿声明 |
|---|---|---|---|---|---|
| Replogle 2022 K562 essential | `data/scperturb_gene_..._essential.h5ad` | 1.55GB | 310,385 × 8,563 ✓ | batch/gene/gene_id/transcript/**guide_id**/perturbation/percent_mito/UMI_count | ✅ d8cba175… 一致 |
| Replogle 2022 K562 gwps | `D:\...\data\external\gwps\ReplogleWeissman2022_K562_gwps.h5ad` | 8.81GB | 1,989,578 × 8,248 ✓ | 同上（guide_id 有） | ✅ 13db594f… 一致 |
| Replogle 2022 RPE1 essential | `data/replogle_rpe1/replogle_rpe1_essential/perturb_processed.h5ad` | 2.85GB | 162,733 × 5,000 ✓ | condition/control/condition_name（**无 guide_id**） | —（手稿未声明） |
| Norman 2019 | `data/norman/norman/perturb_processed.h5ad` | 2.23GB | **91,205** × 5,045 ✓（Master Prompt"待核实"→已证实） | condition/control（无 guide） | — |
| Dixit 2016 (harmonized) | `D:\...\data\external\dixit2016\DixitRegev2016.h5ad` | 0.31GB | 51,898 × 23,529 ✓ | perturbation/**guide_id**/grna_lenient/moi | — |
| Adamson 2016 harmonized 10X010/10X005/10X001 | `D:\...\data\external\adamson2016_scp\harmonized\` | 471/139/34MB | 65,337 ✓ / 15,006 ✓ / 5,768 × 32,738/32,738/35,635 | perturbation（无 guide_id） | — |
| Adamson 原始 tar | `data/external/adamson2016/GSE90546_RAW.tar` | 988MB | — | — | — |
| Papalexi 2021 原始 tar | `data/external/papalexi2021/GSE153056_RAW.tar` | 128MB | 20,729（手稿口径） | — | — |
| Frangieh 2021 SCP1064 | `D:\...\Perturb-CITE-Seq\` + `data/external/frangieh2021/SCP1064/` | 7.1GB CSV.gz | 218,331（手稿口径） | metadata 有 sgRNA 列 | — |
| scGPT 权重 | `data/scgpt/best_model.pt` + vocab.json | 205MB | — | — | 手稿: sha256 6cb5d451… |
| Lingshu 嵌入 | `data/lingshu/gene_embeddings.npz` | — | 18,036 × 5,120 | — | — |

### 2.2 手稿声明数字 vs 实检

| 声明 | 实检 | 判定 |
|---|---|---|
| 2,058 扰动 | obs.gene nunique = 2,058 ✓ | ✅ |
| 10,691 NT 对照 | obs 非扰动计数 = 10,691 ✓ | ✅ |
| 1,300 可分析扰动（≥100 细胞） | tail_table.csv = 1,300 行全部 n_cells≥100 ✓；但 h5ad 侧 gene 计 ≥100 细胞 = **1,299** | ⚠️ 差 1，见 known_issues #03 |
| 48 批（report 01 提到） | obs.batch nunique = 48 ✓；NT 每批 116–281（mean 222.7） | ✅ |
| guide 身份 | K562 essential/gwps/Dixit 有 guide_id（2,273 个唯一 guide，中位 1 guide/基因）；RPE1/Norman/Adamson/Papalexi 无 | ⚠️ Module 07 仅 K562/gwps/Dixit 可做 guide 层 |
| MD5 两处 | 实算一致 ✓ | ✅ |
| 周期校正后隐藏风险 | 手稿正文"49 of 71 remain"；表格 Table_hidden_risk_after_cycle_adjust.csv = **57 行**（其中 49 行与原 71 重叠） | ⚠️ 两者口径不同，见 known_issues #02 |
| 原稿 AUROC（KNN 0.90 / GNN 0.95 / GEARS 0.54 / scGPT 静 0.65 / 条 0.49 / Lingshu 0.68） | 与手稿 Results 文字一致（待复算，非验收目标） | ⏳ 待 Module 05 复核 |

## 3. 代码资产审计

- `src/` 共 **36 个脚本**：s61–s95（35 个）+ `_md2docx.py`；全部有中文 docstring。
- 阶段映射：s61 评分 → s62/63 尾部+隐藏风险+图谱 → s64 严重签名 → s65 跨数据集（RPE1/Norman）→ s67a/b 基线与 GNN → s68a/b scGPT 静态/条件 → s69/69b Adamson → s70 Papalexi → s71 周期混杂 → s72 GEARS 嵌入 → s73 Lingshu 嵌入 → s74 查询服务 → s75 预警报告 → s76/91/95 图件 → s78 投稿打包 → s79 Frangieh 镶嵌 → s80 跨细胞系预测 → s81/81b/c/d 15-sgRNA 面板 → s82 harmonized h5ad 管线 → s83/84 外部基因矩阵/汇总 → s85/86 gwps 评分+隐藏风险 → s87/88/88b PPRC1 深度 → s89/90/92 稿件编辑 → s93/94 Colab 演示包。
- **github_repo/src 仅含 s61–s78**（缺 s79–s95）；github_repo/atlas 缺 gwps/adamson/frangieh/panel15/pprc1 表。**公开仓库滞后于本地**，投稿返修前须补推。
- 依赖声明：github_repo/requirements.txt 仅 8 行（numpy/scipy/anndata/pandas/torch/scikit-learn/matplotlib/h5py）——无版本钉定，无 R 依赖（本地无 R，全 Python 实现）。
- s62 引用外部参考库 `D:\虚拟细胞\offtarget\refdb\conditions_meta.csv`（n_DEG 来自论文二参考库）——外部依赖已核实存在。

## 4. 环境审计

| 环境 | 版本 | 可用性 |
|---|---|---|
| 本地 Python | 3.11.9；anndata 0.12.19 / scipy 1.17.1 / numpy 2.4.6 / sklearn 1.9.0 / pandas 2.3.3 / scanpy 1.11.5 / torch 2.12.1+cpu | ✅ 元数据级审计已用 |
| 本地 R | **不存在** | ⚠️ 全部分析已 Python 化；如 Module 需要 R（如 meta-analysis 包），改 GPU 或 Python 实现 |
| GPU 实例 | 5090 32GB；host autodl-container-11b84db1d2；conda env **vcell**（Python 3.10.22，torch 2.7.1+cu128，anndata 0.11.4，scanpy 1.11.5） | ✅ 分析环境就绪；数据盘 100GB 已用 83%（18GB 空闲，大任务注意） |
| GPU 上既有资产 | `_incoming/tailrisk_src`（s61–s68 旧副本）、`gears_p5`（GEARS 训练数据）、`lingshu_audit`（Lingshu 仓库+权重）、`_incoming/offtarget`（s40–s45）、norman/rpe1 数据 | ✅ 复用 |
| SSH | `ssh -p 43253 root@connect.westd.seetacloud.com`（密码认证；本机用 paramiko 5.1.0 打通） | ✅ |

## 5. 结果资产审计（results/ 50 文件）

- 核心表：tail_table.csv（1,300 条件）、tail_atlas.csv、hidden_risk_genes.csv（71）、hidden_risk_after_cycle_adjust.csv（57）、severe_signature.csv、dose_response.csv（1,160）、enrichment_hidden.csv。
- 跨数据集：rpe1_*、norman_*、papalexi_*、adamson_growth/upr_*、dixit2016_*、frangieh_mosaic.csv、gwps_tail_table_with_ndeg.csv、gwps_hidden_risk.csv（142）、external_gene_matrix.csv、external_datasets_summary.csv、p0_crossline*.csv。
- 模型预测：s67a_baselines.npz、s67b_gnn_preds.npz、s68a_scgpt_preds.npz、s68b_cond_preds.npz、gears_gene_order.npy；**gears/lingshu 预测值未见独立 npz**（投稿包 source_data 里有 Fig5_s72_gears_preds.npz / Fig5_s73_lingshu_preds.npz → 位于 D 盘投稿包，未同步回 results/）。
- 逐细胞打分：percell_scores.npz（327MB）、rpe1_/norman_/frangieh_percell.npz。
- PPRC1：pprc1_deep_summary.csv、pprc1_gsea.csv、pprc1_module_d.csv、pprc1_gwps_module_d.csv、pprc1_gwps_validation.csv、pprc1_severe_vs_norm_genes.csv。
- 面板：panel15_validation_table.csv、reports/10_sgRNA面板独立验证报告.md。

## 6. 投稿与发布状态审计

| 事项 | 状态 |
|---|---|
| 手稿 v0.8（07/08 稿） | ✅ 2026-12-20 定稿（NC 版 4,827 词 + 22 文献 + 7 主图 3 补图；bioRxiv 版同内容） |
| Zenodo v1.1 | ✅ 已发布，DOI 10.5281/zenodo.25455801 |
| GitHub 仓库 | ✅ 已公开（haibaozhu2-coder/tailrisk-cell，4 commits，175+ 文件）但**滞后**（缺 s79–s95 与 v1.1 表） |
| bioRxiv 投稿 | ⏸ 用户待操作（99_暂停状态.md；2026-12-20 起等指令） |
| NC 投稿 | ⏸ 待 bioRxiv 预印本 DOI 后投 |
| 审稿人名单 | 缺（清单 14 标注待用户提供） |

## 7. 可重复性差距评估（详见 reproducibility_report.md）

| 等级 | 内容 |
|---|---|
| ✅ 可直接复跑 | s61–s68（README 已给命令）；s69–s73、s79–s88 依赖本机数据+GPU 权重，脚本在 |
| ⚠️ 需补前置 | s69b（SCP31 文件）、s70（Papalexi 须先解 tar）、s79（Frangieh 须用 D 盘 Perturb-CITE-Seq）、s72（GEARS model.pt 在 D 盘旧项目）、s73（Lingshu 权重在 GPU） |
| ❌ 缺失 | CellOT 调整实验（手稿 Methods 提到"tail-weighted stochastic CellOT"，**无对应脚本**）；Fig5_s72/s73 预测 npz 的生成脚本 s72/s73 在（✅），但 CellOT 变体不在 |
| ⚠️ 环境漂移 | 本地 numpy 2.4.6 vs GPU 2.2.6、anndata 0.12 vs 0.11——跨环境复跑须钉版本 |

## 8. 与 Master Prompt 十模块的差距矩阵（审计核心输出）

| 模块 | 已有资产 | 差距（新工作） |
|---|---|---|
| 00 审计 | 本报告 | ✅ 本轮完成 |
| 01 尾部评分 | s61/s62（max\|z\| + 95/99 阈值 + 二项 z） | ❌ 缺：Tail97.5、ES 尾强、超额风险/相对风险、负担 B=T×ES、robust multivariate distance、control-calibrated latent distance、adverse-state score 五种方法的平行比较；beta-binomial/分层模型 CI；guide/重复层 bootstrap；经验零分布；BH-FDR；样本量匹配下采样；阴性伪扰动；效力分析；逐批次标准化稳健性（report 01 已自列） |
| 02 均值尾部解耦 | s62/63（n_DEG×rate95、dose-response） | ❌ 缺：mean abs LFC/pseudobulk L2/平均通路扰动/latent centroid distance 平行比较；Spearman 之外的非线性关联；均值匹配基因对；细胞数/敲低效率匹配；条件尾部残差；隐藏风险稳定性（阈值敏感性）；MDE 最小可检测效应 |
| 03 独立生物学验证 | s64 严重签名 + s71 周期校正 + enrichment（Fisher） | ❌ 缺：leave-one-pathway-family-out；发现/验证基因集拆分；TF 活性验证；FDR 富集（现为原始 p）；外部不良状态参考映射；独立蛋白表型验证（可用的部分）；"同一特征定义并验证"的循环论证审计 |
| 04 跨数据集复现 | s65/s69/69b/s70/s79/s82/s85/s86（RPE1/Norman/Papalexi/Adamson/Dixit/Frangieh/gwps） | ⚠️ 半缺：现象/基因/通路/状态分层报告未体系化；效应量 meta-analysis、异质性 I²、leave-one-dataset-out 缺；统一预处理文档缺；"低效力=不可判定"标注已部分做到 |
| 05 虚拟细胞公平评价 | s67a/b、s68a/b、s72、s73（GNN/kNN/scGPT 静/条/GEARS/Lingshu 嵌入 + 全局均值基线） | ❌ 缺：任务 A–D 四象限的显式区分；基线不全（random embedding、基础基因表达、GO features、Ridge、MLP）；实验 5.3/5.5/5.7 部分缺；5.8 预训练重叠审计完全缺（scGPT 语料是否含 Replogle 待查）；分布输出模型限制声明需显式化 |
| 06 实测图谱检索验证 | s67a/s80（kNN 迁移 + K562→RPE1 跨细胞系 p0_crossline） | ❌ 缺：Level 1 独立细胞拆分 / Level 2 独立 guide / Level 3 独立批次或实验室的正式四层验证；消融（GO/检索/实测 LFC/预训练嵌入/功能近邻/随机近邻）；检索距离敏感性；预测不确定性与适用域；校准曲线 |
| 07 Guide 层风险 | **无** | ❌ 全新：guide_manifest（K562 2,273 guide、中位 1/基因——多 guide 基因子集可做组内比较）；guide 层尾部率/强度；同基因不同 guide 一致性；敲低效率/UMI/批次协变量控制；脱靶负担关联（现有潜在脱靶证据） |
| 08 独立增量价值 | s75/s81/s81b（15-sgRNA 面板，定性分层） | ❌ 缺：M1–M4 模型阶梯（序列→+平均→+尾部→+全部）；独立公共表型标签（DepMap fitness/增殖/凋亡）；ΔAUROC/ΔAUPRC 配对检验；风险重分类 NRI；校准；precision/recall@K |
| 09 证据分级风险报告 | s74（L1–L4 服务分级） | ⚠️ 半缺：E0–E4 五级证据体系需重构；risk_atlas.tsv 未建；schema/示例报告缺；多潜在位点联合效应声明缺 |
| 图件 | 13 张 PNG（fig1a–1d、2–7、S1–S3） | ❌ 缺：PDF/SVG 矢量版；逐 panel source data（仅 Fig1/2/5/6/S1 有）；8 主图结构需重组（Fig1 框架校准 / Fig2 解耦图谱 / Fig3 生物学 / Fig4 跨数据集 / Fig5 模型比较 / Fig6 检索验证 / Fig7 guide 异质性 / Fig8 增量价值+分级） |
| 论文 | v0.8（7 主图 3 补图、22 文献） | ❌ 缺：按新主线重构（Abstract/Introduction/Results/Discussion/Methods 对应 H1–H4 与 E1–E4）；文献查新（Ahlmann-Eltze 2025 等已含，需 WebSearch 复核全部 DOI/PMID） |

## 9. 结论与下一步（2026-12-26 更新：Gate 0 已通过）

1. **Gate 0 通过**：s61（子集逐位一致）+ s62/s63/s64/s71（全量逐行精确复现）冒烟完成（详见 smoke_gate0_report.md）；三处手稿数字已裁决（K01 57/49 双口径、K02 1,299+对照行、K28 305 通路）；环境锁定文件已落盘；github_repo 已本地补齐 s79–s95+v1.1 表并提交（推送待用户确认）；CellOT 缺口、guide 可行域确认、s65/s67/s68 复验按计划归入 Module 04/05/06。
2. 下一动作 = **Module 01（五评分方法矩阵 + beta-binomial CI + 负伪扰动 + BH-FDR）**，属长时计算，按计划经用户明示启动。
3. 全部重计算走 GPU（vcell 环境，5090）；本地只做轻量文件/元数据操作；长时计算按用户指令逐模块启动。
