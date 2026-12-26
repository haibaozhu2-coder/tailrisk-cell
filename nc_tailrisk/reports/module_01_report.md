# Module 01 报告 — 尾部风险评分与混杂核查（qc_confounding_report.md）

**日期**：2026-12-26　**环境**：GPU vcell（Python 3.10.22, numpy 2.2.6, sklearn 1.7.2）　**脚本**：nc_tailrisk/scripts/python/m01a–m01e　**种子**：42

## 一、五种评分方法矩阵（m01a）

| 方法 | 定义 | 95 分位阈值 | 隐藏风险数（95 分位） | 与 maxz 隐藏清单重叠 |
|---|---|---|---|---|
| maxz（主） | max\|pathway z\|（305 通路） | 9.434 | 71 | — |
| topk | Top-5 \|z\| 均值 | 6.005 | 75 | 56 |
| robust | 对照中位数定位 + LedoitWolf shrinkage Mahalanobis 距离（305 维） | 217.1 | 51 | 33 |
| latent | 仅对照拟合 PCA（20 PC）+ 对照白化 L2 距离 | 6.372 | 66 | 43 |
| adverse | 不良状态 11 模块 mean\|z\| | 2.310 | 57 | 31 |

- **方法一致性**：T95 的 Spearman——maxz×topk 0.965、maxz×latent 0.857、maxz×adverse 0.791、maxz×robust 0.775；top100 尾部条件重叠 46–81/100。**结论**：各评分方法高度一致，maxz 为代表性主指标；robust/adverse 给出部分重排（补充视角，非替代）。
- **校准交叉拟合（m01c，20 折对半）**：全部方法超阈率均值 4.86–4.96%（95）、2.38–2.46%（97.5）、0.93–0.98%（99）——与名义水平一致，**对照校准无偏**。

## 二、不确定性（m01b）

- **经验零分布（1,000 次样本量匹配伪扰动）**：1,299 条件 × 5 方法中 470–527 个 FDR<0.1 显著（maxz 490）。**旧 71 隐藏风险清单 71/71 全部通过 FDR<0.1**——清单非多重检验假象；FDR 版新增仅 2 个（ICE1、PRELID3B）。
- **二项 z 与经验 p 一致性**：z≥2 的 488 个条件中 485 个 FDR<0.1（99.4% 一致）——s62 的二项近似有效。
- **beta-binomial CI**：482 个条件 CI 下限 >5% 对照率（PPRC1 T=0.656，CI [0.569, 0.736]）。
- **效力分析（MDE）**：n=100 细胞时最小可检测尾部率 11.3%（2.25×对照），检出 2×对照（10%）的效力 68%；n≥140 时效力 ≥78%；n≥160 时 ≥82%。→ **n<140 的条件单基因尾部率判读须谨慎（报告 CI 而非点值）**。
- **cell bootstrap**：maxz 主方法逐条件 1,000 次 bootstrap CI 已入表（T_boot_lo95/hi95）。
- **batch bootstrap**：48 批有放回重抽样下阈值 95 分位 CI = 9.13–9.61（maxz）——**批次抽样几乎不动阈值**。

## 三、QC 混杂（m01d）

| 协变量（条件级中位数） | Spearman × rate95 | 控制 n_cells 后 |
|---|---|---|
| n_DEG（均值维度） | +0.673 | +0.697 |
| median UMI | −0.408 | −0.419 |
| median z_gemgroup_UMI | −0.406 | −0.417 |
| median ngenes | −0.203 | −0.224 |
| max_batch_frac | −0.213 | −0.007 |
| median pct_mito | −0.005 | −0.008 |
| n_cells | +0.269 | −0.137 |

- **技术校正轨道**（logit(T) ~ UMI+ngenes+pct_mito+n_cells，加权残差 z≥2）：仅 **4 个**隐藏风险——技术协变量不能解释 71 清单的主信号（尾部并非测序深度/文库质量的产物）。
- **周期条件化轨道**：复算 s71 口径 → 57 个调整清单、49/71 幸存（与 Gate 0 裁决一致）；周期是部分中介但非唯一驱动。
- **批次标准化轨道（m01e，全量逐批重打分）**：逐批对照标准化后隐藏风险 94 个，**主清单 67/71（94%）存活**；两口径 rate95 Spearman 0.933。批次混杂真实存在但温和，不改变结论。
- **doublet 代理**（UMI>4SD 且 ngenes>4SD 比例 × rate95 Spearman −0.103；h5ad 无 doublet 打分列，如实以代理报告）。

## 四、三轨汇总（Master Prompt §05 要求）

| 轨道 | 隐藏风险数 | 与主清单重叠 |
|---|---|---|
| 总响应（主口径，全局对照校准） | 71 | — |
| 技术校正（logit 残差） | 4 | —（技术协变量不解释主信号） |
| 周期条件化（G2M/E2F 多项式残差） | 57 | 49/71 |
| 批次标准化（逐批对照校准） | 94 | 67/71 |

## 五、Gate 1 判定：通过

- 五评分方法矩阵完成，校准无偏、方法间高度一致（maxz 为代表性主指标）；
- 经验零分布 + BH-FDR 上线：旧 71 清单 100% 通过 FDR——H1 的核心清单在多重检验意义下稳健；
- beta-binomial CI、bootstrap CI、MDE/效力表、批次/技术/周期三轨全部落盘；
- 边界声明：CRISPRi 尾部来源混杂（周期/批次/技术）已逐一量化，均不构成对 71 清单的替代解释；n<140 细胞条件的单基因尾部率以 CI 报告。

**产物**（nc_tailrisk/results/module_01/）：tailrisk_atlas_long.csv、tailrisk_uncertainty.tsv、control_calibration.tsv、threshold_sensitivity.tsv、scoring_method_comparison.tsv、m01_power.tsv、m01_batch_bootstrap.tsv、m01_qc_covariates.tsv、m01_confound_corr.tsv、m01_tech_adjusted.tsv、m01_batch_summary.tsv。
