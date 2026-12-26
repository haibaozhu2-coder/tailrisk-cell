# Module 00 可重复性评估报告（Reproducibility Report）

**日期**：2026-12-26

## 1. 分级总览

| 等级 | 资产 | 判定依据 |
|---|---|---|
| **R1 可直接复跑（高置信）** | s61–s68、s71、s74–s76、s80–s84、s86–s95 | 脚本+输入+输出全在本机；README 已给复跑命令；无外部下载依赖（除 s62 的 refdb、s42 的 hg38 在 D:\虚拟细胞\offtarget\） |
| **R2 可复跑但需前置步骤（中置信）** | s69b（SCP31 文件在 D 盘）、s70（先解 GSE153056_RAW.tar）、s72（定位旧项目 GEARS model.pt）、s73（Lingshu 嵌入本机有）、s79（Frangieh 用 D 盘 Perturb-CITE-Seq）、s85（gwps 8.8GB，长时） | 输入在但分散于 C/D 盘与 GPU；复跑手册须写清路径 |
| **R3 不可复现（缺口）** | CellOT 调整实验（手稿 Methods 提及，无脚本）；Fig5_s72/s73 npz 未落盘 results/（可经 s72/s73 重生成）；周期校正 49/57 与 1300/1299 两处数字冲突的原口径 | 见 known_issues K01/K02/K04 |
| **R4 环境级风险** | 本地与 GPU 版本漂移（numpy 2.4.6 vs 2.2.6；anndata 0.12 vs 0.11；torch cpu vs cu128）；requirements.txt 未钉版本 | K22；Module 00 动作：环境锁定文件 |

## 2. 随机种子与划分审计

| 项 | 状态 | 依据 |
|---|---|---|
| 5 折基因划分 seed=42 | ✅ 手稿 Methods 声明；s67a/b、s68a/b 同协议 | 需在复现中确认各脚本内 seed 一致性 |
| GNN inductive folds（测试边移除） | ✅ 手稿 Methods 声明 | 复现时核验 |
| GEARS 正式训练 seed=11 | ⚠️ 来自 s72 docstring（旧项目） | Module 05 复用或重训须记录 |
| 部署模型 vs CV 报告值 | ✅ 手稿已区分（"deployment model retrained on all data; CV figures reported"） | 复现时保持该区分 |

## 3. 数据版本与校验

- K562 essential / gwps 两个主数据 MD5 已实测一致（d8cba175… / 13db594f…）✅
- scGPT 权重 sha256 6cb5d451…（手稿声明）——待 Module 05 实测钉定
- harmonized h5ad（Adamson/Dixit）：手稿称 MD5 对 Zenodo 7041849 记录核验过——待复现时补录实际值
- Norman/RPE1/Papalexi/Frangieh 无校验值记录——Module 04 前补算

## 4. 训练/测试依赖审计（泄漏面）

| 泄漏面 | 现状 | Module 05/06 动作 |
|---|---|---|
| 同细胞特征与标签依赖 | 尾部标签（rate95）与 LFC 签名特征来自同一批细胞——kNN/GNN 在基因间迁移，不直接泄漏，但未形式化证明 | Level 1 独立细胞拆分检验（标签细胞 ≠ 特征细胞） |
| 预训练重叠 | scGPT-human 预训练语料是否含 Replogle 2022 K562 **未审计** | 实验 5.8：语料清单审计 + 重叠评估 + 阳性对照（5.6） |
| 检索近邻泄漏 | kNN 用 train-only 近邻（手稿声明）——需代码级复核 | Module 06 代码复核 + 随机近邻消融 |
| 阈值校准泄漏 | 对照阈值由全体 NT 推导后用于同批细胞——尾部率与阈值同源，属既定设计（对照校准），非泄漏，但须报告 | Module 01 交叉拟合阈值敏感性（threshold_sensitivity.tsv） |

## 5. 复现缺口清单（按模块）

- **Module 00**：两处数字冲突裁决（K01/K02）；github_repo 补推（K05）；环境锁定（K22）；垃圾文件清理（K19）。
- **Module 01**：五评分方法矩阵、beta-binomial CI、负伪扰动、BH-FDR、批次稳健性、效力分析（K06–K08）。
- **Module 02**：匹配基因对、条件残差、稳定性、MDE（K09）。
- **Module 03**：FDR 富集、leave-one-family-out、TF 活性、发现/验证拆分（K10）。
- **Module 04**：meta-analysis/异质性/leave-one-dataset-out；Papalexi 映射质量（K21）；校验值补录。
- **Module 05**：任务 A–D 矩阵、公平基线、5.3/5.5/5.7/5.8、CellOT 缺口（K04/K11/K12）。
- **Module 06**：四层验证、消融、校准、适用域（K13）。
- **Module 07**：全新（K14）。
- **Module 08**：M1–M4、独立标签、ΔAUROC（K15）。
- **Module 09**：E0–E4、risk_atlas、schema（K16）。
- **图件/手稿**：矢量重绘、source data 全 panel、8 图重组、文献查新（K17）。

## 6. 判定

**Gate 0：条件通过。** 核心链路（评分→尾部→隐藏风险→签名→跨数据集→模型对照→检索→面板）已可复跑且数字可追溯；不通过项 = 缺失的 CellOT 脚本、两处数字冲突、公开仓库滞后、guide 层与统计严谨性空白。上述全部已列入 analysis_plan.yaml 与分阶段任务清单，不阻塞 Module 01 启动，但 **K01/K02 必须在任何新数字进入手稿前裁决**。
