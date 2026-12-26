# 分析依赖图（Analysis Dependency Graph）

```mermaid
graph TD
  RAW["原始数据（只读）<br/>K562 ess/gwps · RPE1 · Norman · Papalexi · Adamson · Dixit · Frangieh"]
  REF["参考库 refdb（n_DEG 均值维度）<br/>D:\\虚拟细胞\\offtarget\\refdb"]
  GSET["通路集合（Hallmark 50 + KEGG-medicus ~180）"]
  S61["M01 逐细胞评分<br/>percell_scores.npz"]
  S62["M01/M02 尾部指标 + 隐藏风险 71<br/>tail_table / hidden_risk"]
  S63["M02/M03 富集 + 图谱 + 剂量反应"]
  S64["M03 严重状态签名"]
  S71["M03 周期校正（调整阈值/清单 57）"]
  S65["M04 RPE1/Norman"]
  S69["M04 Adamson/Dixit harmonized"]
  S70["M04 Papalexi"]
  S79["M04 Frangieh 镶嵌"]
  S85["M04 gwps 全基因组评分"]
  S86["M04 gwps 隐藏风险 142"]
  S87["M03 PPRC1 深度"]
  S88["M04 PPRC1 gwps 验证"]
  S67A["M05/06 基线（全局均值 + kNN 检索）"]
  S67B["M05/06 GNN 尾部头 + 检索"]
  S68A["M05 scGPT 静态嵌入"]
  S68B["M05 scGPT 条件嵌入"]
  S72["M05 GEARS 嵌入"]
  S73["M05 Lingshu 嵌入"]
  S80["M06 跨细胞系预测 p0"]
  S74["M09 查询服务 L1-L4"]
  S75["M08 预警报告（扫描+映射+尾部）"]
  S81["M08 15-sgRNA 面板"]
  MS["手稿 v0.8 → v1.0 重构"]
  RAW --> S61 --> S62 --> S63
  GSET --> S61
  REF --> S62
  S62 --> S71
  S61 --> S64
  S62 --> S67A --> S67B
  S62 --> S68A --> S68B
  S62 --> S72
  S62 --> S73
  RAW --> S65 & S69 & S70 & S79 & S85
  S85 --> S86
  S62 --> S87 --> S88
  S61 --> S80
  S63 --> S74
  S74 --> S75
  S75 --> S81
  S63 & S64 & S65 & S69 & S70 & S79 & S86 & S87 & S88 & S67B & S68A & S68B & S72 & S73 & S80 & S81 --> MS

  subgraph NEW["nc_tailrisk 新增（本计划）"]
    N1["M01+ 五评分方法/不确定性/负伪扰动/BH-FDR"]
    N2["M02+ 匹配基因对/稳定性/MDE"]
    N3["M03+ FDR 富集/LOFO/发现验证拆分/TF"]
    N4["M04+ meta/异质性/leave-one-dataset-out"]
    N5["M05+ 任务A-D/公平基线/5.3-5.8"]
    N6["M06+ 四层验证/消融/校准"]
    N7["M07 guide 层（新）"]
    N8["M08+ M1-M4/ΔAUROC/独立表型"]
    N9["M09+ E0-E4/risk_atlas/schema"]
  end
  S61 -.扩展.-> N1
  S62 -.扩展.-> N2
  S64 -.扩展.-> N3
  S65 -.扩展.-> N4
  S67A -.扩展.-> N5
  S67B -.扩展.-> N6
  RAW -.guide_id.-> N7
  S81 -.扩展.-> N8
  S74 -.扩展.-> N9
  N1 & N2 & N3 & N4 & N5 & N6 & N7 & N8 & N9 --> MS
```

## 依赖要点

1. **总入口**：Module 01 的 percell 打分（s61 口径）是几乎所有下游模块的共同输入；升级评分方法矩阵时须保持 s61 产物不变、新方法落新文件（原始结果只读原则）。
2. **均值维度**（n_DEG）依赖外部 refdb（论文二参考库 2,945 条件），不在本工程内重算——Module 02 需把它当外部输入审计其版本。
3. **Module 05/06 共享划分**：所有预测臂（基线/GNN/scGPT/GEARS/Lingshu/新增 Ridge/MLP）必须使用同一 5 折基因划分（seed 42）与同一标签集（1,296 签名覆盖条件），否则不可比（K24）。
4. **Module 07 新链路**：guide_id 只在 Replogle K562 ess/gwps 与 Dixit 可用；RPE1/Norman/Adamson/Papalexi 无 guide 身份 → 定位为 gene-level functional reference（Master Prompt §11 边界）。
5. **Module 08 依赖**：序列风险（M1）来自 s42 扫描管线（D:\虚拟细胞\offtarget），平均功能风险来自 refdb，尾部风险来自本工程——三源合流前须核对基因组版本（hg38 no-alt）与基因 ID 映射一致性。
6. **Gate 顺序**：每模块产出落 `nc_tailrisk/results/module_XX/`，通过本模块 Gate 检查（见 analysis_plan.yaml gates）才进入下一依赖方。
