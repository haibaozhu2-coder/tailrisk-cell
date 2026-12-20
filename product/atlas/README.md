# TailRisk-Atlas 数据包（v1.0，2026-12-18）

双轨扰动图谱：每个基因的**均值档案**（伪bulk n_DEG）× **尾部档案**（严重细胞占比/强度）。
来源：Replogle 2022 K562 essential（310,385 细胞；MD5 d8cba175… = Dataverse 官方）。

## 表结构（schema）

### tail_atlas.csv（主表，1,300 行）
| 字段 | 含义 |
|---|---|
| gene | 扰动基因（symbol） |
| n_cells | 该条件细胞数 |
| mean_dim_nDEG | 伪bulk 差异基因数（K562 库实测，-1=未覆盖） |
| tail_rate95 / tail_rate99 | 逐细胞严重评分超对照 95/99 分位的细胞占比（对照自身 5.0%/1.0%） |
| tail_strength95 | 尾部细胞严重评分中位数 |
| mean_maxz / mean_ndam | 平均严重度 / 平均损伤通路计数（\|z\|>3） |
| power_tier | main（≥500 细胞）/ low |
| hidden_risk | YES = 隐藏风险（n_DEG≤100 且尾部≥2×对照且二项 z≥2） |

### hidden_risk_genes.csv（71 行）
隐藏风险基因清单（同 tail_atlas 字段）。

### hidden_risk_after_cycle_adjust.csv（57 行）
细胞周期混杂排除（G2M/E2F 多项式回归残差）后仍通过的清单（与原始清单重叠 49/71）。

### severe_signature.csv（60 行）
严重状态签名：严重细胞（>99 分位）vs 其余细胞的通路 Cohen's d。

### rpe1_tail_table.csv / norman_tail_table.csv / papalexi_tail_table.csv
跨数据集复现表（RPE1=Replogle 2022 独立细胞系；Norman=覆盖不足如实分层；
Papalexi=独立实验室 eccite-seq）。

### dose_response.csv / enrichment_hidden.csv
|self-KD| vs 尾部占比（Spearman −0.204, p=2.2e-12）；隐藏风险基因功能富集（Fisher）。

## 查询服务与预警报告（见 ../src）

```
python -X utf8 src/s74_tail_service.py        # 服务构建（部署版 GNN 训练，产物缓存 product/gnn_deploy.pt）
python -X utf8 src/s75_warning_report.py --spacer <20nt>   # sgRNA 预警报告（product/reports/）
```

查询返回：mode ∈ {measured, knn, gnn, unavailable}；tier ∈ {高, 中, 低, 不可评估}；
预警逻辑：n_DEG≥100 且尾部高 → ⚠ 高危；隐藏风险基因 → ⚠ 均值温和尾部重。

## 口径与边界（引用本文时请遵循）
- 阈值：对照 95/99 分位（9.434/14.125；周期调整后 3.128/7.226）；
- 预测引擎留出验证：kNN AUROC 0.904；GNN+检索 AUROC 0.950（5 折，种子 42）；
- 四家预训练模型嵌入对照：GEARS 0.074 / scGPT 0.227 / scGPT-cond 0.010 /
  Lingshu 0.265（AUROC 0.538/0.652/0.494/0.683）；
- 本图谱为风险排序与机制线索，不构成监管级安全结论。
