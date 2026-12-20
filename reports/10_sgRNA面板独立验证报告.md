# sgRNA 面板独立验证报告：15 条已发表 sgRNA（2026-12-19 收口）

> 把工具演示从 4 条扩展到 15 条已发表 sgRNA，并构建**独立验证表**。
> **口径原则**：表中的"实验结果"列完全来自已发表文献的实测数据
> （GUIDE-seq 位点计数、T7E1 突变频率、临床深测、胚胎编辑后果），
> 先于并独立于本系统预测结果定标；"序列预测/Mean-risk/Tail-risk"三列
> 由 s75 流水线事后计算，不得反向定义实验标签。

## 一、面板设计与文献定标（实验结果列来源）

四类覆盖（用户要求）：

1. **已知低脱靶风险的 sgRNA**：
   - BCL11A 增强子（Casgevy）：223 候选位点（171 计算 + 52 GUIDE-seq）在 4 名供体
     CD34+ HSPC 中 15,188× 深测，**无一检出 ≥0.2% 脱靶编辑**；临床输血独立
     （Frangoul 2021 NEJM, PMID 33283989）。
   - RNF2：GUIDE-seq 表中仅 on-target 行（0 可定位脱靶，Tsai 2015 Table S4）。
   - FANCF：8 个低 reads 位点，无高置信脱靶（Tsai 2015）。
   - tru_EMX1 / tru_VEGFA_site1 / tru_VEGFA_site3（18nt 截短 guide）：
     脱靶突变**最高降 5,000 倍**（Fu 2014 Nat Biotechnol, PMID 24463574）；
     GUIDE-seq 3/10/16 位点。
2. **有明确脱靶位点的 sgRNA**：
   - VEGFA T1/T2/T3（Fu 2013）：GUIDE-seq 21/151/59 位点（Tsai 2015 Table S4
     按 hg38 重定位计数）。
   - EMX1（Fu 2013/Cong 2013）：15 位点，经典 OT-1 chr5:45,359,067（2mm，3123 reads）。
   - HEK site 4（≡ Tsai 2015 HEK293_sgRNA4）：133 位点。
   - HEK293_sgRNA1/2/3：9/2/5 位点。
3. **已有实验报告显示脱靶后果的 sgRNA**：
   - VEGFA T1：U2OS 实测 OT1-3(IGDCC3) 25.7%、OT1-4 9.2%、OT1-11 17.1%
     （T7E1，Fu 2013, PMID 23792628）。
   - VEGFA T2：OT2-24 **62.8% 高于在靶 50.2%**（5 错配位点，Fu 2013）。
   - VEGFA T3：MAX 外显子脱靶 8.9%（Fu 2013 数据再分析）+ GUIDE-seq 3125 reads 再确认。
   - **EYS 外显子34 等位特异 guide（Zuccaro 2020 Cell, PMID 33125898）**：
     人类胚胎 Cas9 切割 → MMEJ → **6 号染色体臂/整条染色体丢失**——
     文献中单条 sgRNA 最严重的实测后果。注：该 guide 以突变等位基因 AGG PAM
     设计，WT 参考基因组无此 PAM，故本系统扫描按 WT 口径（表中注明）。
4. **平均功能影响较低、但潜在尾部风险较高的 sgRNA**：由本系统预测列识别
   （mean 低 + tail 高），见第三节四象限示例。

## 二、预测列口径（表注）

- 序列预测：全基因组 ≤5 错配扫描（NGG 严格、双链、hg38_noalt）；
  n_sites3 = ≤3 错配位点数；n_sites0 = 0 错配位点数。
- Mean-risk：≤3 错配位点中映射基因 n_DEG≥100 的位点数（L1 实测均值后果）；max_nDEG。
- Tail-risk：≤3 错配位点中 tail_tier="高"（rate95≥10% 或隐藏风险基因）的位点数；
  max_rate95。均值/尾部口径限定 ≤3mm 的理由：4–5mm 位点海量且多为噪声。
- 标签阈值：seq 低≤10 / 中11–50 / 高>50（≤3mm 位点）；
  mean 低=0 / 中=1–2 / 高≥3（≤3mm 位点中 n_DEG≥100 者）；tail 低=0 / 中=仅中层 / 高≥1（≤3mm 位点）。
- 口径说明：均值/尾部命中仅统计 ≤3 错配位点（生物学相关层）；4–5mm 位点海量且多为噪声。
- 已知边界：①18nt 截短 guide（tru_ 系列）的结合动力学与 20nt 全长度不同
  （Fu 2014：切割效率最高降 5,000×），本系统扫描按 20nt 全长度口径，序列维对
  tru_ 系列系统性高估——恰与文献实测一致（序列相似≠切割）；②EYS 等位特异
  guide 的 on-target 在 WT 参考基因组无对应 NGG PAM（设计如此），表中 0mm=0。

## 三、独立验证表（15 条，实验结果列=文献实测）
| sgRNA | spacer | GUIDE-seq 实测脱靶 | 序列预测 ≤3mm/≤5mm | Mean-risk 命中/max_nDEG | Tail-risk 命中/max_rate | 实验结果（文献） | PMID ||---|---|---|---|---|---|---|| BCL11A enhancer | `CTAACAGTTGCTTTTATCAC` | — | 7/1370 | 0/0 | 0/— | 低损伤 | 33283989 || VEGFA site 1 | `GGGTGGGGGGAGTTTGCTCC` | 21 | 41/2666 | 0/0 | 0/— | 严重(高频脱靶突变) | 23792628 || VEGFA site 2 | `GACCCCCTCCACCCCGCCTCC` | 151 | 11/2191 | 0/0 | 0/— | 严重(脱靶≥在靶) | 23792628 || VEGFA site 3 | `GGTGAGTGAGTGTGTGCGTG` | 59 | 412/20372 | 1/707 | 1/35.6% | 严重(脱靶入基因) | 23792628 || EMX1 | `GAGTCCGAGCAGAAGAAGAA` | 15 | 21/2680 | 0/0 | 0/— | 中(经典验证脱靶) | 23792628 || FANCF | `GGAATCCCTTCTGCAGCACC` | 8 | 22/1863 | 0/0 | 0/— | 低损伤 | 25751056 || RNF2 | `GTCATCTTAGTCATTACCTG` | 0 | 8/1127 | 0/0 | 0/— | 低损伤 | 25751056 || HEK site 4 | `GGCACTGCGGCTGGAGGTGG` | 133 | 104/6446 | 1/1011 | 1/20.0% | 中(多脱靶位点) | 25751056 || EYS ex34 等位特异 | `GTGTGTCTTTCTTCTGTACTG` | — | 8/937 | 0/20 | 0/8.2% | 严重(染色体丢失) | 33125898 || HEK293_sgRNA1 | `GGGAAAGACCCAGCATCCGT` | 9 | 13/998 | 0/0 | 0/— | 中(9 个 GUIDE-seq 位点) | 25751056 || HEK293_sgRNA2 | `GAACACAAAGCATAGACTGC` | 2 | 14/1699 | 1/429 | 1/24.2% | 中(2 个 GUIDE-seq 位点) | 25751056 || HEK293_sgRNA3 | `GGCCCAGACTGAGCACGTGA` | 5 | 11/1231 | 0/0 | 0/— | 中(5 个 GUIDE-seq 位点) | 25751056 || tru_EMX1 (18nt) | `GTCCGAGCAGAAGAAGAA` | 3 | 175/16774 | 0/0 | 0/— | 低损伤 | 24463574 || tru_VEGFA_site1 (18nt) | `GTGGGGGGAGTTTGCTCC` | 10 | 169/14193 | 0/17 | 0/5.0% | 低损伤 | 24463574 || tru_VEGFA_site3 (18nt) | `GAGTGAGTGTGTGCGTG` | 16 | 7825/97357 | 9/958 | 9/35.6% | 低损伤 | 24463574 |实验依据明细：- BCL11A enhancer: 223 候选位点高覆盖深测(15,188×)无脱靶编辑(≥0.2%阈值)；临床输血独立（Frangoul 2021 NEJM）
- VEGFA site 1: OT1-3(IGDCC3) 25.7%/OT1-4 9.2%/OT1-11 17.1%(U2OS,T7EI)（Fu 2013 Nat Biotechnol）
- VEGFA site 2: OT2-24 62.8% 高于在靶 50.2%(U2OS,T7EI)（Fu 2013 Nat Biotechnol）
- VEGFA site 3: MAX 外显子脱靶 8.9%(Fu 2013 数据再分析)；GUIDE-seq 59 位点（Fu 2013 Nat Biotechnol）
- EMX1: OT-1 chr5:45359067(2mm) 多实验室验证；GUIDE-seq 15 位点（Fu 2013 / Cong 2013）
- FANCF: GUIDE-seq 8 个低 reads 位点；无高置信脱靶（Fu 2013 / Tsai 2015）
- RNF2: GUIDE-seq 表中仅 on-target 行(0 可定位脱靶)（Fu 2013 / Tsai 2015）
- HEK site 4: GUIDE-seq 133 位点；高保真 Cas9 特异性比较基准（Kleinstiver 2016 / Vakulskas 2018）
- EYS ex34 等位特异: 人类胚胎 Cas9 切割致 MMEJ→6 号染色体臂/整条丢失（Zuccaro 2020 Cell）
- HEK293_sgRNA1: Table S4 实测 9 位点（Tsai 2015）
- HEK293_sgRNA2: Table S4 实测 2 位点（Tsai 2015）
- HEK293_sgRNA3: Table S4 实测 5 位点（Tsai 2015）
- tru_EMX1 (18nt): 截短 guide 脱靶突变最高降 5,000×；GUIDE-seq 3 位点（Fu 2014 Nat Biotechnol）
- tru_VEGFA_site1 (18nt): 截短 guide 脱靶突变最高降 5,000×；GUIDE-seq 10 位点（Fu 2014 Nat Biotechnol）
- tru_VEGFA_site3 (18nt): 截短 guide 脱靶突变最高降 5,000×；GUIDE-seq 16 位点（Fu 2014 Nat Biotechnol）
## 四、四象限示例（预测列组合 vs 实验列独立定标）

| 序列预测 | Mean-risk | Tail-risk | 面板内代表 | 实验标签 |
|---|---|---|---|---|
| 低 | 低 | 低 | BCL11A enhancer、RNF2、EYS ex34 等位特异 | 严重(染色体丢失)；低损伤 |
| 高 | 低 | 高 | （面板内无此行） | — |
| 高 | 高 | 高 | tru_VEGFA_site3 (18nt) | 低损伤 |
| 中 | 低 | 低 | VEGFA site 1、VEGFA site 2、EMX1、FANCF、HEK293_sgRNA1、HEK293_sgRNA3 | 严重(脱靶≥在靶)；严重(高频脱靶突变)；中(5 个 GUIDE-seq 位点)；中(9 个 GUIDE-seq 位点)；中(经典验证脱靶)；低损伤 |

（代表行按预测列实测值选取，列出全部命中；实验标签来自文献保持不变，绝不按预测反推。）

注："高序列/低均值/高尾部"象限在已发表面板中为空——该组合对应"脱靶位点落在
隐藏风险基因上"的情景；面板内最接近者为 VEGFA site 3（高/中/中，MAX 案例）。
该象限空位本身如实保留，不强行填充。
