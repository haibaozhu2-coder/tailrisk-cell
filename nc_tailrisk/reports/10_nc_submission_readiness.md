# 10 — NC 投稿就绪清单（Submission Readiness）

**日期**：2026-12-26　**目标**：Nature Communications（纯计算）

## 一、已完成 ✅

| 项 | 状态 |
|---|---|
| 十模块分析（Gate 0–9） | ✅ 全部通过，可复跑（GPU vcell env；本地 diff 验证） |
| 手稿 v1.0（md） | ✅ nc_tailrisk/manuscript/main_manuscript_v1.0.md（约 5,300 词 + 8 图注 + 补充） |
| 8 主图（PNG 300dpi + PDF + SVG） | ✅ figures/main/Fig1–8；source data 逐 panel 已落盘 |
| 文献 | ✅ 22 条全部 PubMed/出版源核实（本轮新增核实 2 条：Ahlmann-Eltze PMID 40759747、Lee & Ryu bbag664） |
| 数据发布 | ✅ Zenodo v1.1 已发布（DOI 10.5281/zenodo.25455801）；v1.1 27 表 |
| 代码发布 | ✅ GitHub（haibaozhu2-coder/tailrisk-cell）已含 s61–s95；**nc_tailrisk 脚本与表待推** |
| 环境锁定 | ✅ config/env_gpu_vcell_pip_freeze.txt、env_local_win_pip_freeze.txt |
| 分析计划预注册 | ✅ config/analysis_plan.yaml + 00_项目设计.md（2026-12-17） |

## 二、投稿前必办（按序）

1. **docx/PDF 排版**：md → docx（含图），沿用 s78/s79 管线（注意：D 盘 docx 被 Word 打开时 Device busy——生成前关闭 Word）；
2. **补充材料打包**：S1–S8 表 + Fig S1–S3（沿用旧投稿包 supplementary，替换新表）；
3. **nc_tailrisk 代码与表推送 GitHub**（s79–s95 已在主仓库；本轮新增 m01–m10 脚本 + module_01–09 表需 add/commit/push——用户 git 凭证在 tools/token.json，推送命令 git push origin main 已可用）；
4. **bioRxiv 先投**（用户操作，清单 13）：用 v1.0 稿更新 preprint_main；拿预印本 DOI；
5. **NC 投稿**（用户操作，清单 14）：更新 Cover Letter（含 FDR 级富集、guide 层发现、增量价值、证据分级新要点）；审稿人名单仍待用户提供；
6. **作者信息**：CRediT 段落沿用 v0.8（已含）；ORCID/单位无变化。

## 三、可选项（返修储备，不阻塞投稿）

- 网页查询界面（Web UI）；DepMap 完全独立表型接入（下载被反爬拦截，换镜像）；iMeta 五幕式版本；CellOT 变体实验：已裁决从手稿删除（K04，2026-12-26）；未来重实现作为新工作另行立项；最小湿实验 Protocol v4.0。

## 四、边界声明（已入稿，勿删）

- E0 ≠ 安全；CRISPRi ≠ Cas9 切割；预测分 ≠ 损伤概率/临床阈值；多潜在位点联合效应未建模；无实际 sgRNA 安全性标签 → 主张限于"潜在功能后果参考价值"。
