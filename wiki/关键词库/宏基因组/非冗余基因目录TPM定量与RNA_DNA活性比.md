---
title: "非冗余基因目录 TPM 定量与 RNA_DNA 活性比"
category: "宏基因组"
aliases: ["gene catalog", "Prodigal", "CD-HIT", "MMseqs2", "TPM", "RPK", "metatranscriptomics"]
updated: "2026-12-17"
summary: "非培养暗物质群落用 Prodigal -p meta + 95% id/90% cov 聚类建非冗余基因目录；单测 DNA TPM 仅表基因拷贝潜力（例：两通路同为 DNA=100 CPM，RNA=500 vs 25 则活度差 20 倍！）。"
---

# 非冗余基因目录 `TPM` 定量与 `RNA_DNA` 活性比

## 一句话定义

**非冗余基因目录（Non-redundant Gene Catalog）** 从组装 Contigs 预测开放阅读框（`Prodigal -p meta`）并按 **`95%` 一致性 & `90%` 覆盖度** 去冗余建库，用于定量**跨样本未知菌种新基因与活性比**。

## 算例边界：基因组潜力（`DNA`） $\ne$ 真实表达活力（`RNA`）

* **长度标准化与蛋白交接**：长 `1.5 kb` 基因比中 `3,000` 条读段 $\implies \mathrm{RPK} = \mathbf{2,000}$；经 `mmseqs easy-linclust`（`-c 0.90 --cov-mode 1` 覆盖非代表成员 `≥90%`）聚出代表核酸序列后，**须按代表 ID 从 `Prodigal proteins.faa` 提取蛋白再喂给 `eggNOG-mapper`！**
* **配对宏转录组校验（`RNA / DNA` 相对活性比）**：
  * 同一归一化口径下通路 X 与通路 Y 同为 `DNA = 100 CPM`；但在 `RNA` 上分别为 `500` vs `25 CPM`，对应 **`RNA/DNA` 指标比值 `5.0` vs `0.25`**（两者相对比值差 **`20` 倍**！）。
  * **仅测 `DNA` 看不出转录相对活力差；而只测 `RNA` 不配 `DNA` 校准分不清“单个基因转录上调”还是“菌量自己翻倍（`2×`）”！**

## 延伸阅读

* 基因目录构建与 `eggNOG/dbCAN` 注释：[04. 功能谱定量 HUMAnN3、基因目录与耐药毒力挖掘 · 第 2、4 节](../../09-宏基因组与微生物组全流程/04-功能谱定量HUMAnN3基因目录与耐药毒力挖掘.md)
* 关联词条：[宏基因组共组装 MEGAHIT 与 DeBruijn 图菌株冒泡](宏基因组共组装MEGAHIT与DeBruijn图菌株冒泡.md) · [功能通路定量 HUMAnN3 分层贡献与 MinPath](功能通路定量HUMAnN3分层贡献与MinPath.md) · [耐药基因 CARD_RGI 质控与可移动元件共定位](耐药基因CARD_RGI质控与可移动元件共定位.md)
