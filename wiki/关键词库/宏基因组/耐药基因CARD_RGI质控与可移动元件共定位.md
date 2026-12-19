---
title: "耐药基因 CARD_RGI 质控与可移动元件共定位"
category: "宏基因组"
aliases: ["ARG", "resistome", "CARD", "RGI", "MGE", "plasmid", "integron", "geNomad"]
updated: "2026-12-17"
summary: "CARD RGI 省略 --include_loose 时保留 Perfect 与 Strict（相应变异模型核对耐药 SNP），须加载匹配 CARD 库；Contig 上 ±10 kb 邻近质粒 (geNomad) 或整合子/IS 注释提供潜在水平移动性线索。"
---

# 耐药基因 `CARD_RGI` 质控与可移动元件共定位

## 一句话定义

**耐药组剖析（`CARD RGI`）** 识别微生物群落中的抗微生物耐药基因（`ARGs`），并须借助组装长 Contig 上的**可移动遗传元件（`MGE`：质粒、整合子、插入序列）共定位**来界定其水平播散风险等级。

## 三档命中标准与上下文传播判据

| 审计要素 | 严格标准 / 低危特征 | 常见误用 / 高危水平传播特征 |
|---|---|---|
| **`CARD RGI` 匹配阶梯** | **`Perfect / Strict`**（卡死特异 Bitscore；蛋白变异模型须匹配耐药 SNP，先加载匹配 CARD 库！） | 开启 `--include_loose` 容易引入大量普通 ABC 转运或野生型拓扑异构酶错报 |
| **基因组上下文（`±10 kb`）** | 紧邻核糖体或持家基因，偏支持染色体固有定位（较低移动信号） | 同 Contig 上由 `geNomad` 识别质粒/前病毒或对应注释检出 `intI1`/IS 元件 $\implies$ **支持潜在 HGT 移动性线索**（传播概率与宿主尚需结合分箱/接合实证） |

## 延伸阅读

* `rgi main` 与 Contig 风险排查：[04. 功能谱定量 HUMAnN3、基因目录与耐药毒力挖掘 · 第 3、4 节](../../09-宏基因组与微生物组全流程/04-功能谱定量HUMAnN3基因目录与耐药毒力挖掘.md)
* 关联词条：[功能通路定量 HUMAnN3 分层贡献与 MinPath](功能通路定量HUMAnN3分层贡献与MinPath.md) · [非冗余基因目录 TPM 定量与 RNA_DNA 活性比](非冗余基因目录TPM定量与RNA_DNA活性比.md)
