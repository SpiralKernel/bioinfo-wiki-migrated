---
title: "标记基因 MetaPhlAn4 与序列丰度 vs 细胞丰度"
category: "宏基因组"
aliases: ["MetaPhlAn4", "SGB", "uSGB", "sequence abundance", "cellular abundance", "marker gene"]
updated: "2026-12-17"
summary: "6.0 Mb vs 2.0 Mb 等细胞混合下 DNA 序列占比偏斜为 75% vs 25%；MetaPhlAn4 将百万级参考基因组/MAG 凝练为 26,970 个 SGB (含 4,992 个 uSGB) 单拷贝标记库，按理想等覆盖期望输出 50% vs 50% 细胞相对估计。"
---

# 标记基因 `MetaPhlAn4` 与序列丰度 vs 细胞丰度

## 一句话定义

**`MetaPhlAn4`** 将宏基因组读段比对到从 ~101 万参考基因组/MAG 蒸馏而来的 **`26,970` 个物种级基因组簇（含 `4,992` 个未培养 `uSGB`）单拷贝核心标记库**，按有效标记长度估算覆盖后归一化输出**细胞相对丰度估计**。

## `75% vs 25%` 错觉算例（`Kraken2` vs `MetaPhlAn4`）

设人工菌群以 **`1 : 1` 细胞数**混合 `6.0 Mb`（A）与 `2.0 Mb`（B），并假定每细胞 1 基因组当量、无偏建库且全被库识别：
* **序列 / DNA 占比（`Kraken2 + Bracken` 口径）**：A 物理总长 `3` 倍于 B $\implies$ **`75.0%` vs `25.0%`**；
* **细胞相对估计（`MetaPhlAn4` 标记口径）**：标记按单拷贝设计并经长度归一化，在等标记覆盖下**期望输出 `50.0%` vs `50.0%`**（实际仍受覆盖波动、菌株丢标记及版本参数如 `4.1.1` `--bowtie2out` vs `4.2.2` `--mapout` 影响！）。

## 高频误区与坑点

1. **混拼两种丰度口径**：`MetaPhlAn4` 估细胞占比、`Bracken` 报未长校正的序列占比，严禁直接相减或混画。
2. **混淆约 101 万输入基因组与 `SGB` 簇数**：MetaPhlAn 4 原始库是 `26,970` 个 SGB（其中 `4,992` 为 `uSGB`），且与 `HUMAnN3` 串联时须锁定匹配版本与标记库（如 `v4.1.1 + mpa_vJun23`）。

## 延伸阅读

* 算例推导与版本参数表：[02. 宏基因组质控、去宿主与物种分类 Kraken2 和 MetaPhlAn4 · 第 3、4 节](../../09-宏基因组与微生物组全流程/02-宏基因组质控去宿主与物种分类Kraken2和MetaPhlAn4.md)
* 关联词条：[扩增子 ASV 降噪 DADA2 与 OTU 对比](扩增子ASV降噪DADA2与OTU对比.md) · [宏基因组去宿主 Bowtie2 与有效微生物深度](宏基因组去宿主Bowtie2与有效微生物深度.md) · [物种分类 Kraken2 的 LCA 与 Bracken 贝叶斯重分配](物种分类Kraken2的LCA与Bracken贝叶斯重分配.md) · [功能通路定量 HUMAnN3 分层贡献与 MinPath](功能通路定量HUMAnN3分层贡献与MinPath.md) · [菌株追踪 StrainPhlAn4 与 inStrain 的 popANI 区别](菌株追踪StrainPhlAn4与inStrain的popANI区别.md)
* 跨章延伸：[04. 功能谱定量 HUMAnN3、基因目录与耐药毒力挖掘](../../09-宏基因组与微生物组全流程/04-功能谱定量HUMAnN3基因目录与耐药毒力挖掘.md)
