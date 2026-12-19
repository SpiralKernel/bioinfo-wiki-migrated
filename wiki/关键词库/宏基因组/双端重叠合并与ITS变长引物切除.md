---
title: "双端重叠合并与 ITS 变长引物切除"
category: "宏基因组"
aliases: ["paired-end merging", "truncLen", "cutadapt", "V3-V4", "ITS", "DADA2 mergePairs"]
updated: "2026-12-17"
summary: "PE250 切除 17/21 nt V3-V4 引物后上限为 233/229 bp；设 truncLen=(230,220) 在代表 420 bp 插入区保留 30 bp 重叠，而 (220,190) 则因 410<420 bp 断口失败；真菌 ITS 跨 200-600 bp 禁设固定 truncLen。"
---

# 双端重叠合并与 `ITS` 变长引物切除

## 一句话定义

**双端重叠合并（`mergePairs`）** 要求先用 `cutadapt` 严格切除左右引物后，双向截断长度之和仍明显超出扩增子真实生物长度（留足重叠安全余量）。

## 几何算例与 `16S` vs `ITS` 截然不同规则

* **`16S V3–V4`（`PE250` 切除 `17 + 21 nt` 引物后上限 `233 / 229 bp`，代表生物区 `L_amp ≈ 420 bp`）**：
  * **正确 `truncLen = c(230, 220)`**：`230 + 220 = 450 bp`，减去 `420 bp` 稳留 **`30 bp`** 重叠（即使长达 `435 bp` 仍余 `15 bp` `> minOverlap = 12`，且未超出剪后理论读长上限！）；
  * **致命 `truncLen = c(220, 190)`**：跨度仅 `410 < 420 bp`，针对上述 **`420 bp` 场景**差 `10 bp` 碰不到一起，合并几乎全掉光（仅 `≤ 398 bp` 短片段有机会合并）！
* **真菌 `ITS1 / ITS2`（长度跨 `200–600+ bp`）**：
  * 严禁设固定 `truncLen`！先用 `cutadapt` 以 Linked Adapters（`-a/-A`）或分步检验彻底切净正反与尾部读穿引物，再设 **`truncLen = c(0, 0)` + `minLen = 50`** 兜底。

## 延伸阅读

* 双端合并公式与 `cutadapt` 脚本：[01. 扩增子 16S 与 ITS 降噪 ASV 原理和 DADA2 全流程 · 第 2、4 节](../../09-宏基因组与微生物组全流程/01-扩增子16S与ITS降噪ASV原理和DADA2全流程.md)
* 关联词条：[扩增子 ASV 降噪 DADA2 与 OTU 对比](扩增子ASV降噪DADA2与OTU对比.md) · [核糖体 16S 拷贝数偏差与试剂盒污染 Decontam](核糖体16S拷贝数偏差与试剂盒污染Decontam.md)
