---
title: "基因组共线性 MCScanX 与 AnchorWave"
category: "序列与演化"
aliases: ["synteny", "collinearity", "MCScanX", "JCVI", "AnchorWave", "dotplot", "inversion"]
updated: "2026-12-16"
summary: "近缘比对看核苷酸 nucmer/minimap2；远缘或高重复多倍体须借 MCScanX/JCVI（蛋白基因序链）与 AnchorWave（CDS 锚定波形对齐）；Dotplot 斜率反转示倒位，1:2 平行斜线提示物种特有 WGD 候选。"
---

# 基因组共线性 `MCScanX` 与 `AnchorWave`

## 一句话定义

**共线性（Collinearity）**要求同源基因不仅序列相似，还在两条不同染色体（或同一基因组的加倍副块）上保留了一致的线性排列秩序，是鉴别染色体大片段重排与全基因组复制的黄金证据。

## 工具适配场景与 Dotplot 视觉指纹

| 分析场景 / Dotplot 指纹 | 工具选择 / 结构解码 | **常见踩坑警示** |
|---|---|---|
| **物种内或极近缘对比** | `minimap2 -x asm5/asm10` 或 `MUMmer nucmer` | 注意 `asm5/10/20` 按对齐分歧设定适用条件；对高重复植物/鱼类远缘基因组往往跨不过海量 TE |
| **植物/鱼类高重复与 `WGD` 精密比对** | **`AnchorWave`**（`gff2seq` $\to$ 剪接锚定 $\to$ `proali` + `-R/-Q`） | 标准核酸 mapper 会漏掉大量真实共线与结构缺失（PAV） |
| **跨亿年比较与复制分类** | **`MCScanX` / `JCVI (MCScan)`**（支持 `MCScanX prefix && duplicate_gene_classifier prefix`） | 必先按每基因最长代表本去重；`JCVI` 传 `.pep` 须加 `--dbtype=prot` 并核对 `--no_strip_names` |
| **Dotplot `1:2` 平行线 & 反斜段** | **`1:2`** = 目标方特有 **`WGD` 候选**；局部反斜 = **倒位** | 需结合多染色体比例与外群极化排除未去冗余单倍型；串联重复只呈局部紧凑短簇 |

## 延伸阅读

* `JCVI` 一键共线与 Dotplot 流水线：[04. 比较基因组共线性与全基因组复制 WGD · 第 1、3 节](../../06-序列比对组装与分子演化/04-比较基因组共线性与全基因组复制WGD.md)
* 关联词条：[全基因组复制 WGD 与 Ks 饱和失真](全基因组复制WGD与Ks饱和失真.md) · [结构变异 SV 信号与类型](../变异与比对/结构变异SV信号与类型.md)
