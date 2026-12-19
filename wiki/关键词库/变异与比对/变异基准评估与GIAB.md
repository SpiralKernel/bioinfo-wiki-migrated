---
title: "变异基准评估与 GIAB"
category: "变异与比对"
aliases: ["Benchmarking", "GIAB", "Callable Region", "Precision", "Recall", "hap.py", "Truvari"]
updated: "2026-12-04"
summary: "科学评估变异检测性能必须同时固定真值集、高置信区间 BED 与单倍型等价匹配规则；绝不能先取交集再算一致率。"
---

# 变异基准评估与 GIAB

## 一句话定义

**变异基准评估（Variant Benchmarking）**是将候选调用结果与高可信标准样本真值集（如 **GIAB**, Genome in a Bottle）在明确界定的**高置信可评估区域（High-Confidence BED）**内进行单倍型等价匹配，从而客观计算精确率（Precision）、召回率（Recall）与 $F_1$ 分数。

## 核心概念与计算指标

$$
\mathrm{Precision} = \frac{TP}{TP + FP}, \qquad \mathrm{Recall} = \frac{TP}{TP + FN}, \qquad F_1 = \frac{2 \cdot \mathrm{Precision} \cdot \mathrm{Recall}}{\mathrm{Precision} + \mathrm{Recall}}.
$$

| 评估对象 | 推荐标准工具 | 匹配核心逻辑 |
|---|---|---|
| **小变异（SNV / Indel）** | **`hap.py`**（联合 `vcfeval` 引擎） | 比较应用变异后的**局部单倍型序列等价性**，消除重复区坐标漂移与多等位拆行差异 |
| **结构变异（SV）** | **`Truvari`** | 联合评估断点参考距离窗口、长度相似度（`pctsize`）与序列相似度（`pctseq`） |

## 高频误区与坑点

1. **混淆“基准高置信区”之外的候选为假阳性（FP）**：GIAB 高置信 BED 排除了着丝粒、极端重复等真值尚未定论的区域；落在高置信区之外的候选只能称为“真值未知”，不计入 FP。
2. **先取真值与候选的交集再算“一致率”**：若真值为 $\{a, b, c\}$、候选为 $\{a, b, d\}$，真实精确率与召回率均为 $2/3 \approx 66.7\%$；先取交集 $\{a, b\}$ 再统计会删除漏检 `c` 和误报 `d`，制造 `100%` 假象。
3. **只看全基因组总 $F_1$ 而忽视分层难度**：海量简单的非重复区会掩盖同聚物、高 GC 与串联重复区的真实崩溃，必须分层报告（SNV vs Indel × 困难/简单区）。
4. **混淆“存在匹配”与“基因型精确匹配”**：软件报出了正确位置的事件，但把 `1/1` 误判成 `0/1`，在基因型层面仍属错误。

## 延伸阅读

* 三重范围对比与算例：[07. 变异后处理、基准评估与功能注释实战 · 第 3 节](../../01-测序技术与基因组变异/07-变异后处理基准评估与功能注释.md)
* 关联词条：[VCF 标准化与 bcftools 表达式](VCF标准化与bcftools表达式.md) · [结构变异 SV 信号与类型](结构变异SV信号与类型.md)
