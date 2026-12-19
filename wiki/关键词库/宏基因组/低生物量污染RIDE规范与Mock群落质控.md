---
title: "低生物量污染 RIDE 规范与 Mock 群落质控"
category: "宏基因组"
aliases: ["RIDE checklist", "low biomass", "Mock community", "ZymoBIOMICS", "bead beating", "index hopping"]
updated: "2026-12-17"
summary: "低生物量样本须依 RIDE 配齐 3 类物理阴性空白（采样/提取/NTC）及 UDI 跨批防串扰设计；每批必加 ZymoBIOMICS D6300 Mock 阳性标准品审计革兰氏阳性菌破壁（以整细胞标品评裂解、DNA 标品评下游）。"
---

# 低生物量污染 `RIDE` 规范与 `Mock` 群落质控

## 一句话定义

**`RIDE` 清单** 是低微生物量样品防外源 DNA 污染的实验–分析最低报告标准；**`Mock` 群落标准品（如 `ZymoBIOMICS D6300`）** 则是检验破壁（整细胞标准）与文库流程（纯 DNA 标准）是否无偏的已知参考标尺。

## 实验–生信防雷四大检查点

1. **`RIDE` 3 类物理空白 + 1 项串扰防线**：**采样环境/棉签空白、无样本提取空白（`Kitome`）、无模板 PCR/建库空白（`NTC`）**——外加**使用 UDI（双端唯一索引）并合理安排批间随机打散与检出诊断**，防范高生物量文库发生 **Index hopping** 交叉溢出（注：仅跨批随机分布改善混杂却不能阻断同一 Flowcell 上的 index hopping，须靠 UDI！）；
2. **`Mock` 标准群落查革兰氏阳性破壁偏倚**：`ZymoBIOMICS D6300` 厂家提供了明确的基因组 DNA / `16S` / 细胞理论配比（并非简单“各菌等细胞”且**不含双歧杆菌**！）。对所含厚壁革兰氏阳性菌（如 *Bacillus subtilis*、*Listeria monocytogenes*、*Enterococcus faecalis*、*Staphylococcus aureus*、*Lactobacillus fermentum*），缺少珠磨时回收率常远低于理论参考（例 `<50%` 警示）。
3. **保存条件**：室温暴露过久会诱导需氧/兼性厌氧菌增殖彻底改写原本厌氧群体像，必须统一速冻或经验证保存液。

## 延伸阅读

* `RIDE` 规范与抽提质控指南：[06. 微生物组实验设计：绝对定量内参、去污染与稳健整合 · 第 2 节](../../09-宏基因组与微生物组全流程/06-微生物组实验设计绝对定量内参去污染与稳健整合.md)
* 关联词条：[核糖体 16S 拷贝数偏差与试剂盒污染 Decontam](核糖体16S拷贝数偏差与试剂盒污染Decontam.md) · [绝对定量 QMP 流式细胞与 SpikeIn 内参校准](绝对定量QMP流式细胞与SpikeIn内参校准.md) · [批次矫正 MMUPHin 与 16S 功能推断 PICRUSt2 边界](批次矫正MMUPHin与16S功能推断PICRUSt2边界.md)
