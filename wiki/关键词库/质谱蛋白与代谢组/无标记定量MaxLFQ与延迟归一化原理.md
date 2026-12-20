---
title: "无标记定量 MaxLFQ 与延迟归一化原理"
aliases: ["MaxLFQ", "Delayed Normalization", "Pairwise Peptide Ratio"]
topic: "质谱蛋白与代谢组"
updated: "2026-12-19"
---

# 无标记定量 `MaxLFQ` 与延迟归一化原理

## 一句话本质

`MaxLFQ`（Cox 等, *MCP* 2014）摒弃易被缺失值歪曲的简单加和定量：对每对样本仅提取共有精准肽段计算中位数强度比并由最小二乘反推相对蛋白轮廓，最后才使样本间所有背景蛋白配对比波动最小化求解全局“延迟归一化”缩放因子，极其耐受剧烈丰度跨越。

## 关联概念与延伸阅读

* [TMT共分离干扰比率压缩与SPS_MS3](TMT共分离干扰比率压缩与SPS_MS3.md)
* [运行间匹配MBR转移FDR与TMT桥接通道](运行间匹配MBR转移FDR与TMT桥接通道.md)
* 正文详解：[定量蛋白组：`TMT` 比率压缩、`SPS-MS3` 与 `MaxLFQ` 延迟归一](../../15-质谱蛋白组与非靶向代谢组全流程/03-定量蛋白组TMT比率压缩SPS_MS3与MaxLFQ延迟归一.md)