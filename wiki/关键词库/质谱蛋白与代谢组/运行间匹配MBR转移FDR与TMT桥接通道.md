---
title: "运行间匹配 MBR 转移 FDR 与 TMT 桥接通道"
aliases: ["Match Between Runs", "MBR", "Transfer FDR", "TMT Bridge Channel"]
topic: "质谱蛋白与代谢组"
updated: "2026-12-19"
---

# 运行间匹配 `MBR` 转移 `FDR` 与 `TMT` 桥接通道

## 一句话本质

无标记 `MBR` 靠对齐 `RT` 从邻近样本 `MS1` 直接找回未打 `MS2` 的肽段填充缺失，但若缺乏严格转移假发现率（`Transfer FDR`）校验会将噪声硬填成假表达；而跨越套数超过 `11/16/18` 标的 `TMT` 多批次实验，必须在每套必设相同混合“桥接通道（`Bridge Channel`）”锚定跨套比率消除批间裂痕。

## 关联概念与延伸阅读

* [无标记定量MaxLFQ与延迟归一化原理](无标记定量MaxLFQ与延迟归一化原理.md)
* [TMT共分离干扰比率压缩与SPS_MS3](TMT共分离干扰比率压缩与SPS_MS3.md)
* 正文详解：[定量蛋白组：`TMT` 比率压缩、`SPS-MS3` 与 `MaxLFQ` 延迟归一](../../15-质谱蛋白组与非靶向代谢组全流程/03-定量蛋白组TMT比率压缩SPS_MS3与MaxLFQ延迟归一.md)