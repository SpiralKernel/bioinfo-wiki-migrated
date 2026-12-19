---
title: "ATAC 足迹分析 TOBIAS 与 Tn5 偏倚校正"
category: "调控与因果"
aliases: ["TOBIAS", "ATACorrect", "BINDetect", "Tn5 bias", "ATAC footprinting", "chromVAR"]
updated: "2026-12-17"
summary: "Tn5 转座酶在裸 DNA 上自带序列切割偏好，未校正的 ATAC 谷底往往只是假足迹；Bulk 深度充足时须用 TOBIAS (ATACorrect->ScoreBigwig->BINDetect) 去偏倚，稀疏 scATAC 应改用 chromVAR。"
---

# `ATAC` 足迹分析 `TOBIAS` 与 `Tn5` 偏倚校正

## 一句话定义

**染色质数字足迹（Footprinting）**通过检测开放区里被转录因子蛋白物理遮挡保护、切割信号局部凹陷的单碱基谷底来反推实际蛋白结合占有率；由于 **`Tn5`** 酶存在强切割序列偏好，**去偏倚（Bias Correction）是足迹分析不可跳过的硬前置**。

## `TOBIAS` 三步流水线 vs `chromVAR` 适用边界

* **`TOBIAS`（经验上常建议达到 `~30M–50M+` 有效去重片段）**：
  1. `ATACorrect`：拟合全峰 `Tn5` 切割偏置（输出 `_expected.bw` / `_bias.bw`）并扣除，产出校正切割信号；
  2. `ScoreBigwig`（`< 0.4.0` 版称 `FootprintScores`）：扫描两侧切割翼与中心凹陷差值构成连续足迹分数轨；
  3. `BINDetect`：联合基序库比较组间足迹深浅（`ΔFootprint Score`），识别候选差异结合 TF（注意物理确认仍须 `ChIP-seq / CUT&Tag`）。
* **`chromVAR`（低深度 Bulk 或稀疏 `scATAC-seq` 首选；高覆盖 `scATAC` 也可按细胞群建 `pseudobulk` 跑 `TOBIAS`）**：在同 `GC` 与同平均可及性匹配背景峰下，计算峰集合水平基序偏差 Z-score！

## 延伸阅读

* `TOBIAS` 完整三步命令行骨架：[03. 顺式调控模体 PWM 富集与染色质足迹分析 · 第 3、4 节](../../07-转录调控网络剪接与因果推断/03-顺式调控模体PWM富集与染色质足迹分析.md)
* 关联词条：[表观差异峰与甲基化 Beta 二项](../转录组与多组学/表观差异峰与甲基化Beta二项.md) · [单细胞多组学 SCENIC+ 与 enhancer 调控](单细胞多组学SCENIC+与enhancer调控.md)
