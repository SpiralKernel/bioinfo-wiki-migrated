---
title: "质谱采集 DDA 随机缺失与 DIA 嵌合解卷积"
aliases: ["DDA Top-N", "DIA SWATH", "Chimeric Spectrum", "Co-elution XIC"]
topic: "质谱蛋白与代谢组"
updated: "2026-12-19"
---

# 质谱采集 `DDA` 随机缺失与 `DIA` 嵌合解卷积

## 一句话本质

`DDA` 每个循环只挑 `Top-10~20` 最强母离子打 `MS2`，导致共洗脱中等/低丰度肽段随机丢 `NA`；`DIA` 将全 `m/z` 划成宽循环隔离窗通吃全碎裂，靠 `b/y` 碎片离子与母离子在保留时间轴 `RT` 上的同步共洗脱 `XIC` 轮廓实现嵌合谱精确解卷积，将定量完整度大幅提升。

## 关联概念与延伸阅读

* [深度学习DIANN与MSFragger开放检索](深度学习DIANN与MSFragger开放检索.md)
* [混合谱图库与DIANN无库预测边界](混合谱图库与DIANN无库预测边界.md)
* 正文详解：[质谱采集模式 `DDA` 与 `DIA`、`MSFragger` 与 `DIA-NN` 检索](../../15-质谱蛋白组与非靶向代谢组全流程/01-质谱采集模式DDA与DIA_MSFragger与DIANN检索.md)