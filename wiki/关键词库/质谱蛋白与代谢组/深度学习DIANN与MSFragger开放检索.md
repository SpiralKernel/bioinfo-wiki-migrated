---
title: "深度学习 DIA-NN 与 MSFragger 开放检索"
aliases: ["DIA-NN", "MSFragger", "FragPipe", "Fragment-Ion Indexing", "Open Search"]
topic: "质谱蛋白与代谢组"
updated: "2026-12-19"
---

# 深度学习 `DIA-NN` 与 `MSFragger` 开放检索

## 一句话本质

`MSFragger` 通过预建全蛋白组倒排碎片索引，将搜库从穷举比对变成常数级查表并支持 `±500 Da` 未知修饰开放检索；`DIA-NN`（Demichev 等, *Nat Methods* 2020）集成深度神经网络自动评判共洗脱峰型与质量误差，并实时剥离共窗口碎片干扰以保障精准定量。

## 关联概念与延伸阅读

* [质谱采集DDA随机缺失与DIA嵌合解卷积](质谱采集DDA随机缺失与DIA嵌合解卷积.md)
* [混合谱图库与DIANN无库预测边界](混合谱图库与DIANN无库预测边界.md)
* 正文详解：[质谱采集模式 `DDA` 与 `DIA`、`MSFragger` 与 `DIA-NN` 检索](../../15-质谱蛋白组与非靶向代谢组全流程/01-质谱采集模式DDA与DIA_MSFragger与DIANN检索.md)