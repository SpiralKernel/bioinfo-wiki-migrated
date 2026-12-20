---
title: "混合谱图库与 DIA-NN 无库预测边界"
aliases: ["Spectral Library", "Library-free DIA", "GPF-DIA", "in silico prediction"]
topic: "质谱蛋白与代谢组"
updated: "2026-12-19"
---

# 混合谱图库与 `DIA-NN` 无库预测边界

## 一句话本质

`DIA-NN` 无库预测直接读取 `FASTA` 深度学习预测碎片强弱与 `iRT` 并以两步法生出样本自建“伪实测库”，对常规胰酶样本媲美分级 `DDA` 库；但若盲目开启过多可变修饰（`>2`）或投入冗杂宏蛋白组库，预测空间膨胀会在 `1% FDR` 挤压真实检出，特种酶解/罕见修饰仍需实测分段 `DDA/GPF` 或混合谱库兜底。

## 关联概念与延伸阅读

* [质谱采集DDA随机缺失与DIA嵌合解卷积](质谱采集DDA随机缺失与DIA嵌合解卷积.md)
* [深度学习DIANN与MSFragger开放检索](深度学习DIANN与MSFragger开放检索.md)
* 正文详解：[质谱采集模式 `DDA` 与 `DIA`、`MSFragger` 与 `DIA-NN` 检索](../../15-质谱蛋白组与非靶向代谢组全流程/01-质谱采集模式DDA与DIA_MSFragger与DIANN检索.md)